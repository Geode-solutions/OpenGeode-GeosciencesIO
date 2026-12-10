/*
 * Copyright (c) 2019 - 2026 Geode-solutions
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 *
 */

#include <geode/geosciences_io/model/internal/well_units.hpp>

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <optional>

#include <absl/algorithm/container.h>
#include <absl/container/flat_hash_map.h>

#include <geode/basic/attribute_manager.hpp>
#include <geode/basic/attribute_utils.hpp>
#include <geode/basic/logger.hpp>
#include <geode/basic/uuid.hpp>

#include <geode/geometry/point.hpp>

#include <geode/mesh/core/point_set.hpp>

#include <geode/model/helpers/component_mesh_point3d.hpp>
#include <geode/model/mixin/core/corner.hpp>
#include <geode/model/mixin/core/line.hpp>

#include <geode/mesh/builder/coordinate_reference_system_manager_builder.hpp>
#include <geode/mesh/builder/edged_curve_builder.hpp>
#include <geode/mesh/builder/point_set_builder.hpp>
#include <geode/mesh/core/attribute_coordinate_reference_system.hpp>
#include <geode/mesh/core/coordinate_reference_system_manager.hpp>
#include <geode/mesh/core/edged_curve.hpp>

#include <geode/geosciences/explicit/geometry/geographic_coordinate_system.hpp>
#include <geode/geosciences/explicit/mixin/core/stratigraphic_unit.hpp>
#include <geode/geosciences/explicit/representation/builder/well_builder.hpp>
#include <geode/geosciences/explicit/representation/core/well.hpp>

namespace
{
    template < typename Mesh, typename Builder >
    void assign_trajectory_info( const Mesh& mesh,
        Builder& builder,
        const geode::GeographicCoordinateSystemInfo& info )
    {
        const auto& crs_manager = mesh.coordinate_reference_system_manager3D();
        const auto* trajectory =
            dynamic_cast< const geode::AttributeCoordinateReferenceSystem3D* >(
                &crs_manager.find_coordinate_reference_system(
                    geode::COMPONENT_MESH_3D_CRS_NAME ) );
        geode::OpenGeodeGeosciencesIOModelException::check_exception(
            trajectory != nullptr, nullptr,
            geode::OpenGeodeException::TYPE::data, "[WellUnits]",
            " The trajectory CRS is not based on an attribute" );
        auto crs = std::make_shared< geode::GeographicCoordinateSystem3D >(
            mesh.vertex_attribute_manager(), trajectory->attribute_id(), info );
        auto crs_builder =
            builder.coordinate_reference_system_manager_builder3D();
        crs_builder.delete_coordinate_reference_system(
            geode::COMPONENT_MESH_3D_CRS_NAME );
        crs_builder.register_coordinate_reference_system(
            geode::COMPONENT_MESH_3D_CRS_NAME, std::move( crs ) );
        crs_builder.set_active_coordinate_reference_system(
            geode::COMPONENT_MESH_3D_CRS_NAME );
    }

    bool line_is_in_interval( const geode::Line1D& line,
        const geode::internal::AbscissaInterval& interval )
    {
        const auto& mesh = line.mesh();
        const auto start = mesh.point( 0 ).value( 0 );
        const auto end = mesh.point( mesh.nb_vertices() - 1 ).value( 0 );
        return std::min( start, end ) >= interval.start - geode::GLOBAL_EPSILON
               && std::max( start, end )
                      <= interval.end + geode::GLOBAL_EPSILON;
    }

    std::optional< std::reference_wrapper< const geode::StratigraphicUnit1D > >
        stratigraphic_unit_of(
            const geode::Well& well, const geode::Line1D& line )
    {
        for( const auto& unit : well.stratigraphic_units() )
        {
            if( well.is_stratigraphic_unit_item( line, unit ) )
            {
                return unit;
            }
        }
        return std::nullopt;
    }

    const geode::Corner1D& corner_at( const geode::Well& well, double abscissa )
    {
        for( const auto& corner : well.corners() )
        {
            if( std::fabs( corner.mesh().point( 0 ).value( 0 ) - abscissa )
                <= geode::GLOBAL_EPSILON )
            {
                return corner;
            }
        }
        throw geode::OpenGeodeGeosciencesIOModelException{ nullptr,
            geode::OpenGeodeException::TYPE::data,
            "[WellUnits] Cannot find the Corner at abscissa ", abscissa };
    }
} // namespace

namespace geode::internal
{
    std::shared_ptr< VariableAttribute< double > > create_log_attribute(
        EdgedCurve3D& curve, std::string_view name )
    {
        auto& manager = curve.vertex_attribute_manager();
        if( const auto ids = manager.attribute_ids_matching_name( name ) )
        {
            return manager.find_attribute< VariableAttribute, double >(
                ids->front() );
        }
        constexpr auto NO_VALUE = std::numeric_limits< double >::quiet_NaN();
        AttributeValues< double > values;
        values.default_value = NO_VALUE;
        values.no_value = NO_VALUE;
        AttributeProperties properties;
        properties.assignable = true;
        properties.interpolable = true;
        properties.transferable = true;
        const auto attribute_id =
            manager.create_attribute< VariableAttribute, double >(
                name, values, properties );
        return manager.find_attribute< VariableAttribute, double >(
            attribute_id );
    }

    std::optional< GeographicCoordinateSystemInfo > trajectory_geographic_info(
        const Well& well )
    {
        for( const auto& corner : well.corners() )
        {
            const auto* crs =
                dynamic_cast< const GeographicCoordinateSystem3D* >(
                    &corner.mesh()
                        .coordinate_reference_system_manager3D()
                        .find_coordinate_reference_system(
                            geode::COMPONENT_MESH_3D_CRS_NAME ) );
            if( crs )
            {
                return crs->info();
            }
            break;
        }
        return std::nullopt;
    }

    void set_trajectory_geographic_info( const Well& well,
        WellBuilder& builder,
        const GeographicCoordinateSystemInfo& info )
    {
        for( const auto& corner : well.corners() )
        {
            auto mesh_builder = builder.corner_mesh_builder( corner );
            assign_trajectory_info( corner.mesh(), *mesh_builder, info );
        }
        for( const auto& line : well.lines() )
        {
            auto mesh_builder = builder.line_mesh_builder( line );
            assign_trajectory_info( line.mesh(), *mesh_builder, info );
        }
    }

    void add_horizons( const Well& well,
        WellBuilder& builder,
        absl::Span< const std::pair< std::string, double > > markers )
    {
        absl::flat_hash_map< std::string, uuid > horizons;
        for( const auto& [name, abscissa] : markers )
        {
            auto horizon_it = horizons.find( name );
            if( horizon_it == horizons.end() )
            {
                const auto& horizon_id = builder.add_horizon();
                builder.set_horizon_name( well.horizon( horizon_id ), name );
                horizon_it = horizons.emplace( name, horizon_id ).first;
            }
            const auto& horizon = well.horizon( horizon_it->second );
            const auto& corner = corner_at( well, abscissa );
            if( !well.is_horizon_item( corner, horizon ) )
            {
                builder.add_corner_in_horizon( corner, horizon );
            }
        }
    }

    void add_stratigraphic_units( const Well& well,
        WellBuilder& builder,
        absl::Span< const AbscissaInterval > intervals )
    {
        absl::flat_hash_map< std::string, uuid > units;
        for( const auto& interval : intervals )
        {
            auto unit_it = units.find( interval.name );
            for( const auto& line : well.lines() )
            {
                if( !line_is_in_interval( line, interval ) )
                {
                    continue;
                }
                if( unit_it != units.end()
                    && well.is_stratigraphic_unit_item(
                        line, well.stratigraphic_unit( unit_it->second ) ) )
                {
                    continue;
                }
                if( const auto other_unit =
                        stratigraphic_unit_of( well, line ) )
                {
                    const auto& mesh = line.mesh();
                    Logger::warning( "[WellUnits] The Line from abscissa ",
                        mesh.point( 0 ).value( 0 ), " to ",
                        mesh.point( mesh.nb_vertices() - 1 ).value( 0 ),
                        " is already in the StratigraphicUnit ",
                        other_unit->get().name().value_or(
                            other_unit->get().id().string() ),
                        ": it is not added to the overlapping interval ",
                        interval.name, " [", interval.start, ", ", interval.end,
                        "]" );
                    continue;
                }
                if( unit_it == units.end() )
                {
                    const auto& unit_id = builder.add_stratigraphic_unit();
                    builder.set_stratigraphic_unit_name(
                        well.stratigraphic_unit( unit_id ), interval.name );
                    unit_it = units.emplace( interval.name, unit_id ).first;
                }
                builder.add_line_in_stratigraphic_unit(
                    line, well.stratigraphic_unit( unit_it->second ) );
            }
        }
    }

    bool measured_depths_are_abscissas(
        absl::Span< const double > measured_depths,
        std::string_view log_prefix,
        std::string_view well_name )
    {
        const auto is_valid = absl::c_all_of( measured_depths,
                                  []( double depth ) {
                                      return std::isfinite( depth );
                                  } )
                              && absl::c_adjacent_find( measured_depths,
                                     []( double depth0, double depth1 ) {
                                         return depth1 <= depth0;
                                     } )
                                     == measured_depths.end();
        if( !is_valid )
        {
            Logger::warning( log_prefix, " Well ", well_name,
                ": the measured depths are not finite and strictly "
                "increasing along the trajectory, the abscissa is the length "
                "of the trajectory polyline" );
        }
        return is_valid;
    }
} // namespace geode::internal
