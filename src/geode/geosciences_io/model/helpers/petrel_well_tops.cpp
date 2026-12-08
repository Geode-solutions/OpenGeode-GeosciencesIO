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

#include <geode/geosciences_io/model/helpers/petrel_well_tops.hpp>

#include <algorithm>
#include <cmath>
#include <memory>
#include <optional>
#include <string>
#include <typeinfo>
#include <utility>
#include <vector>

#include <absl/algorithm/container.h>
#include <absl/container/flat_hash_map.h>
#include <absl/container/flat_hash_set.h>

#include <geode/basic/attribute_manager.hpp>
#include <geode/basic/logger.hpp>
#include <geode/basic/range.hpp>
#include <geode/basic/variable_attribute.hpp>

#include <geode/geometry/point.hpp>

#include <geode/mesh/builder/edged_curve_builder.hpp>
#include <geode/mesh/core/coordinate_reference_system.hpp>
#include <geode/mesh/core/coordinate_reference_system_manager.hpp>
#include <geode/mesh/core/edged_curve.hpp>
#include <geode/mesh/core/point_set.hpp>

#include <geode/model/helpers/convert_to_wire.hpp>
#include <geode/model/mixin/core/corner.hpp>
#include <geode/model/mixin/core/line.hpp>
#include <geode/model/representation/core/wire.hpp>

#include <geode/geosciences/explicit/geometry/geographic_coordinate_system.hpp>
#include <geode/geosciences/explicit/mixin/core/horizon.hpp>
#include <geode/geosciences/explicit/mixin/core/stratigraphic_unit.hpp>
#include <geode/geosciences/explicit/representation/builder/well_builder.hpp>
#include <geode/geosciences/explicit/representation/core/well.hpp>

#include <geode/geosciences_io/model/internal/petrel_table.hpp>
#include <geode/geosciences_io/model/internal/well_units.hpp>

namespace
{
    constexpr auto TOPS_LOG_PREFIX = "[PetrelWellTops]";

    struct Top
    {
        std::string surface;
        double depth;
    };

    using Tops = absl::flat_hash_map< std::string, std::vector< Top > >;

    struct Sample
    {
        double abscissa;
        geode::Point3D point;
        std::vector< double > logs;
    };

    absl::flat_hash_map< std::string, std::vector< Top > > read_tops(
        std::string_view filename )
    {
        const auto table = geode::internal::read_petrel_table( filename );
        const auto well_column = table.find_well_column();
        const auto surface_column =
            table.find_column( { "surface", "horizon" } );
        const auto depth_column = table.find_column( { "md" } );
        geode::OpenGeodeGeosciencesIOModelException::check_exception(
            well_column && surface_column && depth_column, nullptr,
            geode::OpenGeodeException::TYPE::data, TOPS_LOG_PREFIX,
            " The columns Well, Surface and MD are required in ", filename );
        Tops tops;
        for( const auto& row : table.rows )
        {
            const auto depth =
                geode::internal::petrel_number( row[depth_column.value()] );
            if( !depth )
            {
                geode::Logger::warning( TOPS_LOG_PREFIX, " Skipped the top ",
                    row[surface_column.value()], " of the well ",
                    row[well_column.value()], " without valid MD" );
                continue;
            }
            tops[row[well_column.value()]].push_back(
                { row[surface_column.value()], depth.value() } );
        }
        return tops;
    }

    std::vector< std::string > double_attribute_names(
        const geode::AttributeManager& manager )
    {
        std::vector< std::string > names;
        for( const auto& attribute_id : manager.attribute_ids() )
        {
            if( manager.attribute_type( attribute_id )
                == typeid( double ).name() )
            {
                names.emplace_back(
                    manager.find_generic_attribute( attribute_id )
                        ->name()
                        .value() );
            }
        }
        std::sort( names.begin(), names.end() );
        return names;
    }

    std::vector< Sample > trajectory_samples(
        const geode::Well& well, absl::Span< const std::string > log_names )
    {
        std::vector< Sample > samples;
        for( const auto& line : well.lines() )
        {
            const auto& mesh = line.mesh();
            const auto& trajectory =
                mesh.coordinate_reference_system_manager3D()
                    .find_coordinate_reference_system( "trajectory" );
            std::vector< std::shared_ptr< geode::VariableAttribute< double > > >
                logs;
            auto& manager = mesh.vertex_attribute_manager();
            for( const auto& name : log_names )
            {
                logs.push_back(
                    manager.find_attribute< geode::VariableAttribute, double >(
                        manager.attribute_ids_matching_name( name )
                            ->front() ) );
            }
            for( const auto vertex : geode::Range{ mesh.nb_vertices() } )
            {
                Sample sample{ mesh.point( vertex ).value( 0 ),
                    trajectory.point( vertex ), {} };
                for( const auto& log : logs )
                {
                    sample.logs.push_back( log->value( vertex ) );
                }
                samples.push_back( std::move( sample ) );
            }
        }
        std::sort( samples.begin(), samples.end(),
            []( const Sample& lhs, const Sample& rhs ) {
                return lhs.abscissa < rhs.abscissa;
            } );
        samples.erase( std::unique( samples.begin(), samples.end(),
                           []( const Sample& lhs, const Sample& rhs ) {
                               return std::fabs( lhs.abscissa - rhs.abscissa )
                                      <= geode::GLOBAL_EPSILON;
                           } ),
            samples.end() );
        return samples;
    }

    std::unique_ptr< geode::EdgedCurve3D > trajectory_curve(
        absl::Span< const Sample > samples,
        absl::Span< const std::string > log_names )
    {
        auto curve = geode::EdgedCurve3D::create();
        auto builder = geode::EdgedCurveBuilder3D::create( *curve );
        for( const auto& sample : samples )
        {
            builder->create_point( sample.point );
        }
        for( const auto vertex : geode::Range{ 1, samples.size() } )
        {
            builder->create_edge( vertex - 1, vertex );
        }
        for( const auto log_id : geode::Indices{ log_names } )
        {
            const auto attribute = geode::internal::create_log_attribute(
                *curve, log_names[log_id] );
            for( const auto vertex : geode::Indices{ samples } )
            {
                attribute->set_value( vertex, samples[vertex].logs[log_id] );
            }
        }
        return curve;
    }

    void add_corner_abscissa(
        double abscissa, double length, std::vector< double >& abscissas )
    {
        if( abscissa > geode::GLOBAL_EPSILON
            && abscissa < length - geode::GLOBAL_EPSILON
            && absl::c_none_of(
                abscissas,
                [abscissa]( double other ) {
                    return std::fabs( abscissa - other )
                           <= geode::GLOBAL_EPSILON;
                } ) )
        {
            abscissas.push_back( abscissa );
        }
    }

    /*!
     * Abscissa of a measured depth: interpolated on the MD log of the Well
     * when there is one, else the measured depth is the abscissa.
     */
    std::optional< double > abscissa_at_depth(
        absl::Span< const Sample > samples,
        absl::Span< const std::string > log_names,
        double depth )
    {
        const auto md_log = absl::c_find( log_names, "MD" );
        if( md_log == log_names.end() )
        {
            if( depth < -geode::GLOBAL_EPSILON
                || depth > samples.back().abscissa + geode::GLOBAL_EPSILON )
            {
                return std::nullopt;
            }
            return std::clamp( depth, 0., samples.back().abscissa );
        }
        const auto log_id =
            static_cast< geode::index_t >( md_log - log_names.begin() );
        for( const auto sample : geode::Range{ 1, samples.size() } )
        {
            const auto start = samples[sample - 1].logs[log_id];
            const auto end = samples[sample].logs[log_id];
            if( depth >= start - geode::GLOBAL_EPSILON
                && depth <= end + geode::GLOBAL_EPSILON
                && end - start > geode::GLOBAL_EPSILON )
            {
                const auto ratio =
                    std::clamp( ( depth - start ) / ( end - start ), 0., 1. );
                return samples[sample - 1].abscissa
                       + ratio
                             * ( samples[sample].abscissa
                                 - samples[sample - 1].abscissa );
            }
        }
        return std::nullopt;
    }

    std::string name_of( const geode::Well& well )
    {
        return well.name() ? std::string{ well.name().value() } : std::string{};
    }

    double abscissa_of( const geode::Corner1D& corner )
    {
        return corner.mesh().point( 0 ).value( 0 );
    }

    std::optional< geode::Well > rebuild_well(
        const geode::Well& well, absl::Span< const Top > tops )
    {
        const auto& first_line = [&well]() -> const geode::Line1D& {
            for( const auto& line : well.lines() )
            {
                return line;
            }
            throw geode::OpenGeodeGeosciencesIOModelException{ nullptr,
                geode::OpenGeodeException::TYPE::data, TOPS_LOG_PREFIX,
                " The Well ", name_of( well ), " has no Line" };
        }();
        const auto log_names = double_attribute_names(
            first_line.mesh().vertex_attribute_manager() );
        const auto samples = trajectory_samples( well, log_names );
        const auto length = samples.back().abscissa;
        std::vector< std::pair< std::string, double > > new_markers;
        for( const auto& top : tops )
        {
            const auto abscissa =
                abscissa_at_depth( samples, log_names, top.depth );
            if( abscissa )
            {
                new_markers.emplace_back( top.surface, abscissa.value() );
                continue;
            }
            geode::Logger::warning( TOPS_LOG_PREFIX, " Skipped the top ",
                top.surface, " of the well ", name_of( well ), ": MD ",
                top.depth, " is outside the Well" );
        }
        if( new_markers.empty() )
        {
            return std::nullopt;
        }
        const auto curve = trajectory_curve( samples, log_names );

        std::vector< double > corner_abscissas;
        std::vector< std::pair< std::string, double > > markers;
        for( const auto& horizon : well.horizons() )
        {
            for( const auto& corner : well.horizon_items( horizon ) )
            {
                markers.emplace_back(
                    horizon.name().value_or( "" ), abscissa_of( corner ) );
            }
        }
        std::vector< geode::internal::AbscissaInterval > intervals;
        for( const auto& unit : well.stratigraphic_units() )
        {
            for( const auto& line : well.stratigraphic_unit_items( unit ) )
            {
                const auto& mesh = line.mesh();
                intervals.push_back(
                    { unit.name().value_or( "" ), mesh.point( 0 ).value( 0 ),
                        mesh.point( mesh.nb_vertices() - 1 ).value( 0 ) } );
            }
        }
        for( const auto& corner : well.corners() )
        {
            add_corner_abscissa(
                abscissa_of( corner ), length, corner_abscissas );
        }
        for( const auto& [surface, abscissa] : new_markers )
        {
            markers.emplace_back( surface, abscissa );
            add_corner_abscissa( abscissa, length, corner_abscissas );
        }

        geode::Well rebuilt{ geode::convert_curve_into_wire(
            *curve, corner_abscissas ) };
        geode::WellBuilder builder{ rebuilt };
        if( well.name() )
        {
            builder.set_name( well.name().value() );
        }
        if( const auto info =
                geode::internal::trajectory_geographic_info( well ) )
        {
            geode::internal::set_trajectory_geographic_info(
                rebuilt, builder, info.value() );
        }
        geode::internal::add_horizons( rebuilt, builder, markers );
        geode::internal::add_stratigraphic_units( rebuilt, builder, intervals );
        return rebuilt;
    }
} // namespace

namespace geode
{
    std::vector< Well > apply_petrel_well_tops(
        std::vector< Well > wells, std::string_view filename )
    {
        const auto tops = read_tops( filename );
        absl::flat_hash_set< std::string > found;
        std::vector< Well > result;
        result.reserve( wells.size() );
        for( auto& well : wells )
        {
            const auto tops_it = tops.find( name_of( well ) );
            if( tops_it == tops.end() )
            {
                result.push_back( std::move( well ) );
                continue;
            }
            found.insert( name_of( well ) );
            auto rebuilt = rebuild_well( well, tops_it->second );
            result.push_back(
                rebuilt ? std::move( rebuilt.value() ) : std::move( well ) );
        }
        for( const auto& [name, well_tops] : tops )
        {
            if( !found.contains( name ) )
            {
                Logger::warning( TOPS_LOG_PREFIX, " Skipped ", well_tops.size(),
                    " tops of the well ", name, ": not in the given Wells" );
            }
        }
        return result;
    }
} // namespace geode
