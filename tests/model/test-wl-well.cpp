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

#include <geode/tests_config.hpp>

#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

#include <absl/strings/str_cat.h>

#include <geode/basic/assert.hpp>
#include <geode/basic/attribute_manager.hpp>
#include <geode/basic/logger.hpp>
#include <geode/basic/variable_attribute.hpp>

#include <geode/geometry/point.hpp>

#include <geode/mesh/core/coordinate_reference_system.hpp>
#include <geode/mesh/core/coordinate_reference_system_manager.hpp>
#include <geode/mesh/core/edged_curve.hpp>
#include <geode/mesh/core/point_set.hpp>

#include <geode/model/helpers/component_mesh_point3d.hpp>
#include <geode/model/mixin/core/corner.hpp>
#include <geode/model/mixin/core/line.hpp>

#include <geode/geosciences/explicit/mixin/core/horizon.hpp>
#include <geode/geosciences/explicit/mixin/core/stratigraphic_unit.hpp>
#include <geode/geosciences/explicit/representation/core/well.hpp>
#include <geode/geosciences/explicit/representation/io/well_input.hpp>

#include <geode/geosciences_io/model/common.hpp>

// Fixture well_markers.wl: hand written following the gOcad Well ASCII format
// (MRKR, ZONE, WLOG/REC), no external source, same licence as the repository.
// Fixture well_repeated_md.wl: hand written, same licence as the repository.
// Fixture well_overlapping_zones.wl: hand written, same licence as the
// repository.

namespace
{
    // Measured depth of well_a vertices: 0, 10, 20, 30, 40; each segment has a
    // 3D length of 5, but the abscissa is the measured depth of the PATH
    // lines, not the 3D length.
    constexpr double TOLERANCE = 1e-9;

    void check_near( double value, double answer, std::string_view what )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            std::fabs( value - answer ) < TOLERANCE, "Wrong ", what, ": ",
            value, " instead of ", answer );
    }

    template < typename Mesh >
    geode::index_t vertex_at( const Mesh& mesh, double abscissa )
    {
        for( const auto vertex : geode::Range{ mesh.nb_vertices() } )
        {
            if( std::fabs( mesh.point( vertex ).value( 0 ) - abscissa )
                < TOLERANCE )
            {
                return vertex;
            }
        }
        throw geode::OpenGeodeGeosciencesIOModelException{ nullptr,
            geode::OpenGeodeException::TYPE::data, "No vertex at abscissa ",
            abscissa };
    }

    template < typename Mesh >
    void check_position(
        const Mesh& mesh, double abscissa, const geode::Point3D& answer )
    {
        const auto& manager = mesh.coordinate_reference_system_manager3D();
        geode::OpenGeodeGeosciencesIOModelException::test(
            manager.active_coordinate_reference_system_name()
                == geode::COMPONENT_MESH_3D_CRS_NAME,
            "The trajectory CRS should be active" );
        const auto vertex = vertex_at( mesh, abscissa );
        geode::OpenGeodeGeosciencesIOModelException::test(
            manager.active_coordinate_reference_system()
                .point( vertex )
                .inexact_equal( answer ),
            "Wrong 3D position at abscissa ", abscissa );
    }

    template < typename Mesh >
    double log_value( const Mesh& mesh, std::string_view name, double abscissa )
    {
        auto& manager = mesh.vertex_attribute_manager();
        const auto ids = manager.attribute_ids_matching_name( name );
        geode::OpenGeodeGeosciencesIOModelException::test(
            ids.has_value() && ids->size() == 1, "Missing log ", name );
        return manager
            .template find_attribute< geode::VariableAttribute, double >(
                ids->front() )
            ->value( vertex_at( mesh, abscissa ) );
    }

    std::vector< const geode::Corner1D* > sorted_corners(
        const geode::Well& well )
    {
        std::vector< const geode::Corner1D* > corners;
        for( const auto& corner : well.corners() )
        {
            corners.push_back( &corner );
        }
        std::sort( corners.begin(), corners.end(),
            []( const auto* corner0, const auto* corner1 ) {
                return corner0->mesh().point( 0 ).value( 0 )
                       < corner1->mesh().point( 0 ).value( 0 );
            } );
        return corners;
    }

    std::vector< const geode::Line1D* > sorted_lines( const geode::Well& well )
    {
        std::vector< const geode::Line1D* > lines;
        for( const auto& line : well.lines() )
        {
            lines.push_back( &line );
        }
        std::sort( lines.begin(), lines.end(),
            []( const auto* line0, const auto* line1 ) {
                return line0->mesh().point( 0 ).value( 0 )
                       < line1->mesh().point( 0 ).value( 0 );
            } );
        return lines;
    }

    const geode::Horizon1D& horizon_named(
        const geode::Well& well, std::string_view name )
    {
        for( const auto& horizon : well.horizons() )
        {
            if( horizon.name() == name )
            {
                return horizon;
            }
        }
        throw geode::OpenGeodeGeosciencesIOModelException{ nullptr,
            geode::OpenGeodeException::TYPE::data, "No Horizon named ", name };
    }

    const geode::StratigraphicUnit1D& unit_named(
        const geode::Well& well, std::string_view name )
    {
        for( const auto& unit : well.stratigraphic_units() )
        {
            if( unit.name() == name )
            {
                return unit;
            }
        }
        throw geode::OpenGeodeGeosciencesIOModelException{ nullptr,
            geode::OpenGeodeException::TYPE::data,
            "No StratigraphicUnit named ", name };
    }

    void check_well_a( const geode::Well& well )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            well.name() == "well_a", "Wrong name of the first Well" );
        // Corners: well ends (md 0, 40) and markers/zones at md 10 and 25,
        // the abscissa being the measured depth of the PATH lines
        const auto corners = sorted_corners( well );
        geode::OpenGeodeGeosciencesIOModelException::test(
            corners.size() == 4, "Wrong number of Corners in well_a" );
        check_near( corners[1]->mesh().point( 0 ).value( 0 ), 10., "Corner" );
        check_near( corners[2]->mesh().point( 0 ).value( 0 ), 25., "Corner" );
        const auto lines = sorted_lines( well );
        geode::OpenGeodeGeosciencesIOModelException::test(
            lines.size() == 3, "Wrong number of Lines in well_a" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            well.nb_horizons() == 2 && well.nb_stratigraphic_units() == 2,
            "Wrong number of Horizons or StratigraphicUnits in well_a" );

        const auto& top_a = horizon_named( well, "top_A" );
        const auto& top_b = horizon_named( well, "top_B" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            well.is_horizon_item( *corners[1], top_a )
                && well.is_horizon_item( *corners[2], top_b )
                && !well.is_horizon_item( *corners[1], top_b )
                && !well.is_horizon_item( *corners[0], top_a ),
            "Wrong Horizon membership in well_a" );
        const auto& unit_1 = unit_named( well, "unit_1" );
        const auto& unit_2 = unit_named( well, "unit_2" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            well.is_stratigraphic_unit_item( *lines[1], unit_1 )
                && well.is_stratigraphic_unit_item( *lines[2], unit_2 )
                && !well.is_stratigraphic_unit_item( *lines[0], unit_1 )
                && !well.is_stratigraphic_unit_item( *lines[0], unit_2 )
                && !well.is_stratigraphic_unit_item( *lines[1], unit_2 )
                && !well.is_stratigraphic_unit_item( *lines[2], unit_1 ),
            "Wrong StratigraphicUnit membership in well_a" );

        // 3D positions through the 3D CRS COMPONENT_MESH_3D_CRS_NAME
        check_position(
            corners[0]->mesh(), 0., geode::Point3D{ { 100, 200, 0 } } );
        check_position(
            corners[1]->mesh(), 10., geode::Point3D{ { 103, 200, 4 } } );
        check_position(
            corners[2]->mesh(), 25., geode::Point3D{ { 107.5, 200, 10 } } );
        check_position(
            corners[3]->mesh(), 40., geode::Point3D{ { 112, 200, 16 } } );
        // vertex inserted at the log depth md 15
        check_position(
            lines[1]->mesh(), 15., geode::Point3D{ { 104.5, 200, 6 } } );

        // logs
        check_near( log_value( corners[0]->mesh(), "GR", 0. ), 1., "GR" );
        check_near( log_value( lines[1]->mesh(), "GR", 15. ), 2.5, "GR" );
        check_near( log_value( corners[3]->mesh(), "GR", 40. ), 4., "GR" );
        check_near( log_value( corners[1]->mesh(), "RHOB", 10. ), 3., "RHOB" );
        // Corner inserted by the marker at md 25, halfway
        // between the samples GR(md 20)=2.8 and GR(md 30)=3.2: GR is
        // interpolated, RHOB (no neighbouring value) stays NaN.
        check_near( log_value( corners[2]->mesh(), "GR", 25. ), 3., "GR" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            std::isnan( log_value( corners[2]->mesh(), "RHOB", 25. ) ),
            "RHOB should stay NaN at the inserted Corner" );
        check_near( log_value( corners[3]->mesh(), "GR", 40. ), 4., "GR" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            std::isnan( log_value( lines[0]->mesh(), "GR", 10. ) ),
            "Unknown log values should be NaN" );
    }

    void check_well_b( const geode::Well& well )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            well.name() == "well_b", "Wrong name of the second Well" );
        const auto corners = sorted_corners( well );
        const auto lines = sorted_lines( well );
        geode::OpenGeodeGeosciencesIOModelException::test(
            corners.size() == 2 && lines.size() == 1,
            "Wrong number of Corners or Lines in well_b" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            well.nb_horizons() == 1 && well.nb_stratigraphic_units() == 1,
            "Wrong number of Horizons or StratigraphicUnits in well_b" );
        const auto& top_c = horizon_named( well, "top_C" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            well.is_horizon_item( *corners[0], top_c )
                && well.is_horizon_item( *corners[1], top_c ),
            "A Horizon should gather the Corners of the markers sharing its "
            "name" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            well.is_stratigraphic_unit_item(
                *lines[0], unit_named( well, "whole" ) ),
            "Wrong StratigraphicUnit membership in well_b" );
        check_position(
            corners[0]->mesh(), 0., geode::Point3D{ { 500, 600, 10 } } );
        check_position(
            corners[1]->mesh(), 20., geode::Point3D{ { 500, 600, 30 } } );
    }

    /*!
     * well_repeated_md.wl has a repeated measured depth: its abscissa falls
     * back to the polyline length (vertices at 0, 5 and 17).
     */
    void check_repeated_measured_depth()
    {
        const auto wells = geode::load_well(
            absl::StrCat( geode::DATA_PATH, "well_repeated_md.wl" ) );
        geode::OpenGeodeGeosciencesIOModelException::test(
            wells.size() == 1, "well_repeated_md.wl should hold 1 Well" );
        std::vector< double > abscissas;
        for( const auto& line : wells.front().lines() )
        {
            const auto& mesh = line.mesh();
            for( const auto vertex : geode::Range{ mesh.nb_vertices() } )
            {
                abscissas.push_back( mesh.point( vertex ).value( 0 ) );
            }
        }
        std::sort( abscissas.begin(), abscissas.end() );
        abscissas.erase( std::unique( abscissas.begin(), abscissas.end() ),
            abscissas.end() );
        const std::vector< double > lengths{ 0., 5., 17. };
        geode::OpenGeodeGeosciencesIOModelException::test(
            abscissas.size() == lengths.size(),
            "Wrong number of vertices in well_repeated_md.wl" );
        for( const auto vertex : geode::Indices{ lengths } )
        {
            geode::OpenGeodeGeosciencesIOModelException::test(
                std::fabs( abscissas[vertex] - lengths[vertex] ) < 1e-9,
                "The abscissas of well_repeated_md.wl should be the polyline "
                "length" );
        }
    }

    /*!
     * well_overlapping_zones.wl has Lines [0, 10], [10, 20], [20, 30] and
     * [30, 40]; unit_1 [10, 30] overlaps unit_2 [20, 40] and contains unit_3
     * [20, 30]. The Line [20, 30] stays in unit_1, unit_2 only gets [30, 40]
     * and unit_3, with no Line left, is not created.
     */
    void check_overlapping_zones()
    {
        const auto wells = geode::load_well(
            absl::StrCat( geode::DATA_PATH, "well_overlapping_zones.wl" ) );
        geode::OpenGeodeGeosciencesIOModelException::test(
            wells.size() == 1, "well_overlapping_zones.wl should hold 1 Well" );
        const auto& well = wells.front();
        for( const auto& line : well.lines() )
        {
            geode::index_t nb_units{ 0 };
            for( const auto& unit : well.stratigraphic_units() )
            {
                if( well.is_stratigraphic_unit_item( line, unit ) )
                {
                    nb_units++;
                }
            }
            geode::OpenGeodeGeosciencesIOModelException::test( nb_units <= 1,
                "A Line should be in at most one StratigraphicUnit" );
        }
        geode::OpenGeodeGeosciencesIOModelException::test(
            well.nb_stratigraphic_units() == 2,
            "The unit without Line should not be created" );
        for( const auto& unit : well.stratigraphic_units() )
        {
            std::vector< double > starts;
            for( const auto& line : well.stratigraphic_unit_items( unit ) )
            {
                starts.push_back( line.mesh().point( 0 ).value( 0 ) );
            }
            std::sort( starts.begin(), starts.end() );
            geode::OpenGeodeGeosciencesIOModelException::test(
                !starts.empty(), "A StratigraphicUnit should not be empty" );
            if( unit.name() == "unit_1" )
            {
                geode::OpenGeodeGeosciencesIOModelException::test(
                    starts == std::vector< double >{ 10., 20. },
                    "unit_1 should keep the Lines [10, 20] and [20, 30]" );
            }
            else
            {
                geode::OpenGeodeGeosciencesIOModelException::test(
                    unit.name() == "unit_2"
                        && starts == std::vector< double >{ 30. },
                    "unit_2 should only get the Line [30, 40]" );
            }
        }
    }
} // namespace

int main()
{
    try
    {
        geode::OpenGeodeGeosciencesIOModelLibrary::initialize();
        const auto filename =
            absl::StrCat( geode::DATA_PATH, "well_markers.wl" );
        const auto wells = geode::load_well( filename );
        geode::OpenGeodeGeosciencesIOModelException::test(
            wells.size() == 2, "well_markers.wl should hold 2 Wells" );
        check_well_a( wells[0] );
        check_well_b( wells[1] );
        check_repeated_measured_depth();
        check_overlapping_zones();

        const auto plain_filename =
            absl::StrCat( geode::DATA_PATH, "2wells.wl" );
        const auto plain_wells = geode::load_well( plain_filename );
        geode::OpenGeodeGeosciencesIOModelException::test(
            plain_wells.size() == 2 && plain_wells[0].name() == "test"
                && plain_wells[0].nb_corners() == 2
                && plain_wells[0].nb_lines() == 1
                && plain_wells[0].nb_horizons() == 0
                && plain_wells[1].nb_stratigraphic_units() == 0,
            "A Well without MRKR nor ZONE is a single Line between 2 Corners" );

        geode::Logger::info( "TEST SUCCESS" );
        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
