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
#include <geode/basic/range.hpp>
#include <geode/basic/variable_attribute.hpp>

#include <geode/geometry/point.hpp>

#include <geode/mesh/core/coordinate_reference_system.hpp>
#include <geode/mesh/core/coordinate_reference_system_manager.hpp>
#include <geode/mesh/core/edged_curve.hpp>
#include <geode/mesh/core/point_set.hpp>
#include <geode/mesh/io/edged_curve_input.hpp>

#include <geode/model/helpers/component_mesh_point3d.hpp>
#include <geode/model/mixin/core/corner.hpp>
#include <geode/model/mixin/core/line.hpp>

#include <geode/geosciences/explicit/representation/core/well.hpp>
#include <geode/geosciences/explicit/representation/io/well_input.hpp>

#include <geode/geosciences_io/model/common.hpp>

// Fixture well_repeated_md.dev: hand written following the Petrel well
// trace layout, same licence as the repository.

namespace
{
    constexpr double TOLERANCE = 1e-6;

    geode::Point3D trajectory_point( const geode::Corner1D& corner )
    {
        const auto& mesh = corner.mesh();
        const auto& manager = mesh.coordinate_reference_system_manager3D();
        geode::OpenGeodeGeosciencesIOModelException::test(
            manager.active_coordinate_reference_system_name()
                == geode::COMPONENT_MESH_3D_CRS_NAME,
            "The trajectory CRS should be active" );
        return manager.active_coordinate_reference_system().point( 0 );
    }

    const geode::Line1D& first_line( const geode::Well& well )
    {
        for( const auto& line : well.lines() )
        {
            return line;
        }
        throw geode::OpenGeodeGeosciencesIOModelException{ nullptr,
            geode::OpenGeodeException::TYPE::data, "The Well has no Line" };
    }

    double end_abscissa( const geode::Well& well )
    {
        const auto& mesh = first_line( well ).mesh();
        double max_abscissa{ 0 };
        for( const auto vertex : geode::Range{ mesh.nb_vertices() } )
        {
            max_abscissa =
                std::max( max_abscissa, mesh.point( vertex ).value( 0 ) );
        }
        return max_abscissa;
    }

    double curve_length( const geode::EdgedCurve3D& curve )
    {
        double length{ 0 };
        for( const auto edge : geode::Range{ curve.nb_edges() } )
        {
            length += curve.edge_length( edge );
        }
        return length;
    }

    /*!
     * The end abscissa is the measured depth of the last point for the .dev
     * file (MD column), the length of the polyline otherwise.
     */
    void check_well_formats( std::string_view data_name,
        std::string_view well_name,
        bool has_measured_depth )
    {
        const auto filename = absl::StrCat( geode::DATA_PATH, data_name );
        const auto wells = geode::load_well( filename );
        geode::OpenGeodeGeosciencesIOModelException::test(
            wells.size() == 1, data_name, " should give one Well" );
        const auto& well = wells.front();
        geode::OpenGeodeGeosciencesIOModelException::test(
            well.name() == well_name, "Wrong name of the Well of ", data_name );
        geode::OpenGeodeGeosciencesIOModelException::test(
            well.nb_corners() == 2 && well.nb_lines() == 1
                && well.nb_horizons() == 0
                && well.nb_stratigraphic_units() == 0,
            "A Well without geology should have 2 Corners and 1 Line: ",
            data_name );

        const auto curve = geode::load_one(
            geode::load_edged_curve< 3 >( filename ), filename );
        std::vector< geode::Point3D > ends;
        for( const auto& corner : well.corners() )
        {
            ends.push_back( trajectory_point( corner ) );
        }
        const auto first = curve->point( 0 );
        const auto last = curve->point( curve->nb_vertices() - 1 );
        geode::OpenGeodeGeosciencesIOModelException::test(
            ( ends[0].inexact_equal( first ) && ends[1].inexact_equal( last ) )
                || ( ends[0].inexact_equal( last )
                     && ends[1].inexact_equal( first ) ),
            "The Corners of ", data_name,
            " should be the end points of the curve" );
        auto expected = curve_length( *curve );
        if( has_measured_depth )
        {
            auto& manager = curve->vertex_attribute_manager();
            expected =
                manager
                    .find_attribute< geode::VariableAttribute, double >(
                        manager.attribute_ids_matching_name( "MD" )->front() )
                    ->value( curve->nb_vertices() - 1 );
        }
        geode::OpenGeodeGeosciencesIOModelException::test(
            std::fabs( end_abscissa( well ) - expected ) < TOLERANCE,
            "Wrong end abscissa for ", data_name, ": ", end_abscissa( well ),
            " instead of ", expected );
    }

    void check_dev_logs()
    {
        const auto filename = absl::StrCat( geode::DATA_PATH, "test_well.dev" );
        const auto wells = geode::load_well( filename );
        const auto curve = geode::load_one(
            geode::load_edged_curve< 3 >( filename ), filename );
        const auto& line_mesh = first_line( wells.front() ).mesh();
        auto& manager = line_mesh.vertex_attribute_manager();
        const auto ids = manager.attribute_ids_matching_name( "MD" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            ids.has_value() && ids->size() == 1,
            "The MD attribute should be carried onto the Line" );
        const auto line_md =
            manager.find_attribute< geode::VariableAttribute, double >(
                ids->front() );
        const auto curve_ids =
            curve->vertex_attribute_manager().attribute_ids_matching_name(
                "MD" );
        const auto curve_md =
            curve->vertex_attribute_manager()
                .find_attribute< geode::VariableAttribute, double >(
                    curve_ids->front() );
        for( const auto vertex : geode::Range{ line_mesh.nb_vertices() } )
        {
            geode::OpenGeodeGeosciencesIOModelException::test(
                line_mesh.point( vertex ).value( 0 )
                    == line_md->value( vertex ),
                "The abscissa of a .dev Well should be its MD" );
        }
        double max_line_md{ 0 };
        double max_curve_md{ 0 };
        for( const auto vertex : geode::Range{ line_mesh.nb_vertices() } )
        {
            max_line_md = std::max( max_line_md, line_md->value( vertex ) );
        }
        for( const auto vertex : geode::Range{ curve->nb_vertices() } )
        {
            max_curve_md = std::max( max_curve_md, curve_md->value( vertex ) );
        }
        geode::OpenGeodeGeosciencesIOModelException::test(
            std::fabs( max_line_md - max_curve_md ) < TOLERANCE,
            "Wrong MD values on the Line" );
    }
    /*!
     * well_repeated_md.dev has a repeated measured depth: its abscissa falls
     * back to the polyline length (vertices at 0, 5 and 17).
     */
    void check_dev_repeated_measured_depth()
    {
        const auto wells = geode::load_well(
            absl::StrCat( geode::DATA_PATH, "well_repeated_md.dev" ) );
        geode::OpenGeodeGeosciencesIOModelException::test(
            wells.size() == 1, "well_repeated_md.dev should hold 1 Well" );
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
            "Wrong number of vertices in well_repeated_md.dev" );
        for( const auto vertex : geode::Indices{ lengths } )
        {
            geode::OpenGeodeGeosciencesIOModelException::test(
                std::fabs( abscissas[vertex] - lengths[vertex] ) < 1e-9,
                "The abscissas of well_repeated_md.dev should be the polyline "
                "length" );
        }
    }
} // namespace

int main()
{
    try
    {
        geode::OpenGeodeGeosciencesIOModelLibrary::initialize();
        check_well_formats( "test_well.dat", "test_well", false );
        check_well_formats( "test_well.dev", "TEST", true );
        check_well_formats( "test_well.txt", "test_well", false );
        check_dev_logs();
        check_dev_repeated_measured_depth();

        geode::Logger::info( "TEST SUCCESS" );
        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
