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
#include <array>
#include <cmath>
#include <fstream>
#include <functional>
#include <optional>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include <absl/strings/str_cat.h>

#include <geode/basic/assert.hpp>
#include <geode/basic/attribute.hpp>
#include <geode/basic/attribute_manager.hpp>
#include <geode/basic/logger.hpp>
#include <geode/basic/range.hpp>
#include <geode/basic/types.hpp>

#include <geode/geometry/point.hpp>
#include <geode/geometry/vector.hpp>

#include <geode/mesh/core/coordinate_reference_system.hpp>
#include <geode/mesh/core/coordinate_reference_system_manager.hpp>
#include <geode/mesh/core/edged_curve.hpp>
#include <geode/mesh/core/point_set.hpp>

#include <geode/model/mixin/core/corner.hpp>
#include <geode/model/mixin/core/line.hpp>

#include <geode/geosciences/explicit/mixin/core/horizon.hpp>
#include <geode/geosciences/explicit/mixin/core/stratigraphic_unit.hpp>
#include <geode/geosciences/explicit/representation/core/well.hpp>
#include <geode/geosciences/explicit/representation/io/well_input.hpp>

#include <geode/geosciences_io/model/common.hpp>
#include <geode/geosciences_io/model/internal/desurvey.hpp>

// Fixtures sample_2.0.las, sample_2.0_wrapped.las and sample_3.0.las come from
// https://github.com/kinverarity1/lasio (tests/examples, MIT licence).
// sample_3.0.las holds the ~Inclinometry survey and the ~TOPS used here.

namespace
{
    using Exception = geode::OpenGeodeGeosciencesIOModelException;

    const geode::Line1D& last_line( const geode::Well& well )
    {
        std::optional< std::reference_wrapper< const geode::Line1D > > last;
        for( const auto& line : well.lines() )
        {
            if( !last
                || line.mesh().point( 0 ).value( 0 )
                       > last->get().mesh().point( 0 ).value( 0 ) )
            {
                last = std::cref( line );
            }
        }
        return last->get();
    }

    template < typename Mesh >
    geode::Point3D position( const Mesh& mesh, geode::index_t vertex )
    {
        return mesh.coordinate_reference_system_manager3D()
            .active_coordinate_reference_system()
            .point( vertex );
    }

    bool has_log( const geode::Line1D& line, std::string_view curve )
    {
        return line.mesh()
            .vertex_attribute_manager()
            .attribute_ids_matching_name( curve )
            .has_value();
    }

    void check_value( const geode::Line1D& line,
        geode::index_t vertex,
        std::string_view curve,
        double answer )
    {
        Exception::test(
            has_log( line, curve ), "Missing log attribute ", curve );
        auto& manager = line.mesh().vertex_attribute_manager();
        const auto attribute =
            manager.find_attribute< geode::ReadOnlyAttribute, double >(
                manager.attribute_ids_matching_name( curve ).value().front() );
        const auto value = attribute->value( vertex );
        if( std::isnan( answer ) )
        {
            Exception::test(
                std::isnan( value ), "Log ", curve, " should be NaN" );
        }
        else
        {
            Exception::test( std::fabs( value - answer ) < 1e-9, "Wrong ",
                curve, " value: ", value );
        }
    }

    void check_point( const geode::Point3D& point,
        const geode::Point3D& answer,
        std::string_view what )
    {
        Exception::test( point.inexact_equal( answer ), "Wrong point for ",
            what, ": ", point.string() );
    }

    void test_las2()
    {
        const auto filename =
            absl::StrCat( geode::DATA_PATH, "sample_2.0.las" );
        Exception::test( geode::is_well_loadable( filename ).value() == 1,
            "The LAS 2.0 file should be loadable" );
        const auto wells = geode::load_well( filename );
        Exception::test( wells.size() == 1, "Wrong number of Wells" );
        const auto& well = wells.front();
        Exception::test( well.name() == "AAAAA_2", "Wrong Well name" );
        Exception::test( well.nb_corners() == 2 && well.nb_lines() == 1
                             && well.nb_horizons() == 0,
            "Wrong structure of the LAS 2.0 Well" );
        // Vertical well from the origin: depths 0 and the three records
        const auto& line = last_line( well );
        const auto& mesh = line.mesh();
        Exception::test( mesh.nb_vertices() == 4, "Wrong number of vertices" );
        Exception::test(
            std::fabs( mesh.point( 3 ).value( 0 ) - 1670. ) < 1e-9
                && std::fabs( mesh.point( 1 ).value( 0 ) - 1669.75 ) < 1e-9,
            "Wrong abscissas" );
        check_point( position( mesh, 2 ),
            geode::Point3D{ { 0., 0., -1669.875 } }, "record 1669.875" );
        check_value( line, 0, "DT", std::nan( "" ) );
        check_value( line, 2, "DT", 123.45 );
        check_value( line, 1, "RHOB", 2550. );
        check_value( line, 3, "NPHI", 0.45 );
        check_value( line, 3, "ILD", 105.6 );
        Exception::test( !has_log( line, "DEPT" ),
            "The depth index should not be an attribute" );
    }

    void test_las2_wrapped()
    {
        const auto wells = geode::load_well(
            absl::StrCat( geode::DATA_PATH, "sample_2.0_wrapped.las" ) );
        Exception::test( wells.size() == 1, "Wrong number of Wells" );
        const auto& well = wells.front();
        Exception::test(
            well.name() == "ANY ET AL 12-34-12-34", "Wrong Well name" );
        const auto& line = last_line( well );
        Exception::test(
            line.mesh().nb_vertices() == 3, "Wrong number of vertices" );
        // Records at 909.875 (vertex 1) and 910 (vertex 2)
        check_value( line, 2, "DT", std::nan( "" ) );
        check_value( line, 2, "RHOB", 2692.7075 );
        check_value( line, 2, "SP", -1.501 );
        check_value( line, 1, "RHOB", 2712.646 );
        check_value( line, 1, "GR", 90.2803 );
        check_value( line, 1, "DCAL", 3.1093 );
        check_value( line, 1, "PIDX", 14.1428 );
        check_value( line, 2, "RHGA", 3025.0264 );
        check_value( line, 1, "EATT", std::nan( "" ) );
    }

    double polyline_length( const std::vector< geode::Point3D >& points )
    {
        auto length = 0.;
        for( const auto point_id : geode::Range{ 1, points.size() } )
        {
            length += geode::Vector3D{ points[point_id - 1], points[point_id] }
                          .length();
        }
        return length;
    }

    void test_las3()
    {
        const auto filename =
            absl::StrCat( geode::DATA_PATH, "sample_3.0.las" );
        Exception::test( geode::is_well_loadable( filename ).value() == 1,
            "The LAS 3.0 file should be loadable" );
        const auto wells = geode::load_well( filename );
        Exception::test( wells.size() == 1, "Wrong number of Wells" );
        const auto& well = wells.front();
        Exception::test(
            well.name() == "ANY ET AL 12-34-12-34", "Wrong Well name" );
        // Ends and the tops at 545.5, 602, 615 and 655
        Exception::test( well.nb_corners() == 6 && well.nb_lines() == 5
                             && well.nb_horizons() == 3
                             && well.nb_stratigraphic_units() == 3,
            "Wrong structure of the LAS 3.0 Well" );

        // Top depths desurveyed with the ~Inclinometry survey, the abscissa
        // being the measured depth
        const geode::Point3D collar{ { 0., 0., 0. } };
        const std::vector< geode::internal::SurveyStation > stations{
            { 0., 0., 290. }, { 100., 0., 234. }, { 200., 1.43, 284.86 },
            { 300., 2.04, 234.21 }, { 400., 3.93, 224.04 },
            { 500., 5.88, 224.64 }, { 600., 7.41, 204.39 }
        };
        const auto top_points = geode::internal::desurvey( collar, stations,
            std::vector< double >{ 0., 100., 200., 300., 400., 500., 545.5 } );
        std::optional< std::reference_wrapper< const geode::Line1D > >
            viking_line;
        for( const auto& line : well.lines() )
        {
            if( line.mesh().point( 0 ).value( 0 ) == 545.5 )
            {
                viking_line = std::cref( line );
            }
        }
        Exception::test( viking_line.has_value(),
            "The Viking Corner should be at its measured depth" );
        check_point( position( viking_line->get().mesh(), 0 ),
            top_points.back(), "Viking top" );
        Exception::test( polyline_length( top_points ) < 545.5,
            "The polyline length should be shorter than the depth" );

        // Each top starts a unit down to the next top, or to the base of the
        // tops at 655 (native abscissa = measured depth)
        const std::array< std::tuple< std::string_view, double, double >, 3 >
            units{ { { "Viking", 545.5, 602. }, { "Colony", 602., 615. },
                { "Basal Quartz", 615., 655. } } };
        for( const auto& [name, start, end] : units )
        {
            auto horizon_found = false;
            for( const auto& horizon : well.horizons() )
            {
                horizon_found |= horizon.name() == name
                                 && well.nb_items( horizon.id() ) == 1;
            }
            Exception::test( horizon_found, "Missing Horizon ", name );
            geode::index_t nb_named_units{ 0 };
            for( const auto& unit : well.stratigraphic_units() )
            {
                if( unit.name() != name )
                {
                    continue;
                }
                nb_named_units++;
                Exception::test( well.nb_items( unit.id() ) == 1, "The unit ",
                    name, " should hold a single Line" );
                for( const auto& unit_line :
                    well.stratigraphic_unit_items( unit ) )
                {
                    const auto& mesh = unit_line.mesh();
                    Exception::test(
                        mesh.point( 0 ).value( 0 ) == start
                            && mesh.point( mesh.nb_vertices() - 1 ).value( 0 )
                                   == end,
                        "The Line of the unit ", name, " should span [", start,
                        ", ", end, "]" );
                }
            }
            Exception::test(
                nb_named_units == 1, "Missing StratigraphicUnit ", name );
        }

        // Logs beyond the survey: the Well goes straight down to 1670
        const auto& line = last_line( well );
        const auto& mesh = line.mesh();
        const auto last = mesh.nb_vertices() - 1;
        const auto end_points = geode::internal::desurvey(
            collar, stations, std::vector< double >{ 1670. } );
        check_point( position( mesh, last ), end_points.front(), "log end" );
        check_value( line, last, "DT", 123.45 );
        check_value( line, last, "YME", 1.45e12 );
        check_value( line, last, "NMR[3]", 14. );
        check_value( line, last - 1, "YME", 1.47e12 );
        check_value( line, last - 1, "NMR[2]", 15. );
        check_value( line, last - 2, "YME", 2.85e12 );
        Exception::test(
            !has_log( line, "CDES" ), "The text curve should be skipped" );
    }

    void test_wellhead()
    {
        // Generated: wellhead from X, Y and KB, no WELL entry (file stem)
        {
            std::ofstream file{ "wellhead.las" };
            file << "~V\n VERS. 2.0 : \n WRAP. NO : \n~W\n STRT.M 10 : \n"
                    " STOP.M 20 : \n NULL. -9999 : \n XCOORD.M 500 : \n"
                    " YCOORD.M 600 : \n KB.M 50 : \n~C\n DEPT.M : \n"
                    " GR.GAPI : \n~A\n10 5\n15 -9999\n20 7\n";
        }
        const auto wells = geode::load_well( "wellhead.las" );
        const auto& well = wells.front();
        Exception::test( well.name() == "wellhead", "Wrong Well name" );
        const auto& line = last_line( well );
        const auto& mesh = line.mesh();
        Exception::test( mesh.nb_vertices() == 4, "Wrong number of vertices" );
        check_point( position( mesh, 0 ), geode::Point3D{ { 500., 600., 50. } },
            "wellhead" );
        check_point(
            position( mesh, 3 ), geode::Point3D{ { 500., 600., 30. } }, "end" );
        check_value( line, 0, "GR", std::nan( "" ) );
        check_value( line, 1, "GR", 5. );
        check_value( line, 2, "GR", std::nan( "" ) );
        check_value( line, 3, "GR", 7. );
    }

    void test_overlapping_tops()
    {
        // Generated: tops A [10, 30], B [20, 40] and C [20, 30] overlap; the
        // Lines are [0, 10], [10, 20], [20, 30] and [30, 40]
        {
            std::ofstream file{ "overlapping_tops.las" };
            file << "~V\n VERS. 3.0 : \n WRAP. NO : \n DLM . COMMA : \n"
                    "~W\n STRT.M 0 : \n STOP.M 40 : \n NULL. -9999 : \n"
                    " WELL. overlap : \n~Log_Definition\n DEPT.M : \n"
                    " GR.GAPI : \n~Log_Data | Log_Definition\n0,1\n40,2\n"
                    "~Tops_Definition\n TOPT.M : \n TOPB.M : \n TOPN. : \n"
                    "~Tops_Data | Tops_Definition\n10,30,A\n20,40,B\n"
                    "20,30,C\n";
        }
        const auto wells = geode::load_well( "overlapping_tops.las" );
        Exception::test( wells.size() == 1, "Wrong number of Wells" );
        const auto& well = wells.front();
        Exception::test( well.nb_lines() == 4, "Wrong number of Lines" );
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
            Exception::test( nb_units <= 1,
                "A Line should be in at most one StratigraphicUnit" );
        }
        Exception::test( well.nb_stratigraphic_units() == 2,
            "The unit of the top C, without Line left, should not be "
            "created" );
        for( const auto& unit : well.stratigraphic_units() )
        {
            Exception::test( well.nb_items( unit.id() ) != 0,
                "A StratigraphicUnit should not be empty" );
            Exception::test( unit.name() == "A" || unit.name() == "B",
                "Unexpected StratigraphicUnit ", unit.name().value_or( "" ) );
            Exception::test(
                well.nb_items( unit.id() ) == ( unit.name() == "A" ? 2 : 1 ),
                "Wrong number of Lines in the unit ",
                unit.name().value_or( "" ) );
        }
    }
} // namespace

int main()
{
    try
    {
        geode::OpenGeodeGeosciencesIOModelLibrary::initialize();
        geode::Logger::set_level( geode::Logger::LEVEL::trace );

        test_las2();
        test_las2_wrapped();
        test_las3();
        test_wellhead();
        test_overlapping_tops();

        geode::Logger::info( "[TEST SUCCESS]" );

        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
