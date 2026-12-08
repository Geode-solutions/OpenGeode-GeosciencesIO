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
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <vector>

#include <absl/algorithm/container.h>
#include <absl/strings/match.h>
#include <absl/strings/str_cat.h>

#include <geode/basic/assert.hpp>
#include <geode/basic/logger.hpp>
#include <geode/basic/logger_client.hpp>
#include <geode/basic/logger_manager.hpp>
#include <geode/basic/range.hpp>
#include <geode/basic/types.hpp>

#include <geode/geometry/point.hpp>

#include <geode/mesh/core/coordinate_reference_system.hpp>
#include <geode/mesh/core/coordinate_reference_system_manager.hpp>
#include <geode/mesh/core/edged_curve.hpp>
#include <geode/mesh/core/point_set.hpp>

#include <geode/model/helpers/convert_to_wire.hpp>
#include <geode/model/mixin/core/corner.hpp>
#include <geode/model/mixin/core/line.hpp>

#include <geode/geosciences/explicit/mixin/core/horizon.hpp>
#include <geode/geosciences/explicit/mixin/core/stratigraphic_unit.hpp>
#include <geode/geosciences/explicit/representation/core/well.hpp>
#include <geode/geosciences/explicit/representation/io/well_input.hpp>

#include <geode/geosciences_io/model/common.hpp>
#include <geode/geosciences_io/model/internal/desurvey.hpp>

// Fixtures drillholes_collars*.csv are generated (not from a public source):
// H_VERT is vertical without survey, H_INCL has a constant dip of -60 and an
// azimuth of 90 (inclination 30 from the vertical, towards the east), H_GAP
// is vertical with a gap (10 to 20) between its intervals.
//
// Fixtures yamarna_collars*.csv: lithology of the holes dd0001 and dd0004 of
// https://github.com/markdlindsay/drilling
// (data-raw/FiveYamarnaHoles_withID.csv), MIT licence, (c) 2018 M. D. Lindsay.
// Trimmed to the first 15 observed lithology runs of each hole. Depth_m (a
// jittered 0.5 m bin centre) is snapped to the 0.5 m bin containing it; bins
// missing between two equal codes are bridged; "Xobs" runs are left as gaps
// (dd0001: 71 to 72.5 m); the dd0001 start before 57 m is unlogged in the
// source. The collars are generated (no coordinates and no survey in the
// source); DEPTH is the last kept TO.

namespace
{
    using Exception = geode::OpenGeodeGeosciencesIOModelException;
    using Station = geode::internal::SurveyStation;

    void check_point( const geode::Point3D& point,
        const std::array< double, 3 >& answer,
        std::string_view what )
    {
        Exception::test( point.inexact_equal( geode::Point3D{ answer } ),
            "Wrong point for ", what, ": ", point.string() );
    }

    void test_desurvey()
    {
        const geode::Point3D collar{ { 10., 20., 100. } };
        const std::vector< double > depths{ 0., 5., 30. };
        const auto vertical = geode::internal::desurvey( collar, {}, depths );
        check_point( vertical[0], { { 10., 20., 100. } }, "vertical 0" );
        check_point( vertical[1], { { 10., 20., 95. } }, "vertical 5" );
        check_point( vertical[2], { { 10., 20., 70. } }, "vertical 30" );

        // Constant inclination of 30 degrees towards the east
        const std::vector< Station > constant{ { 0., 30., 90. },
            { 100., 30., 90. } };
        const auto inclined = geode::internal::desurvey(
            collar, constant, std::vector< double >{ 10., 150. } );
        check_point( inclined[0], { { 15., 20., 100. - 5. * std::sqrt( 3. ) } },
            "inclined 10" );
        check_point( inclined[1],
            { { 85., 20., 100. - 75. * std::sqrt( 3. ) } }, "inclined 150" );

        // Quarter of circle from the vertical to the horizontal towards the
        // north, of length 20: radius 40 / pi
        const std::vector< Station > curved{ { 0., 0., 0. }, { 20., 90., 0. } };
        const auto radius = 40. / M_PI;
        const auto arc = geode::internal::desurvey(
            collar, curved, std::vector< double >{ 10., 20., 30. } );
        const auto sqrt_half = std::sqrt( 0.5 );
        check_point( arc[0],
            { { 10., 20. + radius * ( 1. - sqrt_half ),
                100. - radius * sqrt_half } },
            "arc middle" );
        check_point(
            arc[1], { { 10., 20. + radius, 100. - radius } }, "arc end" );
        check_point(
            arc[2], { { 10., 30. + radius, 100. - radius } }, "after the arc" );
    }

    template < typename Mesh >
    geode::Point3D position( const Mesh& mesh, geode::index_t vertex )
    {
        return mesh.coordinate_reference_system_manager3D()
            .active_coordinate_reference_system()
            .point( vertex );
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
        throw Exception{ nullptr, geode::OpenGeodeException::TYPE::data,
            "No StratigraphicUnit named ", name };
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
        throw Exception{ nullptr, geode::OpenGeodeException::TYPE::data,
            "No Horizon named ", name };
    }

    const geode::Well& well_named(
        const std::vector< geode::Well >& wells, std::string_view name )
    {
        for( const auto& well : wells )
        {
            if( well.name() == name )
            {
                return well;
            }
        }
        throw Exception{ nullptr, geode::OpenGeodeException::TYPE::data,
            "No Well named ", name };
    }

    /*!
     * Checks the Lines in the order of abscissa: start and end abscissas,
     * and the unit of each Line (empty for none).
     */
    void check_lines( const geode::Well& well,
        const std::vector< std::vector< double > >& bounds,
        const std::vector< std::string >& units )
    {
        const auto lines = sorted_lines( well );
        Exception::test( lines.size() == bounds.size(),
            "Wrong number of Lines"
            " in ",
            well.name().value_or( "" ) );
        for( const auto line_id : geode::Indices{ lines } )
        {
            const auto& mesh = lines[line_id]->mesh();
            Exception::test(
                std::fabs( mesh.point( 0 ).value( 0 ) - bounds[line_id][0] )
                        < geode::GLOBAL_EPSILON
                    && std::fabs(
                           mesh.point( mesh.nb_vertices() - 1 ).value( 0 )
                           - bounds[line_id][1] )
                           < geode::GLOBAL_EPSILON,
                "Wrong abscissas of Line ", line_id, " in ",
                well.name().value_or( "" ) );
            for( const auto& unit : well.stratigraphic_units() )
            {
                Exception::test(
                    well.is_stratigraphic_unit_item( *lines[line_id], unit )
                        == ( unit.name() == units[line_id] ),
                    "Wrong StratigraphicUnit of Line ", line_id, " in ",
                    well.name().value_or( "" ) );
            }
        }
    }

    void test_collar_survey_intervals()
    {
        const auto filename =
            absl::StrCat( geode::DATA_PATH, "drillholes_collars.csv" );
        Exception::test( geode::is_well_loadable( filename ).value() == 1,
            "The collar file should be loadable" );
        const auto additional = geode::well_additional_files( filename );
        Exception::test( additional.optional_files.size() == 3
                             && !additional.optional_files[0].is_missing
                             && !additional.optional_files[1].is_missing
                             && additional.optional_files[2].is_missing,
            "The survey and intervals files should be found, the markers "
            "file is optional and missing" );
        const auto wells = geode::load_well( filename );
        Exception::test( wells.size() == 3, "Wrong number of Wells" );

        const auto& vertical = well_named( wells, "H_VERT" );
        Exception::test( vertical.nb_corners() == 4
                             && vertical.nb_stratigraphic_units() == 2,
            "Wrong structure of H_VERT" );
        check_lines( vertical, { { 0., 5. }, { 5., 12. }, { 12., 20. } },
            { "Clay", "Sand", "Clay" } );
        const auto vertical_lines = sorted_lines( vertical );
        check_point( position( vertical_lines.front()->mesh(), 0 ),
            { { 100., 200., 50. } }, "H_VERT collar" );
        const auto& vertical_last = vertical_lines.back()->mesh();
        check_point( position( vertical_last, vertical_last.nb_vertices() - 1 ),
            { { 100., 200., 30. } }, "H_VERT end" );

        const auto& inclined = well_named( wells, "H_INCL" );
        Exception::test( inclined.nb_corners() == 3
                             && inclined.nb_stratigraphic_units() == 2,
            "Wrong structure of H_INCL" );
        check_lines(
            inclined, { { 0., 10. }, { 10., 20. } }, { "Clay", "Sand" } );
        const auto inclined_lines = sorted_lines( inclined );
        const auto& first = inclined_lines.front()->mesh();
        check_point( position( first, first.nb_vertices() - 1 ),
            { { 305., 400., 60. - 5. * std::sqrt( 3. ) } }, "H_INCL boundary" );
        const auto& last = inclined_lines.back()->mesh();
        check_point( position( last, last.nb_vertices() - 1 ),
            { { 310., 400., 60. - 10. * std::sqrt( 3. ) } }, "H_INCL end" );

        const auto& gap = well_named( wells, "H_GAP" );
        Exception::test(
            gap.nb_corners() == 4 && gap.nb_stratigraphic_units() == 2,
            "Wrong structure of H_GAP" );
        check_lines( gap, { { 0., 10. }, { 10., 20. }, { 20., 30. } },
            { "Clay", "", "Sand" } );
    }

    class WarningRecorder : public geode::LoggerClient
    {
    public:
        static void start()
        {
            static const auto registered = [] {
                geode::LoggerManager::register_client(
                    std::make_unique< WarningRecorder >() );
                return true;
            }();
            geode_unused( registered );
            std::lock_guard< std::mutex > lock{ mutex() };
            warnings().clear();
        }

        static std::vector< std::string > recorded()
        {
            std::lock_guard< std::mutex > lock{ mutex() };
            return warnings();
        }

        void trace( const std::string& /*message*/ ) override {}
        void debug( const std::string& /*message*/ ) override {}
        void info( const std::string& /*message*/ ) override {}
        void warning( const std::string& message ) override
        {
            std::lock_guard< std::mutex > lock{ mutex() };
            warnings().push_back( message );
        }
        void error( const std::string& /*message*/ ) override {}
        void critical( const std::string& /*message*/ ) override {}

    private:
        static std::mutex& mutex()
        {
            static std::mutex mutex;
            return mutex;
        }

        static std::vector< std::string >& warnings()
        {
            static std::vector< std::string > warnings;
            return warnings;
        }
    };

    void write_file( std::string_view filename, std::string_view content )
    {
        std::ofstream file{ geode::to_string( filename ) };
        file << content;
    }

    void test_variants()
    {
        write_file( "variants.csv", "bhid,East,North,RL\nA,0,0,10\nB,5,5,0\n" );
        write_file( "variants_survey.csv",
            "bhid,depth,incl,azi\nA,0,90,0\nA,10,90,0\n" );
        write_file( "variants_intervals.csv",
            "bhid,from,to,rock\nA,0,6,Basalt\nA,4,8,Granite\n"
            "A,8,10,Basalt\nB,0,3,Basalt\n" );
        const auto wells = geode::load_well( "variants.csv" );
        Exception::test( wells.size() == 2, "Wrong number of Wells" );
        const auto& well_a = well_named( wells, "A" );
        // Horizontal hole towards the north; the overlapping interval is
        // skipped and nothing is in two units
        const auto& end = sorted_lines( well_a ).back()->mesh();
        check_point( position( end, end.nb_vertices() - 1 ),
            { { 0., 10., 10. } }, "horizontal hole end" );
        Exception::test( well_a.nb_stratigraphic_units() == 1,
            "The overlapping interval should not create a unit" );
        check_lines( well_a, { { 0., 6. }, { 6., 8. }, { 8., 10. } },
            { "Basalt", "", "Basalt" } );
        // Length of B is the end of its only interval, vertical
        const auto& well_b = well_named( wells, "B" );
        Exception::test( well_b.nb_lines() == 1, "Wrong Lines of B" );
    }

    void test_curved_hole()
    {
        // Quarter of circle of length 20 from the vertical to the north, then
        // straight to 30; the interval boundary at 10 is mid-arc
        write_file( "curved.csv", "HOLEID,X,Y,Z,DEPTH\nC,10,20,100,30\n" );
        write_file( "curved_survey.csv",
            "HOLEID,DEPTH,INCL,AZIMUTH\nC,0,0,0\nC,20,90,0\n" );
        write_file( "curved_intervals.csv",
            "HOLEID,FROM,TO,LITHO\nC,0,10,Clay\nC,10,30,Sand\n" );
        const auto wells = geode::load_well( "curved.csv" );
        Exception::test( wells.size() == 1, "Wrong number of Wells" );
        const auto& well = wells.front();
        const std::vector< geode::internal::SurveyStation > stations{
            { 0., 0., 0. }, { 20., 90., 0. }
        };
        const std::vector< double > depths{ 0., 10. };
        const geode::Point3D collar{ { 10., 20., 100. } };
        const auto points =
            geode::internal::desurvey( collar, stations, depths );
        // Chord of the half arc: 2 R sin(pi / 8) with R = 40 / pi, shorter
        // than the measured depth
        const auto chord = 2. * ( 40. / M_PI ) * std::sin( M_PI / 8. );
        Exception::test( chord < 10. - geode::GLOBAL_EPSILON,
            "The polyline length should be shorter than the depth" );
        const auto lines = sorted_lines( well );
        Exception::test( lines.size() == 2, "Wrong number of Lines" );
        const auto& first = lines.front()->mesh();
        const auto end = first.nb_vertices() - 1;
        Exception::test( first.point( end ).value( 0 ) == 10.,
            "The Line end abscissa should be the measured depth" );
        const auto& last = lines.back()->mesh();
        Exception::test( last.point( last.nb_vertices() - 1 ).value( 0 ) == 30.,
            "The Well end abscissa should be its measured depth" );
        check_point( position( first, end ),
            { { points[1].value( 0 ), points[1].value( 1 ),
                points[1].value( 2 ) } },
            "Corner mid-arc" );
    }

    void test_curved_hole_corner_at_measured_depth()
    {
        // Same quarter of circle; the interval boundaries 5 and 15 are on the
        // arc, given in measured depth
        write_file( "curved_md.csv", "HOLEID,X,Y,Z,DEPTH\nM,10,20,100,30\n" );
        write_file( "curved_md_survey.csv",
            "HOLEID,DEPTH,INCL,AZIMUTH\nM,0,0,0\nM,20,90,0\n" );
        write_file(
            "curved_md_intervals.csv", "HOLEID,FROM,TO,LITHO\nM,5,15,Clay\n" );
        const auto wells = geode::load_well( "curved_md.csv" );
        Exception::test( wells.size() == 1, "Wrong number of Wells" );
        const auto& well = wells.front();
        std::vector< double > corner_abscissas;
        for( const auto& corner : well.corners() )
        {
            corner_abscissas.push_back( corner.mesh().point( 0 ).value( 0 ) );
        }
        absl::c_sort( corner_abscissas );
        Exception::test(
            corner_abscissas == std::vector< double >{ 0., 5., 15., 30. },
            "The Corner abscissas should be the measured depths exactly" );
        const std::vector< geode::internal::SurveyStation > stations{
            { 0., 0., 0. }, { 20., 90., 0. }
        };
        const std::vector< double > depths{ 5., 15. };
        const auto points = geode::internal::desurvey(
            geode::Point3D{ { 10., 20., 100. } }, stations, depths );
        for( const auto depth_id : geode::Indices{ depths } )
        {
            Exception::test(
                geode::wire_trajectory_point( well, depths[depth_id] )
                    .inexact_equal( points[depth_id] ),
                "Wrong 3D point of the Corner at MD ", depths[depth_id] );
        }
        check_lines( well, { { 0., 5. }, { 5., 15. }, { 15., 30. } },
            { "", "Clay", "" } );
    }

    // Synthetic example of issue #223: W1 has intervals and 3 markers, W2 only
    // a marker, W3 one interval. No survey: the holes are vertical.
    void test_markers()
    {
        const auto filename =
            absl::StrCat( geode::DATA_PATH, "issue224_collars.csv" );
        const auto additional = geode::well_additional_files( filename );
        Exception::test( additional.optional_files.size() == 3
                             && additional.optional_files[0].is_missing
                             && !additional.optional_files[1].is_missing
                             && !additional.optional_files[2].is_missing,
            "The intervals and markers files should be found, not the "
            "survey" );
        const auto wells = geode::load_well( filename );
        Exception::test( wells.size() == 3, "Wrong number of Wells" );

        const auto& well1 = well_named( wells, "W1" );
        Exception::test( well1.nb_horizons() == 3, "W1 needs 3 Horizons" );
        Exception::test( well1.nb_stratigraphic_units() == 4,
            "W1 needs 4 StratigraphicUnits" );
        Exception::test( well1.nb_corners() == 5, "W1 needs 5 Corners" );
        for( const auto& marker :
            std::vector< std::pair< std::string, double > >{
                { "base_A", 8.1 }, { "base_B", 13.8 }, { "base_C", 68.8 } } )
        {
            const auto& horizon = horizon_named( well1, marker.first );
            geode::index_t nb_corners{ 0 };
            for( const auto& corner : well1.horizon_items( horizon ) )
            {
                nb_corners++;
                const auto& mesh = corner.mesh();
                Exception::test( mesh.point( 0 ).value( 0 ) == marker.second,
                    "Wrong abscissa of ", marker.first );
                check_point( position( mesh, 0 ),
                    { { 1000., 2000., 3756. - marker.second } }, marker.first );
            }
            Exception::test(
                nb_corners == 1, "Wrong number of Corners in ", marker.first );
        }
        for( const auto* unit : { "A", "B", "C", "D" } )
        {
            unit_named( well1, unit );
        }
        check_lines( well1,
            { { 0., 8.1 }, { 8.1, 13.8 }, { 13.8, 68.8 }, { 68.8, 128. } },
            { "A", "B", "C", "D" } );

        const auto& well2 = well_named( wells, "W2" );
        Exception::test( well2.nb_horizons() == 1
                             && well2.nb_stratigraphic_units() == 0
                             && well2.nb_corners() == 3,
            "Wrong structure of W2" );
        const auto& base_c = horizon_named( well2, "base_C" );
        for( const auto& corner : well2.horizon_items( base_c ) )
        {
            Exception::test( corner.mesh().point( 0 ).value( 0 ) == 77.5,
                "Wrong abscissa of base_C in W2" );
            check_point( position( corner.mesh(), 0 ),
                { { 3500., 1800., 3756. - 77.5 } }, "base_C in W2" );
        }
        check_lines( well2, { { 0., 77.5 }, { 77.5, 200. } }, { "", "" } );

        const auto& well3 = well_named( wells, "W3" );
        Exception::test(
            well3.nb_horizons() == 0 && well3.nb_stratigraphic_units() == 1,
            "Wrong structure of W3" );
        unit_named( well3, "D" );
        check_lines( well3, { { 0., 358. } }, { "D" } );
    }

    void test_interval_clipped()
    {
        write_file( "clipped.csv", "HOLEID,X,Y,Z,DEPTH\nK,0,0,0,20\n" );
        write_file( "clipped_intervals.csv",
            "HOLEID,FROM,TO,LITHO\nK,0,10,Clay\nK,10,30,Sand\n" );
        WarningRecorder::start();
        const auto wells = geode::load_well( "clipped.csv" );
        Exception::test( wells.size() == 1, "Wrong number of Wells" );
        check_lines(
            wells.front(), { { 0., 10. }, { 10., 20. } }, { "Clay", "Sand" } );
        const auto warnings = WarningRecorder::recorded();
        Exception::test( absl::c_any_of( warnings,
                             []( const std::string& warning ) {
                                 return absl::StrContains( warning,
                                     "the interval Sand is clipped at the max "
                                     "depth of the hole (20)" );
                             } ),
            "Clipping an interval at the max depth should be warned" );
    }

    void test_markers_skipped()
    {
        write_file( "skipped.csv", "HOLEID,X,Y,Z,TD\nA,0,0,10,20\n" );
        write_file( "skipped_markers.csv",
            "HOLEID,DEPTH,SURFACE\nA,5,top_a\nA,25,too_deep\n"
            "Z,5,unknown_hole\nA,5,top_b\n" );
        const auto wells = geode::load_well( "skipped.csv" );
        Exception::test( wells.size() == 1, "Wrong number of Wells" );
        const auto& well = wells.front();
        Exception::test( well.nb_horizons() == 2 && well.nb_corners() == 3,
            "Only the valid markers should be read, sharing a Corner" );
        horizon_named( well, "top_a" );
        horizon_named( well, "top_b" );
    }

    // Real lithology codes (see the header). Expected Lines are rebuilt from
    // the intervals file: one per interval, plus a gap Line before an interval
    // that does not start where the previous one ends (or at 0).
    void test_yamarna()
    {
        const auto filename =
            absl::StrCat( geode::DATA_PATH, "yamarna_collars.csv" );
        const auto wells = geode::load_well( filename );
        Exception::test( wells.size() == 2, "Wrong number of Wells" );
        // x, y, z, depth
        const std::array< std::array< double, 4 >, 2 > collars{
            { { 450000., 6700000., 480., 356. },
                { 450250., 6700400., 482., 69. } }
        };
        std::ifstream intervals{ absl::StrCat(
            geode::DATA_PATH, "yamarna_collars_intervals.csv" ) };
        Exception::test( intervals.good(), "Cannot open the intervals file" );
        std::string line;
        std::getline( intervals, line );
        struct Interval
        {
            std::string hole;
            double from;
            double to;
            std::string code;
        };
        std::vector< Interval > all;
        while( std::getline( intervals, line ) )
        {
            std::vector< std::string > cells;
            std::string cell;
            std::istringstream stream{ line };
            while( std::getline( stream, cell, ',' ) )
            {
                cells.push_back( cell );
            }
            all.push_back( { cells[0], std::stod( cells[1] ),
                std::stod( cells[2] ), cells[3] } );
        }
        const std::array< std::string, 2 > names{ "dd0001", "dd0004" };
        for( const auto hole_id : geode::Range{ 2 } )
        {
            const auto& well = well_named( wells, names[hole_id] );
            std::vector< std::vector< double > > bounds;
            std::vector< std::string > units;
            std::vector< std::string > codes;
            double position_end{ 0. };
            for( const auto& interval : all )
            {
                if( interval.hole != names[hole_id] )
                {
                    continue;
                }
                if( interval.from > position_end )
                {
                    bounds.push_back( { position_end, interval.from } );
                    units.emplace_back( "" );
                }
                bounds.push_back( { interval.from, interval.to } );
                units.push_back( interval.code );
                if( absl::c_find( codes, interval.code ) == codes.end() )
                {
                    codes.push_back( interval.code );
                }
                position_end = interval.to;
            }
            Exception::test( position_end == collars[hole_id][3],
                "The collar depth should be the last TO" );
            check_lines( well, bounds, units );
            Exception::test( well.nb_stratigraphic_units() == codes.size(),
                "Wrong number of StratigraphicUnits in ", names[hole_id] );
            for( const auto& code : codes )
            {
                unit_named( well, code );
            }
            const auto lines = sorted_lines( well );
            const auto& first = lines.front()->mesh();
            const auto& last = lines.back()->mesh();
            check_point( position( first, 0 ),
                { { collars[hole_id][0], collars[hole_id][1],
                    collars[hole_id][2] } },
                "top of Yamarna hole" );
            check_point( position( last, last.nb_vertices() - 1 ),
                { { collars[hole_id][0], collars[hole_id][1],
                    collars[hole_id][2] - collars[hole_id][3] } },
                "bottom of Yamarna hole" );
        }
    }

    void test_not_loadable()
    {
        Exception::test(
            geode::is_well_loadable(
                absl::StrCat( geode::DATA_PATH, "bathy_IrishSea_XYZ.csv" ) )
                    .value()
                == 0,
            "A csv without collar header should not be loadable as Well" );
        Exception::test(
            geode::is_well_loadable( absl::StrCat( geode::DATA_PATH,
                                         "drillholes_collars_survey.csv" ) )
                    .value()
                == 0,
            "A survey table should not be loadable as Well" );
    }
} // namespace

int main()
{
    try
    {
        geode::OpenGeodeGeosciencesIOModelLibrary::initialize();
        geode::Logger::set_level( geode::Logger::LEVEL::trace );

        test_desurvey();
        test_collar_survey_intervals();
        test_variants();
        test_curved_hole();
        test_curved_hole_corner_at_measured_depth();
        test_markers();
        test_markers_skipped();
        test_interval_clipped();
        test_yamarna();
        test_not_loadable();

        geode::Logger::info( "[TEST SUCCESS]" );

        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
