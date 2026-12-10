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
#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <absl/strings/match.h>
#include <absl/strings/str_cat.h>

#include <geode/basic/attribute_manager.hpp>
#include <geode/basic/logger.hpp>
#include <geode/basic/logger_client.hpp>
#include <geode/basic/logger_manager.hpp>
#include <geode/basic/range.hpp>
#include <geode/basic/variable_attribute.hpp>

#include <geode/geometry/point.hpp>

#include <geode/mesh/builder/edged_curve_builder.hpp>
#include <geode/mesh/core/coordinate_reference_system.hpp>
#include <geode/mesh/core/coordinate_reference_system_manager.hpp>
#include <geode/mesh/core/edged_curve.hpp>
#include <geode/mesh/core/point_set.hpp>

#include <geode/model/helpers/component_mesh_point3d.hpp>
#include <geode/model/helpers/convert_to_wire.hpp>
#include <geode/model/mixin/core/corner.hpp>
#include <geode/model/mixin/core/line.hpp>

#include <geode/geosciences/explicit/geometry/geographic_coordinate_system.hpp>
#include <geode/geosciences/explicit/mixin/core/horizon.hpp>
#include <geode/geosciences/explicit/mixin/core/stratigraphic_unit.hpp>
#include <geode/geosciences/explicit/representation/builder/well_builder.hpp>
#include <geode/geosciences/explicit/representation/core/well.hpp>
#include <geode/geosciences/explicit/representation/io/well_input.hpp>

#include <geode/geosciences_io/model/common.hpp>
#include <geode/geosciences_io/model/helpers/petrel_well_tops.hpp>

// petrel_well_heads.txt and petrel_well_tops.txt are generated from the
// documented Petrel ASCII export layouts (see tests/data/README.md).

namespace
{
    constexpr double TOLERANCE = 1e-6;

    template < typename... Args >
    void test( bool condition, const Args&... message )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            condition, message... );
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

    geode::Point3D trajectory_point( const geode::Corner1D& corner )
    {
        return corner.mesh()
            .coordinate_reference_system_manager3D()
            .find_coordinate_reference_system(
                geode::COMPONENT_MESH_3D_CRS_NAME )
            .point( 0 );
    }

    double length_of( const geode::Well& well )
    {
        double length{ 0 };
        for( const auto& line : well.lines() )
        {
            const auto& mesh = line.mesh();
            for( const auto vertex : geode::Range{ mesh.nb_vertices() } )
            {
                length = std::max( length, mesh.point( vertex ).value( 0 ) );
            }
        }
        return length;
    }

    const geode::Horizon1D& find_horizon(
        const geode::Well& well, std::string_view name )
    {
        for( const auto& horizon : well.horizons() )
        {
            if( horizon.name() == std::optional< std::string >{ name } )
            {
                return horizon;
            }
        }
        throw geode::OpenGeodeGeosciencesIOModelException{ nullptr,
            geode::OpenGeodeException::TYPE::data, "No Horizon ", name,
            " in the Well ", well.name().value_or( "" ) };
    }

    struct HorizonCorner
    {
        double abscissa;
        geode::Point3D position;
    };

    std::vector< HorizonCorner > horizon_corners(
        const geode::Well& well, std::string_view name )
    {
        std::vector< HorizonCorner > corners;
        for( const auto& corner :
            well.horizon_items( find_horizon( well, name ) ) )
        {
            corners.push_back( { corner.mesh().point( 0 ).value( 0 ),
                trajectory_point( corner ) } );
        }
        return corners;
    }

    geode::Well& find_well(
        std::vector< geode::Well >& wells, std::string_view name )
    {
        for( auto& well : wells )
        {
            if( well.name() == std::optional< std::string >{ name } )
            {
                return well;
            }
        }
        throw geode::OpenGeodeGeosciencesIOModelException{ nullptr,
            geode::OpenGeodeException::TYPE::data, "No Well ", name };
    }

    void check_vertical_well(
        const geode::Well& well, const geode::Point3D& head, double depth )
    {
        test( well.nb_corners() == 2 && well.nb_lines() == 1,
            "A vertical Well should have 2 Corners and 1 Line" );
        test( std::fabs( length_of( well ) - depth ) < TOLERANCE,
            "Wrong TD of the Well" );
        std::vector< geode::Point3D > ends;
        for( const auto& corner : well.corners() )
        {
            ends.push_back( trajectory_point( corner ) );
        }
        const geode::Point3D bottom{ { head.value( 0 ), head.value( 1 ),
            head.value( 2 ) - depth } };
        test(
            ( ends[0].inexact_equal( head ) && ends[1].inexact_equal( bottom ) )
                || ( ends[1].inexact_equal( head )
                     && ends[0].inexact_equal( bottom ) ),
            "Wrong ends of the vertical Well" );
    }

    void check_heads( std::vector< geode::Well >& wells )
    {
        test( wells.size() == 3, "The heads file should give 3 Wells" );
        check_vertical_well( find_well( wells, "Well A" ),
            geode::Point3D{ { 1000., 2000., 25. } }, 1500. );
        check_vertical_well( find_well( wells, "Well B" ),
            geode::Point3D{ { 1500.5, 2100.25, 30. } }, 800. );
        check_vertical_well( find_well( wells, "H3" ),
            geode::Point3D{ { 1800., 2400., 12.5 } }, 2000. );
    }

    void check_well_a( const geode::Well& well )
    {
        test( well.nb_horizons() == 2, "Well A should have 2 Horizons" );
        test( well.nb_corners() == 4 && well.nb_lines() == 3,
            "Well A should have 4 Corners and 3 Lines" );
        const auto top = horizon_corners( well, "Top Chalk" );
        const auto base = horizon_corners( well, "Base Chalk" );
        test( top.size() == 1 && base.size() == 1,
            "One Corner per Horizon in Well A" );
        test( top.front().abscissa == 500.,
            "Wrong abscissa of Top Chalk in Well A" );
        test( top.front().position.inexact_equal(
                  geode::Point3D{ { 1000., 2000., -475. } } ),
            "Wrong position of Top Chalk in Well A" );
        test( base.front().position.inexact_equal(
                  geode::Point3D{ { 1000., 2000., -975. } } ),
            "Wrong position of Base Chalk in Well A" );
        test( std::fabs( length_of( well ) - 1500. ) < TOLERANCE,
            "Well A length should be unchanged" );
    }

    void check_well_b( const geode::Well& well )
    {
        test( well.nb_horizons() == 1 && well.nb_corners() == 3,
            "Well B should only have the valid Top Chalk" );
        const auto top = horizon_corners( well, "Top Chalk" );
        test( top.size() == 1
                  && top.front().position.inexact_equal(
                      geode::Point3D{ { 1500.5, 2100.25, -370. } } ),
            "Wrong Top Chalk in Well B" );
    }

    void check_tops_on_heads()
    {
        auto wells = geode::load_well(
            absl::StrCat( geode::DATA_PATH, "petrel_well_heads.txt" ) );
        check_heads( wells );
        wells = geode::apply_petrel_well_tops( std::move( wells ),
            absl::StrCat( geode::DATA_PATH, "petrel_well_tops.txt" ) );
        test( wells.size() == 3, "Applying tops should keep the Wells" );
        check_well_a( find_well( wells, "Well A" ) );
        check_well_b( find_well( wells, "Well B" ) );
        test( find_well( wells, "H3" ).nb_horizons() == 0, "H3 has no tops" );
    }

    void check_tops_on_dev()
    {
        const auto filename = absl::StrCat( geode::DATA_PATH, "test_well.dev" );
        auto wells = geode::load_well( filename );
        const auto length = length_of( wells.front() );
        const auto md_ids = wells.front()
                                .lines()
                                .begin()
                                .operator*()
                                .mesh()
                                .vertex_attribute_manager()
                                .attribute_ids_matching_name( "MD" );
        test( md_ids.has_value(), "The .dev Well should have an MD log" );
        wells = geode::apply_petrel_well_tops( std::move( wells ),
            absl::StrCat( geode::DATA_PATH, "petrel_well_tops.txt" ) );
        const auto& well = wells.front();
        test( well.name().value_or( "" ) == "TEST" && well.nb_horizons() == 2
                  && well.nb_corners() == 4 && well.nb_lines() == 3,
            "The .dev Well should get 2 Horizons through 2 new Corners" );
        test( std::fabs( length_of( well ) - length ) < TOLERANCE,
            "The length of the .dev Well should be unchanged" );
        const auto top = horizon_corners( well, "Top Chalk" );
        const auto base = horizon_corners( well, "Base Chalk" );
        test( top.size() == 1 && base.size() == 1,
            "One Corner per Horizon in the .dev Well" );
        const auto top_abscissa = top.front().abscissa;
        const auto base_abscissa = base.front().abscissa;
        test( top_abscissa > 0. && top_abscissa < base_abscissa
                  && base_abscissa < length,
            "The Corners of the .dev Well should be in order along it" );
        test( top_abscissa == 1000. && base_abscissa == 3000.,
            "The abscissa of the tops should be their MD" );
        for( const auto& [name, depth] : { std::pair{ "Top Chalk", 1000. },
                 std::pair{ "Base Chalk", 3000. } } )
        {
            for( const auto& corner :
                well.horizon_items( find_horizon( well, name ) ) )
            {
                auto& manager = corner.mesh().vertex_attribute_manager();
                const auto md_log =
                    manager.find_attribute< geode::VariableAttribute, double >(
                        manager.attribute_ids_matching_name( "MD" )->front() );
                test( std::fabs( md_log->value( 0 ) - depth ) < TOLERANCE,
                    "The MD log of the Corner of ", name, " should be its MD" );
            }
        }
        test( top.front().position.value( 2 ) < 167.9
                  && top.front().position.value( 2 )
                         > base.front().position.value( 2 ),
            "The Corners should be going down the trajectory" );
        const auto logs = ( *well.lines().begin() )
                              .mesh()
                              .vertex_attribute_manager()
                              .attribute_ids_matching_name( "MD" );
        test( logs.has_value(), "The MD log should be kept" );
    }
    struct GeologySnapshot
    {
        std::map< std::string, std::set< double > > horizons;
        std::map< std::string, double > unit_lengths;
        std::map< std::string, std::set< double > > unit_ends;
        std::map< std::string, std::map< double, double > > logs;
        geode::index_t nb_corners;
        geode::index_t nb_lines;
    };

    double rounded( double value )
    {
        return std::round( value * 1e6 ) / 1e6;
    }

    GeologySnapshot snapshot( const geode::Well& well )
    {
        GeologySnapshot result{ {}, {}, {}, {}, well.nb_corners(),
            well.nb_lines() };
        for( const auto& horizon : well.horizons() )
        {
            auto& abscissas = result.horizons[horizon.name().value_or( "" )];
            for( const auto& corner : well.horizon_items( horizon ) )
            {
                abscissas.insert(
                    rounded( corner.mesh().point( 0 ).value( 0 ) ) );
            }
        }
        for( const auto& unit : well.stratigraphic_units() )
        {
            const auto name = unit.name().value_or( "" );
            result.unit_lengths[name] = 0;
            for( const auto& line : well.stratigraphic_unit_items( unit ) )
            {
                const auto& mesh = line.mesh();
                const auto start = mesh.point( 0 ).value( 0 );
                const auto end =
                    mesh.point( mesh.nb_vertices() - 1 ).value( 0 );
                result.unit_lengths[name] += end - start;
                result.unit_ends[name].insert( rounded( start ) );
                result.unit_ends[name].insert( rounded( end ) );
            }
        }
        for( const auto& line : well.lines() )
        {
            const auto& mesh = line.mesh();
            auto& manager = mesh.vertex_attribute_manager();
            for( const auto name : { "GR", "RHOB" } )
            {
                const auto ids = manager.attribute_ids_matching_name( name );
                if( !ids )
                {
                    continue;
                }
                const auto attribute =
                    manager.find_attribute< geode::VariableAttribute, double >(
                        ids->front() );
                for( const auto vertex : geode::Range{ mesh.nb_vertices() } )
                {
                    result.logs[name]
                               [rounded( mesh.point( vertex ).value( 0 ) )] =
                        attribute->value( vertex );
                }
            }
        }
        return result;
    }

    void check_geology_kept(
        const GeologySnapshot& before, const GeologySnapshot& after )
    {
        for( const auto& [name, abscissas] : before.horizons )
        {
            const auto it = after.horizons.find( name );
            test( it != after.horizons.end(),
                "An existing Horizon should be kept" );
            test( std::includes( it->second.begin(), it->second.end(),
                      abscissas.begin(), abscissas.end() ),
                "The Corners of an existing Horizon should be kept" );
        }
        for( const auto& [name, length] : before.unit_lengths )
        {
            const auto it = after.unit_lengths.find( name );
            test( it != after.unit_lengths.end()
                      && std::fabs( it->second - length ) < TOLERANCE
                      && it->second > 0,
                "The Lines of an existing unit should be kept" );
            const auto& ends = after.unit_ends.at( name );
            test( std::includes( ends.begin(), ends.end(),
                      before.unit_ends.at( name ).begin(),
                      before.unit_ends.at( name ).end() ),
                "The extent of an existing unit should be kept" );
        }
        for( const auto& [name, values] : before.logs )
        {
            for( const auto& [abscissa, value] : values )
            {
                const auto it = after.logs.at( name ).find( abscissa );
                test(
                    it != after.logs.at( name ).end()
                        && ( ( std::isnan( value ) && std::isnan( it->second ) )
                             || std::fabs( it->second - value ) < TOLERANCE ),
                    "A log value should be kept at ", name, " ", abscissa );
            }
        }
    }

    void check_tops_on_geology()
    {
        auto wells = geode::load_well(
            absl::StrCat( geode::DATA_PATH, "well_markers.wl" ) );
        const auto tops =
            absl::StrCat( geode::DATA_PATH, "petrel_well_tops_geology.txt" );
        const auto before = snapshot( wells.front() );
        test( !before.horizons.empty() && !before.unit_lengths.empty()
                  && !before.logs.empty(),
            "well_a should hold Horizons, units and logs" );
        wells = geode::apply_petrel_well_tops( std::move( wells ), tops );
        test( wells.size() == 2, "Applying tops should keep the Wells" );
        const auto after = snapshot( wells.front() );
        test( after.horizons.size() == before.horizons.size() + 2
                  && after.nb_corners == before.nb_corners + 2,
            "Two Corners and two Horizons should be added to well_a" );
        check_geology_kept( before, after );

        wells = geode::apply_petrel_well_tops( std::move( wells ), tops );
        const auto twice = snapshot( wells.front() );
        test( twice.horizons == after.horizons
                  && twice.unit_lengths == after.unit_lengths
                  && twice.nb_corners == after.nb_corners
                  && twice.nb_lines == after.nb_lines,
            "Applying the same tops twice should change nothing" );
        check_geology_kept( before, twice );
    }

    void check_tops_on_json()
    {
        auto wells =
            geode::load_well( absl::StrCat( geode::DATA_PATH, "data.json" ) );
        wells = geode::apply_petrel_well_tops( std::move( wells ),
            absl::StrCat( geode::DATA_PATH, "petrel_well_tops_geology.txt" ) );
        const auto& well = find_well( wells, "drillhole_0" );
        test( well.nb_corners() == 3 && well.nb_horizons() == 1,
            "drillhole_0 should get one Corner and one Horizon" );
        const auto check_crs = []( const auto& mesh ) {
            const auto* crs =
                dynamic_cast< const geode::GeographicCoordinateSystem3D* >(
                    &mesh.coordinate_reference_system_manager3D()
                        .find_coordinate_reference_system(
                            geode::COMPONENT_MESH_3D_CRS_NAME ) );
            test( crs != nullptr && crs->info().authority_code() == "EPSG:3949",
                "The geographic CRS should survive the rebuild" );
        };
        for( const auto& corner : well.corners() )
        {
            check_crs( corner.mesh() );
        }
        for( const auto& line : well.lines() )
        {
            check_crs( line.mesh() );
        }
    }

    std::optional< double > log_value_at(
        const geode::Well& well, std::string_view name, double abscissa )
    {
        for( const auto& line : well.lines() )
        {
            const auto& mesh = line.mesh();
            const auto ids =
                mesh.vertex_attribute_manager().attribute_ids_matching_name(
                    name );
            test( ids.has_value(), "Every Line should have the log ", name );
            const auto attribute =
                mesh.vertex_attribute_manager()
                    .find_attribute< geode::VariableAttribute, double >(
                        ids->front() );
            for( const auto vertex : geode::Range{ mesh.nb_vertices() } )
            {
                if( std::fabs( mesh.point( vertex ).value( 0 ) - abscissa )
                    < TOLERANCE )
                {
                    return attribute->value( vertex );
                }
            }
        }
        return std::nullopt;
    }

    // Hand-built vertical Well of abscissas 0, 5, 10, 15 and 20 with a GR
    // log, split in two Lines at 10; the second Line has no GR log
    void check_tops_on_line_without_log()
    {
        auto curve = geode::EdgedCurve3D::create();
        auto curve_builder = geode::EdgedCurveBuilder3D::create( *curve );
        constexpr geode::index_t NB_VERTICES{ 5 };
        auto& manager = curve->vertex_attribute_manager();
        geode::AttributeValues< double > values;
        values.default_value = 0.;
        const auto gamma_id =
            manager.create_attribute< geode::VariableAttribute, double >(
                "GR", values, {} );
        for( const auto vertex : geode::Range{ NB_VERTICES } )
        {
            curve_builder->create_point( geode::Point3D{
                { 0., 0., -5. * static_cast< double >( vertex ) } } );
            if( vertex != 0 )
            {
                curve_builder->create_edge( vertex - 1, vertex );
            }
        }
        const auto gamma =
            manager.find_attribute< geode::VariableAttribute, double >(
                gamma_id );
        for( const auto vertex : geode::Range{ NB_VERTICES } )
        {
            gamma->set_value( vertex, 1. + static_cast< double >( vertex ) );
        }
        const std::array< geode::index_t, 1 > corner_vertices{ 2 };
        geode::Well well{ geode::convert_curve_into_wire(
            *curve, corner_vertices ) };
        geode::WellBuilder builder{ well };
        builder.set_name( "no_log" );
        const auto& first_line = *well.lines().begin();
        double missing_abscissa{ 0 };
        for( const auto& line : well.lines() )
        {
            if( line.id() == first_line.id() )
            {
                continue;
            }
            auto& line_manager = line.mesh().vertex_attribute_manager();
            line_manager.delete_attribute(
                line_manager.attribute_ids_matching_name( "GR" )->front() );
            missing_abscissa = line.mesh().point( 1 ).value( 0 );
        }
        const auto present_abscissa = 20. - missing_abscissa;

        const auto tops = std::string{ "no_log_tops.txt" };
        {
            std::ofstream file{ tops };
            file << "BEGIN HEADER\nX\nY\nZ\nMD\nWell\nSurface\n"
                    "END HEADER\n0.0 0.0 0.0 12.5 no_log \"Top\"\n";
        }
        std::vector< geode::Well > wells;
        wells.push_back( std::move( well ) );
        wells = geode::apply_petrel_well_tops( std::move( wells ), tops );
        const auto& rebuilt = wells.front();
        test( rebuilt.nb_horizons() == 1 && rebuilt.nb_lines() == 3,
            "The top should split the Well without log on a Line" );
        const auto missing = log_value_at( rebuilt, "GR", missing_abscissa );
        test( missing.has_value() && std::isnan( missing.value() ),
            "The log missing on a Line should get NaN values" );
        const auto present = log_value_at( rebuilt, "GR", present_abscissa );
        test(
            present.has_value()
                && std::fabs( present.value() - ( 1. + present_abscissa / 5. ) )
                       < TOLERANCE,
            "The log of the first Line should be kept" );
    }

    void check_unmatched_tops_order()
    {
        const auto tops = std::string{ "unmatched_tops.txt" };
        {
            std::ofstream file{ tops };
            file << "BEGIN HEADER\nX\nY\nZ\nMD\nWell\nSurface\n"
                    "END HEADER\n0.0 0.0 0.0 1.0 zeta \"Top\"\n"
                    "0.0 0.0 0.0 1.0 alpha \"Top\"\n"
                    "0.0 0.0 0.0 1.0 mu \"Top\"\n"
                    "0.0 0.0 0.0 2.0 alpha \"Base\"\n";
        }
        auto wells = geode::load_well(
            absl::StrCat( geode::DATA_PATH, "well_markers.wl" ) );
        WarningRecorder::start();
        wells = geode::apply_petrel_well_tops( std::move( wells ), tops );
        std::vector< std::string > unmatched;
        for( const auto& warning : WarningRecorder::recorded() )
        {
            if( absl::StrContains( warning, "not in the given Wells" ) )
            {
                unmatched.push_back( warning );
            }
        }
        test( unmatched.size() == 3
                  && absl::StrContains(
                      unmatched[0], "Skipped 2 tops of the well alpha" )
                  && absl::StrContains( unmatched[1], "of the well mu" )
                  && absl::StrContains( unmatched[2], "of the well zeta" ),
            "The unmatched tops should be warned in the order of the well "
            "names" );
    }
} // namespace

int main()
{
    try
    {
        geode::OpenGeodeGeosciencesIOModelLibrary::initialize();
        check_tops_on_heads();
        check_tops_on_dev();
        check_tops_on_geology();
        check_tops_on_json();
        check_tops_on_line_without_log();
        check_unmatched_tops_order();

        geode::Logger::info( "TEST SUCCESS" );
        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
