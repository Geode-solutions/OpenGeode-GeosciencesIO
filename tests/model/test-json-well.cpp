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

#include <array>
#include <cmath>
#include <fstream>
#include <memory>
#include <string>
#include <vector>

#include <absl/strings/str_cat.h>

#include <geode/basic/assert.hpp>
#include <geode/basic/attribute_manager.hpp>
#include <geode/basic/logger.hpp>
#include <geode/basic/range.hpp>
#include <geode/basic/variable_attribute.hpp>

#include <geode/geometry/point.hpp>

#include <geode/mesh/core/coordinate_reference_system_manager.hpp>
#include <geode/mesh/core/edged_curve.hpp>
#include <geode/mesh/core/point_set.hpp>

#include <geode/model/helpers/component_mesh_point3d.hpp>
#include <geode/model/mixin/core/corner.hpp>
#include <geode/model/mixin/core/line.hpp>

#include <geode/geosciences/explicit/geometry/geographic_coordinate_system.hpp>
#include <geode/geosciences/explicit/representation/core/well.hpp>
#include <geode/geosciences/explicit/representation/io/well_input.hpp>

#include <geode/geosciences_io/model/common.hpp>

// Fixture data.json: drillholes of the repository, same licence.

namespace
{
    using Exception = geode::OpenGeodeGeosciencesIOModelException;

    const geode::Line1D& the_line( const geode::Well& well )
    {
        for( const auto& line : well.lines() )
        {
            return line;
        }
        throw Exception{ nullptr, geode::OpenGeodeException::TYPE::data,
            "The Well has no Line" };
    }

    template < typename Mesh >
    const auto& trajectory( const Mesh& mesh )
    {
        const auto& manager = mesh.coordinate_reference_system_manager3D();
        Exception::test( manager.active_coordinate_reference_system_name()
                             == geode::COMPONENT_MESH_3D_CRS_NAME,
            "The trajectory CRS should be active" );
        return manager.active_coordinate_reference_system();
    }

    std::shared_ptr< geode::ReadOnlyAttribute< double > > find_attribute(
        const geode::Line1D& line, std::string_view name )
    {
        const auto& manager = line.mesh().vertex_attribute_manager();
        const auto ids = manager.attribute_ids_matching_name( name );
        Exception::test( ids.has_value() && ids->size() == 1, "Attribute ",
            name, " should exist once" );
        auto attribute =
            manager.find_read_only_attribute< double >( ids->front() );
        Exception::test(
            attribute != nullptr, "Attribute ", name, " has wrong type" );
        return attribute;
    }

    void check_no_attribute( const geode::Line1D& line, std::string_view name )
    {
        Exception::test( !line.mesh()
                             .vertex_attribute_manager()
                             .attribute_ids_matching_name( name )
                             .has_value(),
            "Attribute ", name, " should not exist" );
    }

    void check_well( const geode::Well& well,
        std::string_view name,
        geode::index_t nb_vertices )
    {
        Exception::test( well.name() == name, "Wrong Well name for ", name );
        Exception::test( well.nb_corners() == 2 && well.nb_lines() == 1
                             && well.nb_horizons() == 0
                             && well.nb_stratigraphic_units() == 0,
            "A Well without geology should have 2 Corners and 1 Line: ", name );
        Exception::test(
            the_line( well ).mesh().nb_vertices() == nb_vertices
                && the_line( well ).mesh().nb_edges() == nb_vertices - 1,
            "Wrong number of vertices for ", name );
    }

    void check_point( const geode::Line1D& line,
        geode::index_t vertex,
        const geode::Point3D& point )
    {
        Exception::test(
            trajectory( line.mesh() ).point( vertex ).inexact_equal( point ),
            "Wrong trajectory point for vertex ", vertex );
    }

    void check_end_points( const geode::Well& well )
    {
        const auto& line = the_line( well );
        const auto last = line.mesh().nb_vertices() - 1;
        std::vector< geode::Point3D > ends;
        for( const auto& corner : well.corners() )
        {
            ends.push_back( trajectory( corner.mesh() ).point( 0 ) );
        }
        const auto first_point = trajectory( line.mesh() ).point( 0 );
        const auto last_point = trajectory( line.mesh() ).point( last );
        Exception::test( ( ends[0].inexact_equal( first_point )
                             && ends[1].inexact_equal( last_point ) )
                             || ( ends[0].inexact_equal( last_point )
                                  && ends[1].inexact_equal( first_point ) ),
            "The Corners should be the end points of the Line" );
    }

    void check_geographic(
        const geode::Well& well, std::string_view authority_code )
    {
        const auto check_crs = [authority_code]( const auto& mesh ) {
            const auto* crs =
                dynamic_cast< const geode::GeographicCoordinateSystem3D* >(
                    &trajectory( mesh ) );
            Exception::test(
                crs != nullptr && crs->info().authority_code() == authority_code
                    && !crs->info().name.empty(),
                "Wrong geographic CRS of the trajectory" );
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

    void check_no_geographic( const geode::Well& well )
    {
        for( const auto& line : well.lines() )
        {
            Exception::test(
                dynamic_cast< const geode::GeographicCoordinateSystem3D* >(
                    &trajectory( line.mesh() ) )
                    == nullptr,
                "A Well without coordinate system should keep its CRS" );
        }
    }

    void write_file( std::string_view filename, std::string_view content )
    {
        std::ofstream file{ geode::to_string( filename ) };
        file << content;
    }

    void test_data_file()
    {
        const auto filename = absl::StrCat( geode::DATA_PATH, "data.json" );
        Exception::test( geode::is_well_loadable( filename ).value() == 1,
            "data.json should be loadable as Well" );
        const auto wells = geode::load_well( filename );
        constexpr std::array< geode::index_t, 8 > nb_vertices{ 6, 5, 14, 8, 10,
            6, 6, 7 };
        Exception::test(
            wells.size() == nb_vertices.size(), "Wrong number of drillholes" );
        for( const auto well_id : geode::Indices{ nb_vertices } )
        {
            const auto& well = wells[well_id];
            check_well( well, absl::StrCat( "drillhole_", well_id ),
                nb_vertices[well_id] );
            check_end_points( well );
            check_geographic( well, "EPSG:3949" );
            const auto& line = the_line( well );
            for( const auto name :
                { "x", "y", "z", "anomaly", "zone", "drillhole" } )
            {
                check_no_attribute( line, name );
            }
            find_attribute( line, "pollutant" );
        }
        const auto& line = the_line( wells.front() );
        check_point( line, 0,
            geode::Point3D{ { 59.15448930548192, 52.53876457274344, 18. } } );
        Exception::test(
            std::fabs( trajectory( line.mesh() ).point( 5 ).value( 2 ) - 15.5 )
                < 1e-9,
            "Wrong z for last vertex of drillhole_0" );
        Exception::test( find_attribute( line, "pollutant" )->value( 0 )
                             == 19.611011754760533,
            "Wrong pollutant value" );
    }

    void test_synthetic_file()
    {
        constexpr auto filename = "drillholes_synthetic.json";
        write_file( filename, R"({
            "drillholes_df": [
                { "hole": "B", "x": 10, "y": 0, "z": 0, "v": 2, "tag": "t" },
                { "hole": "A", "x": 0, "y": 0, "z": 0, "v": 1, "tag": "t" },
                { "hole": "B", "x": 10, "y": 0, "z": -1 },
                { "hole": "A", "x": 0, "y": 0, "v": 99 },
                { "x": 5, "y": 5, "z": 5, "v": 98 },
                { "hole": "A", "x": 0, "y": 0, "z": -1, "v": 3 },
                { "hole": 7, "x": 6, "y": 6, "z": 6, "v": 97 },
                { "hole": "B", "x": 10, "y": 0, "z": -2, "v": 6 },
                { "hole": "A", "x": 0, "y": 0, "z": -2, "v": 4 }
            ],
            "drillhole_col_name": "hole"
        })" );
        const auto wells = geode::load_well( filename );
        Exception::test(
            wells.size() == 2, "Wrong number of synthetic drillholes" );
        const auto& well_b = wells[0];
        const auto& well_a = wells[1];
        check_well( well_b, "B", 3 );
        check_well( well_a, "A", 3 );
        const auto& line_b = the_line( well_b );
        const auto& line_a = the_line( well_a );
        check_point( line_b, 0, geode::Point3D{ { 10, 0, 0 } } );
        check_point( line_b, 1, geode::Point3D{ { 10, 0, -1 } } );
        check_point( line_b, 2, geode::Point3D{ { 10, 0, -2 } } );
        check_point( line_a, 0, geode::Point3D{ { 0, 0, 0 } } );
        check_point( line_a, 1, geode::Point3D{ { 0, 0, -1 } } );
        check_point( line_a, 2, geode::Point3D{ { 0, 0, -2 } } );
        check_end_points( well_a );
        check_end_points( well_b );
        const auto values_b = find_attribute( line_b, "v" );
        Exception::test( values_b->value( 0 ) == 2
                             && std::isnan( values_b->value( 1 ) )
                             && values_b->value( 2 ) == 6,
            "Wrong v values for B" );
        const auto values_a = find_attribute( line_a, "v" );
        Exception::test( values_a->value( 0 ) == 1 && values_a->value( 1 ) == 3
                             && values_a->value( 2 ) == 4,
            "Wrong v values for A" );
        check_no_attribute( line_a, "tag" );
        check_no_attribute( line_a, "hole" );
        check_no_geographic( well_a );
        check_no_geographic( well_b );
    }

    void test_default_column_and_invalid_crs()
    {
        constexpr auto filename = "drillholes_default_column.json";
        write_file( filename, R"({
            "drillholes_df": [
                { "drillhole": "A", "x": 0, "y": 0, "z": 0 },
                { "drillhole": "A", "x": 0, "y": 0, "z": -1 }
            ],
            "coordinate_system": "99999"
        })" );
        const auto wells = geode::load_well( filename );
        Exception::test(
            wells.size() == 1, "Wrong number of default column drillholes" );
        check_well( wells.front(), "A", 2 );
        check_no_geographic( wells.front() );
    }

    void test_truncated_after_drillholes()
    {
        constexpr auto filename = "drillholes_truncated.json";
        write_file( filename, R"({
            "drillholes_df": [
                { "drillhole": "A", "x": 0, "y": 0, "z": 0 },
                { "drillhole": "A", "x": 0, "y": 0, "z": -1 }
            ],
            "coordinate_system": )" );
        const auto wells = geode::load_well( filename );
        Exception::test(
            wells.size() == 1, "Drillholes before the parse error are lost" );
    }

    void test_single_record_drillholes()
    {
        constexpr auto filename = "drillholes_single_record.json";
        write_file( filename, R"({
            "drillholes_df": [
                { "drillhole": "S", "x": 5, "y": 5, "z": 5 },
                { "drillhole": "A", "x": 0, "y": 0, "z": 0 },
                { "drillhole": "A", "x": 0, "y": 0, "z": -1 }
            ]
        })" );
        const auto wells = geode::load_well( filename );
        Exception::test( wells.size() == 1,
            "The single record drillhole should be skipped" );
        check_well( wells.front(), "A", 2 );
    }

    void test_not_loadable(
        std::string_view filename, std::string_view content )
    {
        write_file( filename, content );
        Exception::test( geode::is_well_loadable( filename ).value() == 0,
            filename, " should not be loadable as Well" );
        try
        {
            [[maybe_unused]] const auto wells = geode::load_well( filename );
        }
        catch( const geode::OpenGeodeException& )
        {
            return;
        }
        Exception::test(
            false, "Invalid file ", filename, " should not be loaded" );
    }

    void test_invalid_files()
    {
        test_not_loadable( "drillholes_missing.json", R"({
            "grid_df": [ { "x": 0, "y": 0, "z": 0 } ]
        })" );
        test_not_loadable(
            "drillholes_empty.json", R"({ "drillholes_df": [] })" );
        test_not_loadable( "drillholes_no_valid_record.json", R"({
            "drillholes_df": [
                { "drillhole": "A", "x": 0, "y": 0 },
                { "x": 0, "y": 0, "z": 0 }
            ]
        })" );
        test_not_loadable( "drillholes_not_an_object.json", "[ 1, 2 ]" );
        write_file( "drillholes_all_single.json", R"({
            "drillholes_df": [
                { "drillhole": "S", "x": 5, "y": 5, "z": 5 },
                { "drillhole": "T", "x": 6, "y": 6, "z": 6 }
            ]
        })" );
        try
        {
            [[maybe_unused]] const auto wells =
                geode::load_well( "drillholes_all_single.json" );
        }
        catch( const geode::OpenGeodeException& )
        {
            return;
        }
        Exception::test( false, "A file of single record drillholes should "
                                "not be loaded" );
    }
} // namespace

int main()
{
    try
    {
        geode::OpenGeodeGeosciencesIOModelLibrary::initialize();
        geode::Logger::set_level( geode::Logger::LEVEL::trace );

        test_data_file();
        test_synthetic_file();
        test_default_column_and_invalid_crs();
        test_truncated_after_drillholes();
        test_single_record_drillholes();
        test_invalid_files();

        geode::Logger::info( "[TEST SUCCESS]" );

        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
