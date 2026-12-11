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

#include <fstream>

#include <geode/basic/assert.hpp>
#include <geode/basic/attribute_manager.hpp>
#include <geode/basic/logger.hpp>
#include <geode/basic/range.hpp>

#include <geode/geometry/point.hpp>

#include <geode/mesh/core/grid_coordinate_reference_system_manager.hpp>
#include <geode/mesh/core/light_regular_grid.hpp>
#include <geode/mesh/io/light_regular_grid_input.hpp>
#include <geode/mesh/io/light_regular_grid_output.hpp>

#include <geode/geosciences/explicit/geometry/geographic_coordinate_system.hpp>

#include <geode/geosciences_io/mesh/common.hpp>

template < typename T >
std::shared_ptr< geode::ReadOnlyAttribute< T > > find_attribute(
    const geode::LightRegularGrid3D& grid, std::string_view name )
{
    const auto ids =
        grid.cell_attribute_manager().attribute_ids_matching_name( name );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        ids.has_value() && ids->size() == 1, "Attribute ", name,
        " should exist once" );
    auto attribute =
        grid.cell_attribute_manager().find_read_only_attribute< T >(
            ids->front() );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        attribute != nullptr, "Attribute ", name, " has wrong type" );
    return attribute;
}

void check_cell( const geode::LightRegularGrid3D& grid,
    const geode::LightRegularGrid3D::CellIndices& indices,
    const geode::Point3D& point,
    bool topo,
    bool site,
    double layer_id,
    double pollutant )
{
    const auto cell = grid.cell_index( indices );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        grid.cell_barycenter( indices ).inexact_equal( point ),
        "Wrong barycenter for cell ", cell );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        find_attribute< bool >( grid, "topo" )->value( cell ) == topo,
        "Wrong topo value for cell ", cell );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        find_attribute< bool >( grid, "site" )->value( cell ) == site,
        "Wrong site value for cell ", cell );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        find_attribute< double >( grid, "layer_id" )->value( cell ) == layer_id,
        "Wrong layer_id value for cell ", cell );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        find_attribute< double >( grid, "pollutant" )->value( cell )
            == pollutant,
        "Wrong pollutant value for cell ", cell );
}

void check_grid( const geode::LightRegularGrid3D& grid )
{
    geode::OpenGeodeGeosciencesIOMeshException::test(
        grid.nb_cells_in_direction( 0 ) == 20
            && grid.nb_cells_in_direction( 1 ) == 20
            && grid.nb_cells_in_direction( 2 ) == 14,
        "Wrong number of cells in directions" );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        grid.nb_cells() == 5600, "Wrong number of cells" );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        grid.nb_grid_vertices() == 21 * 21 * 15, "Wrong number of vertices" );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        grid.grid_point( { 0, 0, 0 } )
            .inexact_equal( geode::Point3D{ { 0, 0, 9.5 } } ),
        "Wrong grid origin" );
    for( const auto& name : { "x", "y", "z" } )
    {
        geode::OpenGeodeGeosciencesIOMeshException::test(
            !grid.cell_attribute_manager()
                .attribute_ids_matching_name( name )
                .has_value(),
            "Coordinate ", name, " should not be an attribute" );
    }
    check_cell( grid, { 0, 0, 0 }, geode::Point3D{ { 2.5, 2.5, 10 } }, true,
        false, 1, 4.2169650342859424e-132 );
    check_cell( grid, { 0, 0, 8 }, geode::Point3D{ { 2.5, 2.5, 18 } }, false,
        false, 0, 4.2169650342859424e-132 );
    check_cell( grid, { 9, 1, 0 }, geode::Point3D{ { 47.5, 7.5, 10 } }, true,
        true, 1, 4.216965034285796e-51 );
    check_cell( grid, { 5, 3, 7 }, geode::Point3D{ { 27.5, 17.5, 17 } }, true,
        false, 4, 1.3335214321633148e-43 );
}

void write_file( std::string_view filename, std::string_view content )
{
    std::ofstream file{ geode::to_string( filename ) };
    file << content;
}

void test_unordered_records()
{
    constexpr auto filename = "unordered_grid.json";
    write_file( filename, R"({
        "grid_df": [
            { "x": 2, "y": 1, "z": 6, "value": 112, "label": "a" },
            { "x": 0, "y": 0, "z": 5, "value": 0 },
            { "x": 0, "y": 1, "z": 6, "value": 110 },
            { "x": 2, "y": 0, "z": 5, "value": 2 },
            { "x": 0, "y": 1, "z": 5, "value": 10 },
            { "x": 2, "y": 0, "z": 6, "value": 102 },
            { "x": 2, "y": 1, "z": 5, "value": 12 },
            { "x": 0, "y": 0, "z": 6, "value": 100 }
        ],
        "name": "unordered"
    })" );
    const auto grid = geode::load_one(
        geode::load_light_regular_grid< 3 >( filename ), filename );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        grid.nb_cells_in_direction( 0 ) == 2
            && grid.nb_cells_in_direction( 1 ) == 2
            && grid.nb_cells_in_direction( 2 ) == 2,
        "Wrong number of cells for unordered grid" );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        grid.name() == "unordered", "Wrong name for unordered grid" );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        !grid.cell_attribute_manager()
            .attribute_ids_matching_name( "label" )
            .has_value(),
        "String values should be ignored" );
    const auto attribute = find_attribute< double >( grid, "value" );
    for( const auto cell : geode::Range{ grid.nb_cells() } )
    {
        const auto center = grid.cell_barycenter( grid.cell_indices( cell ) );
        geode::OpenGeodeGeosciencesIOMeshException::test(
            attribute->value( cell )
                == center.value( 0 ) + 10. * center.value( 1 )
                       + 100. * ( center.value( 2 ) - 5. ),
            "Wrong value for unordered cell ", cell );
    }
}

void test_invalid_grid( std::string_view filename, std::string_view content )
{
    if( !content.empty() )
    {
        write_file( filename, content );
    }
    try
    {
        [[maybe_unused]] const auto grid = geode::load_one(
            geode::load_light_regular_grid< 3 >( filename ), filename );
    }
    catch( const geode::OpenGeodeException& )
    {
        return;
    }
    geode::OpenGeodeGeosciencesIOMeshException::test(
        false, "Invalid grid ", filename, " should not be loaded" );
}

void test_invalid_grids()
{
    test_invalid_grid( "duplicated_cell_grid.json", R"({
        "grid_df": [
            { "x": 0, "y": 0, "z": 0 },
            { "x": 1, "y": 0, "z": 0 },
            { "x": 0, "y": 1, "z": 0 },
            { "x": 1, "y": 1, "z": 0 },
            { "x": 0, "y": 0, "z": 1 },
            { "x": 1, "y": 0, "z": 1 },
            { "x": 0, "y": 1, "z": 1 },
            { "x": 0, "y": 1, "z": 1 }
        ]
    })" );
    test_invalid_grid( "irregular_grid.json", R"({
        "grid_df": [
            { "x": 0, "y": 0, "z": 0 },
            { "x": 1, "y": 0, "z": 0 },
            { "x": 3, "y": 0, "z": 0 },
            { "x": 0, "y": 1, "z": 0 },
            { "x": 1, "y": 1, "z": 0 },
            { "x": 3, "y": 1, "z": 0 },
            { "x": 0, "y": 0, "z": 1 },
            { "x": 1, "y": 0, "z": 1 },
            { "x": 3, "y": 0, "z": 1 },
            { "x": 0, "y": 1, "z": 1 },
            { "x": 1, "y": 1, "z": 1 },
            { "x": 3, "y": 1, "z": 1 }
        ]
    })" );
}

void test_overflowing_grid()
{
    // 131072 x 32769 x 1 cells wraps to 131072 in 32 bits, the number of
    // records
    constexpr auto filename = "overflowing_grid.json";
    {
        std::ofstream file{ filename };
        file << "{\"grid_df\":[";
        for( const auto record : geode::Range{ 131072 } )
        {
            file << ( record == 0 ? "" : "," ) << "{\"x\":" << record
                 << ",\"y\":" << record % 32769 << ",\"z\":0}";
        }
        file << "]}";
    }
    test_invalid_grid( filename, "" );
}

void test_sparse_attributes()
{
    // Each record has its own attribute key: values are stored per record
    constexpr auto filename = "sparse_attributes_grid.json";
    {
        std::ofstream file{ filename };
        file << "{\"grid_df\":[";
        for( const auto record : geode::Range{ 1000 } )
        {
            file << ( record == 0 ? "" : "," ) << "{\"x\":" << record % 10
                 << ",\"y\":" << ( record / 10 ) % 10
                 << ",\"z\":" << record / 100 << ",\"key" << record
                 << "\":" << record << "}";
        }
        file << "]}";
    }
    const auto grid = geode::load_one(
        geode::load_light_regular_grid< 3 >( filename ), filename );
    for( const auto record : { 0, 1, 517, 999 } )
    {
        const auto attribute =
            find_attribute< double >( grid, absl::StrCat( "key", record ) );
        const auto cell =
            grid.cell_index( { static_cast< geode::index_t >( record % 10 ),
                static_cast< geode::index_t >( ( record / 10 ) % 10 ),
                static_cast< geode::index_t >( record / 100 ) } );
        for( const auto other : geode::Range{ grid.nb_cells() } )
        {
            geode::OpenGeodeGeosciencesIOMeshException::test(
                attribute->has_value( other ) == ( other == cell ),
                "Only one cell should have a value for key", record );
        }
        geode::OpenGeodeGeosciencesIOMeshException::test(
            attribute->value( cell ) == record, "Wrong value for key", record );
    }
}

void test_truncated_after_grid()
{
    constexpr auto filename = "truncated_after_grid.json";
    write_file( filename, R"({
        "grid_df": [
            { "x": 0, "y": 0, "z": 0 }, { "x": 1, "y": 0, "z": 0 },
            { "x": 0, "y": 1, "z": 0 }, { "x": 1, "y": 1, "z": 0 },
            { "x": 0, "y": 0, "z": 1 }, { "x": 1, "y": 0, "z": 1 },
            { "x": 0, "y": 1, "z": 1 }, { "x": 1, "y": 1, "z": 1 }
        ],
        "name": )" );
    const auto grid = geode::load_one(
        geode::load_light_regular_grid< 3 >( filename ), filename );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        grid.nb_cells() == 8, "Grid before the parse error should be loaded" );
}

void test_single_layer_grid()
{
    constexpr auto filename = "single_layer_grid.json";
    write_file( filename, R"({
        "grid_df": [
            { "x": 0, "y": 0, "z": 5, "value": 1 },
            { "x": 2, "y": 0, "z": 5, "value": 2 },
            { "x": 0, "y": 3, "z": 5, "value": 3 },
            { "x": 2, "y": 3, "z": 5, "value": 4 }
        ]
    })" );
    const auto grid = geode::load_one(
        geode::load_light_regular_grid< 3 >( filename ), filename );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        grid.nb_cells_in_direction( 0 ) == 2
            && grid.nb_cells_in_direction( 1 ) == 2
            && grid.nb_cells_in_direction( 2 ) == 1,
        "Wrong number of cells for single layer grid" );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        grid.cell_length_in_direction( 0 ) == 2
            && grid.cell_length_in_direction( 1 ) == 3
            && grid.cell_length_in_direction( 2 ) == 1,
        "Wrong cell lengths for single layer grid" );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        grid.grid_point( { 0, 0, 0 } )
            .inexact_equal( geode::Point3D{ { -1, -1.5, 4.5 } } ),
        "Wrong origin for single layer grid" );
    const auto attribute = find_attribute< double >( grid, "value" );
    const std::array<
        std::pair< geode::LightRegularGrid3D::CellIndices, double >, 4 >
        expected_values{ { { { 0, 0, 0 }, 1 }, { { 1, 0, 0 }, 2 },
            { { 0, 1, 0 }, 3 }, { { 1, 1, 0 }, 4 } } };
    for( const auto& [indices, value] : expected_values )
    {
        const auto cell = grid.cell_index( indices );
        geode::OpenGeodeGeosciencesIOMeshException::test(
            attribute->value( cell ) == value,
            "Wrong value for single layer cell ", cell );
    }
}

void check_coordinate_system(
    const geode::LightRegularGrid3D& grid, std::string_view authority_code )
{
    const auto& crs_manager = grid.grid_coordinate_reference_system_manager();
    geode::OpenGeodeGeosciencesIOMeshException::test(
        crs_manager.nb_coordinate_reference_systems() == 1
            && crs_manager.active_coordinate_reference_system_name()
                   == authority_code,
        "Wrong grid CRS name" );
    const auto* crs =
        dynamic_cast< const geode::GeographicGridCoordinateSystem3D* >(
            &crs_manager.active_coordinate_reference_system() );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        crs != nullptr && crs->info().authority_code() == authority_code
            && !crs->info().name.empty(),
        "Wrong grid geographic CRS" );
}

void test_coordinate_system()
{
    constexpr auto filename = "crs_grid.json";
    write_file( filename, R"({
        "grid_df": [
            { "x": 0, "y": 0, "z": 0 }, { "x": 1, "y": 0, "z": 0 },
            { "x": 0, "y": 1, "z": 0 }, { "x": 1, "y": 1, "z": 0 },
            { "x": 0, "y": 0, "z": 1 }, { "x": 1, "y": 0, "z": 1 },
            { "x": 0, "y": 1, "z": 1 }, { "x": 1, "y": 1, "z": 1 }
        ],
        "coordinate_system": "EPSG:4326"
    })" );
    check_coordinate_system(
        geode::load_one(
            geode::load_light_regular_grid< 3 >( filename ), filename ),
        "EPSG:4326" );

    const auto no_crs = geode::load_one(
        geode::load_light_regular_grid< 3 >( "unordered_grid.json" ),
        "unordered_grid.json" );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        no_crs.grid_coordinate_reference_system_manager()
                .active_coordinate_reference_system_name()
            == "points",
        "Grid without coordinate system should keep the default CRS" );

    constexpr auto unknown_filename = "unknown_crs_grid.json";
    write_file( unknown_filename, R"({
        "grid_df": [
            { "x": 0, "y": 0, "z": 0 }, { "x": 1, "y": 0, "z": 0 },
            { "x": 0, "y": 1, "z": 0 }, { "x": 1, "y": 1, "z": 0 },
            { "x": 0, "y": 0, "z": 1 }, { "x": 1, "y": 0, "z": 1 },
            { "x": 0, "y": 1, "z": 1 }, { "x": 1, "y": 1, "z": 1 }
        ],
        "coordinate_system": "99999"
    })" );
    const auto unknown_crs = geode::load_one(
        geode::load_light_regular_grid< 3 >( unknown_filename ),
        unknown_filename );
    geode::OpenGeodeGeosciencesIOMeshException::test(
        unknown_crs.grid_coordinate_reference_system_manager()
                .active_coordinate_reference_system_name()
            == "points",
        "Grid with an unknown coordinate system should keep the default CRS" );
}

int main()
{
    try
    {
        geode::OpenGeodeGeosciencesIOMeshLibrary::initialize();
        geode::Logger::set_level( geode::Logger::LEVEL::trace );

        const auto grid_filename =
            absl::StrCat( geode::DATA_PATH, "data.json" );
        const auto grid = geode::load_one(
            geode::load_light_regular_grid< 3 >( grid_filename ),
            grid_filename );
        check_grid( grid );
        check_coordinate_system( grid, "EPSG:3949" );

        const auto output =
            absl::StrCat( "json_grid.", grid.native_extension() );
        geode::save_light_regular_grid( grid, output );
        const auto reloaded = geode::load_one(
            geode::load_light_regular_grid< 3 >( output ), output );
        check_grid( reloaded );
        check_coordinate_system( reloaded, "EPSG:3949" );

        test_unordered_records();
        test_invalid_grids();
        test_overflowing_grid();
        test_sparse_attributes();
        test_truncated_after_grid();
        test_single_layer_grid();
        test_coordinate_system();

        geode::Logger::info( "[TEST SUCCESS]" );

        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
