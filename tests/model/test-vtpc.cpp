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
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>
#include <string_view>
#include <vector>

#include <pugixml.hpp>

#include <absl/algorithm/container.h>
#include <absl/strings/ascii.h>
#include <absl/strings/escaping.h>
#include <absl/strings/match.h>
#include <absl/strings/str_cat.h>

#include <geode/basic/assert.hpp>
#include <geode/basic/logger.hpp>

#include <geode/geometry/point.hpp>

#include <geode/mesh/builder/edged_curve_builder.hpp>
#include <geode/mesh/builder/surface_mesh_builder.hpp>
#include <geode/mesh/core/edged_curve.hpp>
#include <geode/mesh/core/surface_mesh.hpp>

#include <geode/model/helpers/component_mesh_point3d.hpp>
#include <geode/model/helpers/convert_to_wire.hpp>
#include <geode/model/mixin/core/corner.hpp>
#include <geode/model/mixin/core/line.hpp>
#include <geode/model/mixin/core/surface.hpp>

#include <geode/geosciences/explicit/mixin/core/embedded_well.hpp>
#include <geode/geosciences/explicit/mixin/core/fault.hpp>
#include <geode/geosciences/explicit/mixin/core/horizon.hpp>
#include <geode/geosciences/explicit/mixin/core/stratigraphic_unit.hpp>
#include <geode/geosciences/explicit/representation/builder/cross_section_builder.hpp>
#include <geode/geosciences/explicit/representation/builder/structural_model_builder.hpp>
#include <geode/geosciences/explicit/representation/builder/well_builder.hpp>
#include <geode/geosciences/explicit/representation/core/cross_section.hpp>
#include <geode/geosciences/explicit/representation/core/structural_model.hpp>
#include <geode/geosciences/explicit/representation/core/well.hpp>
#include <geode/geosciences/explicit/representation/io/cross_section_output.hpp>
#include <geode/geosciences/explicit/representation/io/structural_model_input.hpp>
#include <geode/geosciences/explicit/representation/io/structural_model_output.hpp>
#include <geode/geosciences/explicit/representation/io/well_output.hpp>

#include <geode/io/mesh/detail/vtk_crs.hpp>

#include <geode/geosciences_io/model/common.hpp>

namespace
{
    struct VTPCContent
    {
        pugi::xml_document file;
        pugi::xml_document assembly;
        std::vector< std::string > dataset_files;
    };

    void check_files( const std::vector< std::string >& files )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            !files.empty(), "VTPC output should list its files" );
        for( const auto& file : files )
        {
            geode::OpenGeodeGeosciencesIOModelException::test(
                std::filesystem::exists( file ), "Listed file ", file,
                " should exist" );
        }
    }

    void load_vtpc( std::string_view filename, VTPCContent& content )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            static_cast< bool >( content.file.load_file(
                geode::to_string( filename ).c_str() ) ),
            "Cannot parse ", filename );
        const auto collection = content.file.child( "VTKFile" )
                                    .child( "vtkPartitionedDataSetCollection" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            static_cast< bool >( collection ),
            "Missing vtkPartitionedDataSetCollection node in ", filename );
        for( const auto& partitions : collection.children( "Partitions" ) )
        {
            geode::OpenGeodeGeosciencesIOModelException::test(
                partitions.attribute( "index" ).as_uint()
                    == content.dataset_files.size(),
                "Partitions indices should be contiguous" );
            std::string file{
                partitions.child( "DataSet" ).attribute( "file" ).value()
            };
            geode::OpenGeodeGeosciencesIOModelException::test(
                std::filesystem::exists(
                    std::filesystem::path{ geode::to_string( filename ) }
                        .parent_path()
                    / file ),
                "Referenced file ", file, " should exist" );
            content.dataset_files.push_back( std::move( file ) );
        }
        const auto data_assembly = collection.child( "DataAssembly" );
        std::string decoded;
        geode::OpenGeodeGeosciencesIOModelException::test(
            absl::Base64Unescape(
                absl::StripLeadingAsciiWhitespace( data_assembly.text().get() ),
                &decoded ),
            "Cannot decode DataAssembly" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            static_cast< bool >(
                content.assembly.load_string( decoded.c_str() ) ),
            "Cannot parse DataAssembly" );
    }

    geode::index_t nb_children( const pugi::xml_node& node )
    {
        return static_cast< geode::index_t >(
            std::distance( node.children().begin(), node.children().end() ) );
    }

    template < typename Range >
    geode::index_t range_size( Range&& range )
    {
        geode::index_t count{ 0 };
        for( [[maybe_unused]] const auto& item : range )
        {
            count++;
        }
        return count;
    }

    /// Checks the group holds one node per collection, each node holding as
    /// many datasets as its collection has items, all of them component
    /// meshes of the expected type
    template < typename CollectionRange, typename ItemsCounter >
    void check_collections( const VTPCContent& content,
        std::string_view group_name,
        CollectionRange&& collections,
        geode::index_t nb_collections,
        const ItemsCounter& nb_items,
        std::string_view file_prefix )
    {
        const auto group = content.assembly.child( "assembly" )
                               .child( geode::to_string( group_name ).c_str() );
        geode::OpenGeodeGeosciencesIOModelException::test(
            static_cast< bool >( group ), "Missing assembly group ",
            group_name );
        geode::OpenGeodeGeosciencesIOModelException::test(
            nb_children( group ) == nb_collections, "Group ", group_name,
            " should have ", nb_collections, " children, got ",
            nb_children( group ) );
        std::vector< geode::index_t > expected;
        for( const auto& collection : collections )
        {
            expected.push_back( nb_items( collection ) );
        }
        std::vector< geode::index_t > written;
        for( const auto& node : group.children() )
        {
            geode::index_t count{ 0 };
            for( const auto& dataset : node.children( "dataset" ) )
            {
                const auto index = dataset.attribute( "id" ).as_uint();
                geode::OpenGeodeGeosciencesIOModelException::test(
                    index < content.dataset_files.size(),
                    "Dataset id should be a partition index" );
                geode::OpenGeodeGeosciencesIOModelException::test(
                    absl::StartsWith(
                        content.dataset_files[index], file_prefix ),
                    "Dataset of ", group_name, " should start with ",
                    file_prefix, ", got ", content.dataset_files[index] );
                count++;
            }
            written.push_back( count );
        }
        absl::c_sort( expected );
        absl::c_sort( written );
        geode::OpenGeodeGeosciencesIOModelException::test( expected == written,
            "Group ", group_name,
            " should hold one node per collection with its items" );
    }

    /// Adds two wells sharing their first Line: "main well" with two Lines and
    /// "sidetrack" with three
    void add_embedded_wells( geode::StructuralModel& model )
    {
        geode::StructuralModelBuilder builder{ model };
        const auto& main_well =
            model.embedded_well( builder.add_embedded_well() );
        builder.set_embedded_well_name( main_well, "main well" );
        const auto& sidetrack =
            model.embedded_well( builder.add_embedded_well() );
        builder.set_embedded_well_name( sidetrack, "sidetrack" );
        geode::index_t line_id{ 0 };
        for( const auto& line : model.lines() )
        {
            if( line_id < 2 )
            {
                builder.add_line_in_embedded_well( line, main_well );
            }
            if( line_id != 1 )
            {
                builder.add_line_in_embedded_well( line, sidetrack );
            }
            line_id++;
            if( line_id == 4 )
            {
                break;
            }
        }
    }

    void test_structural_model()
    {
        const auto filename =
            absl::StrCat( geode::DATA_PATH, "modelA2.og_strm" );
        auto model = geode::load_one(
            geode::load_structural_model( filename ), filename );
        add_embedded_wells( model );
        geode::OpenGeodeGeosciencesIOModelException::test(
            model.nb_faults() == 2 && model.nb_horizons() == 3,
            "modelA2 should have 2 faults and 3 horizons" );
        check_files( geode::save_structural_model( model, "modelA2.vtpc" ) );
        VTPCContent content;
        load_vtpc( "modelA2.vtpc", content );
        check_collections(
            content, "Faults", model.faults(), model.nb_faults(),
            [&model]( const auto& fault ) {
                return range_size( model.fault_items( fault ) );
            },
            "modelA2/Surface_" );
        check_collections(
            content, "Horizons", model.horizons(), model.nb_horizons(),
            [&model]( const auto& horizon ) {
                return range_size( model.horizon_items( horizon ) );
            },
            "modelA2/Surface_" );
        check_collections(
            content, "StratigraphicUnits", model.stratigraphic_units(),
            model.nb_stratigraphic_units(),
            [&model]( const auto& unit ) {
                return range_size( model.stratigraphic_unit_items( unit ) );
            },
            "modelA2/Block_" );
        check_collections(
            content, "FaultBlocks", model.fault_blocks(),
            model.nb_fault_blocks(),
            [&model]( const auto& fault_block ) {
                return range_size( model.fault_block_items( fault_block ) );
            },
            "modelA2/Block_" );
        check_collections(
            content, "EmbeddedWells", model.embedded_wells(), 2,
            [&model]( const auto& embedded_well ) {
                return range_size( model.embedded_well_items( embedded_well ) );
            },
            "modelA2/Line_" );
        const auto embedded_wells =
            content.assembly.child( "assembly" ).child( "EmbeddedWells" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            nb_children( embedded_wells.child( "mainwell" ) ) == 2
                && nb_children( embedded_wells.child( "sidetrack" ) ) == 3,
            "EmbeddedWell nodes should be named after the wells and hold "
            "their Lines, the shared one included" );
        const auto faults =
            content.assembly.child( "assembly" ).child( "Faults" );
        const auto horizons =
            content.assembly.child( "assembly" ).child( "Horizons" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            nb_children( faults ) == 2 && nb_children( horizons ) == 3,
            "Assembly should have 2 Faults and 3 Horizons" );
    }

    geode::CrossSection build_cross_section()
    {
        geode::CrossSection cross_section;
        geode::CrossSectionBuilder builder{ cross_section };
        const auto& line_id = builder.add_line();
        const auto& line = cross_section.line( line_id );
        auto line_builder = builder.line_mesh_builder( line );
        line_builder->create_point( geode::Point2D{ { 0., 0. } } );
        line_builder->create_point( geode::Point2D{ { 1., 0. } } );
        line_builder->create_edge( 0, 1 );
        const auto& surface_id = builder.add_surface();
        const auto& surface = cross_section.surface( surface_id );
        auto surface_builder = builder.surface_mesh_builder( surface );
        surface_builder->create_point( geode::Point2D{ { 0., 0. } } );
        surface_builder->create_point( geode::Point2D{ { 1., 0. } } );
        surface_builder->create_point( geode::Point2D{ { 0., 1. } } );
        surface_builder->create_polygon( { 0, 1, 2 } );
        const auto& horizon = cross_section.horizon( builder.add_horizon() );
        builder.set_horizon_name( horizon, "my horizon" );
        builder.add_line_in_horizon( line, horizon );
        const auto& unit_id = builder.add_stratigraphic_unit();
        builder.add_surface_in_stratigraphic_unit(
            surface, cross_section.stratigraphic_unit( unit_id ) );
        const auto& embedded_well =
            cross_section.embedded_well( builder.add_embedded_well() );
        builder.add_line_in_embedded_well( line, embedded_well );
        return cross_section;
    }

    void test_cross_section()
    {
        const auto cross_section = build_cross_section();
        check_files(
            geode::save_cross_section( cross_section, "cross_section.vtpc" ) );
        VTPCContent content;
        load_vtpc( "cross_section.vtpc", content );
        const auto one_item = []( const auto& /*unused*/ ) {
            return geode::index_t{ 1 };
        };
        check_collections( content, "Horizons", cross_section.horizons(), 1,
            one_item, "cross_section/Line_" );
        check_collections( content, "StratigraphicUnits",
            cross_section.stratigraphic_units(), 1, one_item,
            "cross_section/Surface_" );
        check_collections( content, "Faults", cross_section.faults(), 0,
            one_item, "cross_section/Line_" );
        check_collections( content, "FaultBlocks", cross_section.fault_blocks(),
            0, one_item, "cross_section/Surface_" );
        check_collections( content, "EmbeddedWells",
            cross_section.embedded_wells(), 1, one_item,
            "cross_section/Line_" );
        const auto root = content.assembly.child( "assembly" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            static_cast< bool >(
                root.child( "Horizons" ).child( "myhorizon" ) ),
            "Horizon node should be named after the horizon" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            !root.child( "Components" ).child( "Blocks" )
                && !root.child( "BlockCollections" ),
            "A CrossSection should not have blocks" );
    }

    /// Parses the XML part of a written VTK file, the raw AppendedData is
    /// left out
    pugi::xml_node load_poly_data(
        pugi::xml_document& document, const std::string& filename )
    {
        std::ifstream file{ filename, std::ios::binary };
        std::string content{ std::istreambuf_iterator< char >{ file },
            std::istreambuf_iterator< char >{} };
        const auto appended = content.find( "<AppendedData" );
        if( appended != std::string::npos )
        {
            content.resize( appended );
            content.append( "</VTKFile>" );
        }
        geode::OpenGeodeGeosciencesIOModelException::test(
            static_cast< bool >(
                document.load_buffer( content.data(), content.size() ) ),
            filename, " should be a valid XML file" );
        return document.child( "VTKFile" ).child( "PolyData" );
    }

    /// A Well along a 3D trajectory, with one inner Corner splitting it into
    /// two Lines: one Horizon on the inner Corner and one StratigraphicUnit
    /// per Line
    geode::Well build_well()
    {
        auto curve = geode::EdgedCurve3D::create();
        auto curve_builder = geode::EdgedCurveBuilder3D::create( *curve );
        curve_builder->create_point( geode::Point3D{ { 0, 0, 0 } } );
        curve_builder->create_point( geode::Point3D{ { 0, 0, -3 } } );
        curve_builder->create_point( geode::Point3D{ { 4, 0, -3 } } );
        curve_builder->create_edge( 0, 1 );
        curve_builder->create_edge( 1, 2 );
        const std::array< geode::index_t, 1 > corner_vertices{ 1 };
        geode::Well well{ geode::convert_curve_into_wire(
            *curve, corner_vertices ) };
        geode::WellBuilder builder{ well };
        const auto& horizon = well.horizon( builder.add_horizon() );
        builder.set_horizon_name( horizon, "my horizon" );
        for( const auto& corner : well.corners() )
        {
            if( range_size( well.incidences( corner ) ) == 2 )
            {
                builder.add_corner_in_horizon( corner, horizon );
            }
        }
        for( const auto& line : well.lines() )
        {
            builder.add_line_in_stratigraphic_unit( line,
                well.stratigraphic_unit( builder.add_stratigraphic_unit() ) );
        }
        return well;
    }

    void test_well()
    {
        const auto well = build_well();
        geode::OpenGeodeGeosciencesIOModelException::test(
            well.nb_corners() == 3 && well.nb_lines() == 2
                && well.nb_horizons() == 1
                && well.nb_stratigraphic_units() == 2,
            "The Well should have 3 Corners, 2 Lines, 1 Horizon and 2 "
            "StratigraphicUnits" );
        check_files( geode::save_well( well, "vtpc_well.vtpc" ) );
        VTPCContent content;
        load_vtpc( "vtpc_well.vtpc", content );
        geode::OpenGeodeGeosciencesIOModelException::test(
            content.dataset_files.size() == well.nb_corners() + well.nb_lines(),
            "Each Corner and Line should be a partition" );
        check_collections(
            content, "Horizons", well.horizons(), well.nb_horizons(),
            [&well]( const auto& horizon ) {
                return range_size( well.horizon_items( horizon ) );
            },
            "vtpc_well/Corner_" );
        check_collections(
            content, "StratigraphicUnits", well.stratigraphic_units(),
            well.nb_stratigraphic_units(),
            [&well]( const auto& unit ) {
                return range_size( well.stratigraphic_unit_items( unit ) );
            },
            "vtpc_well/Line_" );
        const auto root = content.assembly.child( "assembly" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            static_cast< bool >(
                root.child( "Horizons" ).child( "myhorizon" ) ),
            "Horizon node should be named after the horizon" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            !root.child( "Faults" ) && !root.child( "FaultBlocks" )
                && !root.child( "EmbeddedWells" ),
            "A Well should not have Faults, FaultBlocks nor EmbeddedWells" );
        const auto components = root.child( "Components" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            !components.child( "Surfaces" ) && !components.child( "Blocks" ),
            "A Well should only have Corners and Lines" );
        const auto crs_array = geode::detail::crs_array_name(
            3, geode::COMPONENT_MESH_3D_CRS_NAME );
        const auto active_crs_array =
            geode::detail::crs_array_name( 1, geode::detail::DEFAULT_CRS_NAME );
        for( const auto& file : content.dataset_files )
        {
            pugi::xml_document document;
            const auto poly_data = load_poly_data( document, file );
            geode::OpenGeodeGeosciencesIOModelException::test(
                static_cast< bool >( poly_data.child( "Piece" )
                        .child( "PointData" )
                        .find_child_by_attribute(
                            "DataArray", "Name", crs_array.c_str() ) ),
                file, " should have the ", crs_array, " array" );
            geode::OpenGeodeGeosciencesIOModelException::test(
                geode::detail::read_ascii_string_array(
                    poly_data.child( "FieldData" )
                        .find_child_by_attribute( "Array", "Name",
                            geode::to_string( geode::detail::CRS_FIELD_DATA )
                                .c_str() ) )
                    == std::vector< std::string >{ crs_array },
                file, " should list ", crs_array, " in its FieldData" );
            geode::OpenGeodeGeosciencesIOModelException::test(
                geode::detail::read_ascii_string_array(
                    poly_data.child( "FieldData" )
                        .find_child_by_attribute( "Array", "Name",
                            geode::to_string(
                                geode::detail::ACTIVE_CRS_FIELD_DATA )
                                .c_str() ) )
                    == std::vector< std::string >{ active_crs_array },
                file, " should have ", active_crs_array,
                " as active CRS in its FieldData" );
        }
    }
} // namespace

int main()
{
    try
    {
        geode::OpenGeodeGeosciencesIOModelLibrary::initialize();
        test_structural_model();
        test_cross_section();
        test_well();

        geode::Logger::info( "TEST SUCCESS" );
        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
