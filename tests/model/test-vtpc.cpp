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

#include <filesystem>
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

#include <geode/model/mixin/core/line.hpp>
#include <geode/model/mixin/core/surface.hpp>

#include <geode/geosciences/explicit/mixin/core/fault.hpp>
#include <geode/geosciences/explicit/mixin/core/horizon.hpp>
#include <geode/geosciences/explicit/mixin/core/stratigraphic_unit.hpp>
#include <geode/geosciences/explicit/representation/builder/cross_section_builder.hpp>
#include <geode/geosciences/explicit/representation/core/cross_section.hpp>
#include <geode/geosciences/explicit/representation/core/structural_model.hpp>
#include <geode/geosciences/explicit/representation/io/cross_section_output.hpp>
#include <geode/geosciences/explicit/representation/io/structural_model_input.hpp>
#include <geode/geosciences/explicit/representation/io/structural_model_output.hpp>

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

    void test_structural_model()
    {
        const auto filename =
            absl::StrCat( geode::DATA_PATH, "modelA2.og_strm" );
        const auto model = geode::load_one(
            geode::load_structural_model( filename ), filename );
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
} // namespace

int main()
{
    try
    {
        geode::OpenGeodeGeosciencesIOModelLibrary::initialize();
        test_structural_model();
        test_cross_section();

        geode::Logger::info( "TEST SUCCESS" );
        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
