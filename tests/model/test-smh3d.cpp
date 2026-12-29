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
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <absl/algorithm/container.h>
#include <absl/strings/match.h>
#include <absl/strings/str_cat.h>
#include <absl/strings/str_join.h>
#include <absl/types/span.h>

#include <geode/basic/assert.hpp>
#include <geode/basic/logger.hpp>
#include <geode/basic/logger_client.hpp>
#include <geode/basic/logger_manager.hpp>
#include <geode/basic/range.hpp>

#include <geode/geometry/point.hpp>

#include <geode/mesh/core/point_set.hpp>
#include <geode/mesh/core/surface_mesh.hpp>

#include <geode/model/mixin/core/block.hpp>
#include <geode/model/mixin/core/corner.hpp>
#include <geode/model/mixin/core/line.hpp>
#include <geode/model/mixin/core/surface.hpp>

#include <geode/geosciences/explicit/mixin/core/fault.hpp>
#include <geode/geosciences/explicit/mixin/core/fault_block.hpp>
#include <geode/geosciences/explicit/mixin/core/stratigraphic_unit.hpp>
#include <geode/geosciences/explicit/representation/core/structural_model.hpp>
#include <geode/geosciences/explicit/representation/io/structural_model_input.hpp>
#include <geode/geosciences/explicit/representation/io/structural_model_output.hpp>

#include <geode/geosciences_io/model/common.hpp>
#include <geode/geosciences_io/model/internal/smh3d_model_builder.hpp>
#include <geode/geosciences_io/model/internal/smh3d_reader.hpp>
#include <geode/geosciences_io/model/internal/smh3d_topology.hpp>

// All the supermeshes of this test are synthetic and written at run time.

namespace
{
    using Exception = geode::OpenGeodeGeosciencesIOModelException;
    using geode::internal::Supermesh;
    using geode::internal::SupermeshGroup;
    using geode::internal::SupermeshId;
    using geode::internal::SupermeshTopology;

    constexpr geode::index_t SURFACE_TYPE{ 2 };
    constexpr geode::index_t BLOCK_TYPE{ 6 };
    constexpr geode::index_t MARKER_TYPE{ 7 };
    constexpr std::uint32_t STRING_PROPERTY{ 8 };
    constexpr std::uint32_t INTEGER_PROPERTY{ 0x16 };

    // Tags of the records
    constexpr std::uint32_t ORIGIN_TAG{ 300 };
    constexpr std::uint32_t POINTS_TAG{ 500 };
    constexpr std::uint32_t TRIANGLES_TAG{ 600 };
    constexpr std::uint32_t BLOCKS_TAG{ 700 };
    constexpr std::uint32_t BLOCKS_WITH_LINES_TAG{ 701 };
    constexpr std::uint32_t SURFACES_TAG{ 800 };
    constexpr std::uint32_t SURFACES_WITH_LINES_TAG{ 801 };
    constexpr std::uint32_t MARKERS_TAG{ 1200 };
    constexpr std::uint32_t LINES_TAG{ 1400 };
    constexpr std::uint32_t CORNERS_TAG{ 1500 };
    constexpr std::uint32_t GEOLOGY_TAG{ 9400 };
    constexpr std::uint32_t END_TAG{ 9900 };
    constexpr std::uint32_t UNKNOWN_TAG{ 4242 };

    constexpr auto HUGE_COUNT = std::numeric_limits< std::uint32_t >::max();

    /*!
     * Keeps the warnings, to check the reasons of an inspection
     */
    class WarningsRecorder final : public geode::LoggerClient
    {
    public:
        void trace( const std::string& /*message*/ ) final {}

        void debug( const std::string& /*message*/ ) final {}

        void info( const std::string& /*message*/ ) final {}

        void warning( const std::string& message ) final
        {
            messages().push_back( message );
        }

        void error( const std::string& /*message*/ ) final {}

        void critical( const std::string& /*message*/ ) final {}

        [[nodiscard]] static std::vector< std::string >& messages()
        {
            static std::vector< std::string > warnings;
            return warnings;
        }
    };

    /*!
     * Check that a warning of the last model contains all the parts
     */
    void check_warning( absl::Span< const std::string_view > parts )
    {
        Exception::test(
            absl::c_any_of( WarningsRecorder::messages(),
                [parts]( const auto& message ) {
                    return absl::c_all_of( parts, [&message]( auto part ) {
                        return absl::StrContains( message, part );
                    } );
                } ),
            "Missing warning: ", parts.front() );
    }

    /*!
     * Variants of the format found in the files
     */
    struct Smh3dFormat
    {
        // ids on one integer, in the files without version in their header
        bool packed_ids{ false };
        // lines and points of the geometry, with the records 801 and 701
        // instead of 800 and 700
        bool with_lines{ false };
        // maximum number of bytes in a fragment, 0 for one fragment by record
        std::size_t fragment_size{ 0 };
        // not written if not set
        std::optional< geode::Point3D > origin{};
    };

    class Smh3dWriter
    {
    public:
        explicit Smh3dWriter( const Smh3dFormat& format )
            : format_( format ),
              content_{ format.packed_ids ? "SMH3D BINARY 1.0\n"
                                          : "SMH3D BINARY 1.0 (v.1.2.3)\n" }
        {
        }

        [[nodiscard]] const std::string& content() const
        {
            return content_;
        }

        void add_uint( std::uint32_t value )
        {
            append_uint( record_, value );
        }

        void add_double( double value )
        {
            std::uint64_t bits{ 0 };
            std::memcpy( &bits, &value, sizeof( bits ) );
            add_uint( static_cast< std::uint32_t >( bits >> 32U ) );
            add_uint( static_cast< std::uint32_t >( bits ) );
        }

        void add_point( const geode::Point3D& point )
        {
            for( const auto axis : geode::LRange{ 3 } )
            {
                add_double( point.value( axis ) );
            }
        }

        void add_string( std::string_view value )
        {
            add_uint( static_cast< std::uint32_t >( value.size() ) );
            absl::StrAppend( &record_, value );
            record_.append( ( 4 - value.size() % 4 ) % 4, '\0' );
        }

        void add_id( const SupermeshId& item )
        {
            if( format_.packed_ids )
            {
                add_uint( item.number << 3U | item.type );
                return;
            }
            add_uint( item.type );
            add_uint( item.number );
        }

        void add_ids( absl::Span< const SupermeshId > ids )
        {
            add_uint( static_cast< std::uint32_t >( ids.size() ) );
            for( const auto& item : ids )
            {
                add_id( item );
            }
        }

        void add_indices( absl::Span< const geode::index_t > indices )
        {
            add_uint( static_cast< std::uint32_t >( indices.size() ) );
            for( const auto index : indices )
            {
                add_uint( index );
            }
        }

        void add_properties()
        {
            add_string( "Edge size" );
            add_uint( STRING_PROPERTY );
            add_string( "0 [m]" );
            add_string( "Material" );
            add_uint( INTEGER_PROPERTY );
            add_uint( 1 );
            add_string( "" );
        }

        /*!
         * Write the values added since the previous record
         */
        void write_record( std::uint32_t tag )
        {
            std::string bytes;
            append_uint( bytes, tag );
            bytes += record_;
            record_.clear();
            const auto fragment_size = format_.fragment_size == 0
                                           ? bytes.size()
                                           : format_.fragment_size;
            for( std::size_t begin = 0; begin < bytes.size();
                begin += fragment_size )
            {
                const auto fragment = bytes.substr( begin, fragment_size );
                const auto last = begin + fragment_size >= bytes.size();
                append_uint(
                    content_, static_cast< std::uint32_t >( fragment.size() )
                                  | ( last ? 0x80000000U : 0U ) );
                content_ += fragment;
            }
        }

        void write_end()
        {
            write_record( END_TAG );
        }

        /*!
         * Write all the records of the supermesh, except the end one
         */
        void write_supermesh( const Supermesh& supermesh )
        {
            write_geometry( supermesh );
            if( format_.with_lines )
            {
                write_lines( supermesh );
            }
            write_surfaces( supermesh );
            write_markers( supermesh );
            write_blocks( supermesh );
            write_geology( supermesh );
        }

    private:
        static void append_uint( std::string& bytes, std::uint32_t value )
        {
            for( const auto shift : { 24U, 16U, 8U, 0U } )
            {
                bytes.push_back( static_cast< char >( value >> shift ) );
            }
        }

        template < typename Container >
        void add_size( const Container& container )
        {
            add_uint( static_cast< std::uint32_t >( container.size() ) );
        }

        void write_geometry( const Supermesh& supermesh )
        {
            if( format_.origin )
            {
                add_point( format_.origin.value() );
                write_record( ORIGIN_TAG );
            }
            add_size( supermesh.points );
            for( const auto point : geode::Indices{ supermesh.points } )
            {
                add_id( { 0, point + 1 } );
                add_point( supermesh.points[point] );
            }
            write_record( POINTS_TAG );
            add_size( supermesh.triangles );
            for( const auto triangle : geode::Indices{ supermesh.triangles } )
            {
                add_id( { 1, triangle + 1 } );
                for( const auto vertex : supermesh.triangles[triangle] )
                {
                    add_uint( vertex );
                }
            }
            write_record( TRIANGLES_TAG );
        }

        void write_lines( const Supermesh& supermesh )
        {
            add_size( supermesh.corners );
            for( const auto corner : geode::Indices{ supermesh.corners } )
            {
                add_id( { 3, corner + 1 } );
                add_string( supermesh.corners[corner].name );
                add_uint( supermesh.corners[corner].vertex );
                add_properties();
            }
            write_record( CORNERS_TAG );
            add_size( supermesh.lines );
            for( const auto line : geode::Indices{ supermesh.lines } )
            {
                add_id( { 4, line + 1 } );
                add_string( supermesh.lines[line].name );
                add_indices( supermesh.lines[line].vertices );
                add_properties();
                add_ids( { { 3, 1 }, { 3, 2 } } );
            }
            write_record( LINES_TAG );
        }

        void write_surfaces( const Supermesh& supermesh )
        {
            add_size( supermesh.surfaces );
            for( const auto& surface : supermesh.surfaces )
            {
                add_id( surface.id );
                add_string( surface.name );
                add_indices( surface.triangles );
                add_properties();
            }
            if( !format_.with_lines )
            {
                write_record( SURFACES_TAG );
                return;
            }
            for( const auto surface : geode::Indices{ supermesh.surfaces } )
            {
                geode_unused( surface );
                add_ids( { { 4, 1 } } );
                add_ids( {} );
                add_ids( {} );
            }
            write_record( SURFACES_WITH_LINES_TAG );
        }

        void write_markers( const Supermesh& supermesh )
        {
            add_size( supermesh.markers );
            for( const auto& [marker, points] : supermesh.markers )
            {
                add_id( marker );
                add_string( "marker" );
                add_size( points );
                for( const auto& point : points )
                {
                    add_point( point );
                }
                add_properties();
            }
            write_record( MARKERS_TAG );
        }

        void add_empty_lists( geode::index_t nb_lists )
        {
            for( const auto list : geode::Range{ nb_lists } )
            {
                geode_unused( list );
                add_ids( {} );
            }
        }

        void write_blocks( const Supermesh& supermesh )
        {
            add_size( supermesh.blocks );
            for( const auto& block : supermesh.blocks )
            {
                add_id( block.id );
                add_string( block.name );
                if( format_.with_lines )
                {
                    add_empty_lists( 5 );
                    add_properties();
                    add_empty_lists( 1 );
                    continue;
                }
                add_properties();
                add_ids( block.surfaces );
                add_empty_lists( 4 );
                add_ids( block.markers );
            }
            if( !format_.with_lines )
            {
                write_record( BLOCKS_TAG );
                return;
            }
            for( const auto& block : supermesh.blocks )
            {
                add_ids( block.surfaces );
                add_empty_lists( 3 );
                add_ids( block.markers );
            }
            write_record( BLOCKS_WITH_LINES_TAG );
        }

        void add_groups( absl::Span< const SupermeshGroup > groups,
            geode::index_t type,
            bool with_points )
        {
            add_uint( static_cast< std::uint32_t >( groups.size() ) );
            for( const auto group : geode::Indices{ groups } )
            {
                add_id( { type, group + 1 } );
                add_string( groups[group].name );
                add_ids( groups[group].items );
                add_properties();
                if( with_points )
                {
                    add_ids( { { 5, 1 } } );
                }
            }
        }

        void write_geology( const Supermesh& supermesh )
        {
            add_groups( supermesh.units, 1, false );
            add_groups( supermesh.interfaces, 2, true );
            add_groups( supermesh.fault_blocks, 3, false );
            add_groups( supermesh.faults, 4, false );
            add_groups( supermesh.boundaries, 5, false );
            write_record( GEOLOGY_TAG );
        }

    private:
        Smh3dFormat format_;
        std::string content_;
        std::string record_;
    };

    std::string smh3d_content(
        const Supermesh& supermesh, const Smh3dFormat& format )
    {
        Smh3dWriter writer{ format };
        writer.write_supermesh( supermesh );
        writer.write_end();
        return writer.content();
    }

    std::string write_file( std::string_view content )
    {
        std::string filename{ "test_smh3d_generated.smh3d" };
        std::ofstream file{ filename, std::ios::binary };
        file << content;
        return filename;
    }

    void add_quad( Supermesh& supermesh,
        std::string_view name,
        const std::array< geode::index_t, 4 >& vertices )
    {
        const auto first =
            static_cast< geode::index_t >( supermesh.triangles.size() );
        supermesh.triangles.push_back(
            { vertices[0], vertices[1], vertices[2] } );
        supermesh.triangles.push_back(
            { vertices[0], vertices[2], vertices[3] } );
        const auto number =
            static_cast< geode::index_t >( supermesh.surfaces.size() + 1 );
        supermesh.surfaces.push_back( { { SURFACE_TYPE, number },
            std::string{ name }, { first, first + 1 } } );
    }

    /*!
     * Unit cube cut in two layers by a horizon at z = 0.5. The boundary
     * triangles are oriented outwards and the horizon ones upwards.
     */
    Supermesh layered_cube()
    {
        Supermesh cube;
        for( const auto z : { 0., 0.5, 1. } )
        {
            cube.points.push_back( geode::Point3D{ { 0., 0., z } } );
            cube.points.push_back( geode::Point3D{ { 1., 0., z } } );
            cube.points.push_back( geode::Point3D{ { 1., 1., z } } );
            cube.points.push_back( geode::Point3D{ { 0., 1., z } } );
        }
        add_quad( cube, "bottom", { 0, 3, 2, 1 } );
        add_quad( cube, "top", { 8, 9, 10, 11 } );
        add_quad( cube, "horizon", { 4, 5, 6, 7 } );
        const SupermeshId bottom{ SURFACE_TYPE, 1 };
        const SupermeshId top{ SURFACE_TYPE, 2 };
        const SupermeshId horizon{ SURFACE_TYPE, 3 };
        const SupermeshId lower{ BLOCK_TYPE, 1 };
        const SupermeshId upper{ BLOCK_TYPE, 2 };
        const SupermeshId lower_marker{ MARKER_TYPE, 1 };
        const SupermeshId upper_marker{ MARKER_TYPE, 2 };
        cube.blocks.push_back(
            { lower, "lower", { bottom, horizon }, { lower_marker } } );
        cube.blocks.push_back(
            { upper, "upper", { top, horizon }, { upper_marker } } );
        cube.markers[lower_marker] = { geode::Point3D{ { 0.5, 0.5, 0.25 } } };
        cube.markers[upper_marker] = { geode::Point3D{ { 0.5, 0.5, 0.75 } } };
        SupermeshGroup side{ "Side", {} };
        for( const auto layer : geode::LRange{ 2 } )
        {
            for( const auto edge : geode::LRange{ 4 } )
            {
                const geode::index_t first = ( 4 * layer ) + edge;
                const geode::index_t second =
                    ( 4 * layer ) + ( ( edge + 1 ) % 4 );
                add_quad( cube,
                    absl::StrCat( "side_", cube.blocks[layer].name, "_", edge ),
                    { first, second, second + 4, first + 4 } );
                const auto& surface = cube.surfaces.back().id;
                cube.blocks[layer].surfaces.push_back( surface );
                side.items.push_back( surface );
            }
        }
        cube.units.push_back( { "lower_unit", { lower } } );
        cube.units.push_back( { "upper_unit", { upper } } );
        cube.interfaces.push_back( { "interface", { horizon } } );
        cube.fault_blocks.push_back( { "fault_block", { lower, upper } } );
        cube.boundaries.push_back( { "Top", { top } } );
        cube.boundaries.push_back( { "Base", { bottom } } );
        cube.boundaries.push_back( side );
        return cube;
    }

    void check_groups( absl::Span< const SupermeshGroup > groups,
        absl::Span< const SupermeshGroup > answer,
        std::string_view what )
    {
        Exception::test( absl::c_equal( groups, answer,
                             []( const auto& lhs, const auto& rhs ) {
                                 return lhs.name == rhs.name
                                        && lhs.items == rhs.items;
                             } ),
            "Wrong ", what );
    }

    void check_supermesh( const Supermesh& supermesh, const Supermesh& answer )
    {
        Exception::test(
            supermesh.points == answer.points, "Wrong points of supermesh" );
        Exception::test( supermesh.triangles == answer.triangles,
            "Wrong triangles of supermesh" );
        Exception::test( absl::c_equal( supermesh.surfaces, answer.surfaces,
                             []( const auto& lhs, const auto& rhs ) {
                                 return lhs.id == rhs.id && lhs.name == rhs.name
                                        && lhs.triangles == rhs.triangles;
                             } ),
            "Wrong surfaces of supermesh" );
        Exception::test( absl::c_equal( supermesh.lines, answer.lines,
                             []( const auto& lhs, const auto& rhs ) {
                                 return lhs.name == rhs.name
                                        && lhs.vertices == rhs.vertices;
                             } ),
            "Wrong lines of supermesh" );
        Exception::test( absl::c_equal( supermesh.corners, answer.corners,
                             []( const auto& lhs, const auto& rhs ) {
                                 return lhs.name == rhs.name
                                        && lhs.vertex == rhs.vertex;
                             } ),
            "Wrong corners of supermesh" );
        Exception::test(
            supermesh.markers == answer.markers, "Wrong markers of supermesh" );
        Exception::test( absl::c_equal( supermesh.blocks, answer.blocks,
                             []( const auto& lhs, const auto& rhs ) {
                                 return lhs.id == rhs.id && lhs.name == rhs.name
                                        && lhs.surfaces == rhs.surfaces
                                        && lhs.markers == rhs.markers;
                             } ),
            "Wrong blocks of supermesh" );
        check_groups( supermesh.units, answer.units, "units" );
        check_groups( supermesh.interfaces, answer.interfaces, "interfaces" );
        check_groups(
            supermesh.fault_blocks, answer.fault_blocks, "fault blocks" );
        check_groups( supermesh.faults, answer.faults, "faults" );
        check_groups( supermesh.boundaries, answer.boundaries, "boundaries" );
    }

    Supermesh layered_cube_with_lines()
    {
        auto cube = layered_cube();
        cube.corners.push_back( { "first corner", 0 } );
        cube.corners.push_back( { "second corner", 8 } );
        cube.lines.push_back( { "vertical line", { 0, 4, 8 } } );
        cube.faults.push_back( { "fault", { { SURFACE_TYPE, 3 } } } );
        return cube;
    }

    void test_reader()
    {
        const auto cube = layered_cube();
        const auto cube_with_lines = layered_cube_with_lines();
        for( const auto packed_ids : { false, true } )
        {
            for( const std::size_t fragment_size : { 0, 64 } )
            {
                const auto filename = write_file( smh3d_content(
                    cube, { packed_ids, false, fragment_size } ) );
                Exception::test( geode::internal::is_smh3d( filename ),
                    "File should be a binary supermesh" );
                const auto supermesh = geode::internal::read_smh3d( filename );
                Exception::test( supermesh.points.size() == 12
                                     && supermesh.triangles.size() == 22
                                     && supermesh.surfaces.size() == 11
                                     && supermesh.blocks.size() == 2,
                    "Wrong sizes of supermesh" );
                check_supermesh( supermesh, cube );
                check_supermesh(
                    geode::internal::read_smh3d(
                        write_file( smh3d_content( cube_with_lines,
                            { packed_ids, true, fragment_size } ) ) ),
                    cube_with_lines );
            }
        }
    }

    void test_origin()
    {
        const geode::Point3D origin{ { 9.39e6, 1.11e7, 0. } };
        auto cube = layered_cube();
        Smh3dFormat format;
        format.origin = origin;
        const auto supermesh = geode::internal::read_smh3d(
            write_file( smh3d_content( cube, format ) ) );
        for( auto& point : cube.points )
        {
            point += origin;
        }
        for( auto& [marker, points] : cube.markers )
        {
            geode_unused( marker );
            for( auto& point : points )
            {
                point += origin;
            }
        }
        check_supermesh( supermesh, cube );
    }

    void test_unknown_record()
    {
        const auto cube = layered_cube();
        Smh3dWriter writer{ {} };
        writer.add_string( "unknown content" );
        writer.write_record( UNKNOWN_TAG );
        writer.write_supermesh( cube );
        writer.write_end();
        check_supermesh(
            geode::internal::read_smh3d( write_file( writer.content() ) ),
            cube );
    }

    void check_file_exception( std::string_view filename,
        std::string_view message,
        std::string_view what )
    {
        try
        {
            const auto supermesh = geode::internal::read_smh3d( filename );
            geode_unused( supermesh );
        }
        catch( const geode::OpenGeodeException& exception )
        {
            Exception::test(
                exception.type() == geode::OpenGeodeException::TYPE::data
                    && absl::StartsWith( exception.what(), "[SMH3DInput]" )
                    && absl::StrContains( exception.what(), message ),
                "Wrong exception for ", what, ": ", exception.string() );
            return;
        }
        Exception::test( false, "Missing exception for ", what );
    }

    void check_data_exception( std::string_view content,
        std::string_view message,
        std::string_view what )
    {
        check_file_exception( write_file( content ), message, what );
    }

    void test_truncated()
    {
        for( const auto with_lines : { false, true } )
        {
            const auto content = smh3d_content(
                layered_cube_with_lines(), { false, with_lines, 0 } );
            const auto header_size = content.find( '\n' ) + 1;
            const auto filename = write_file( content );
            // Shrinking the file is much faster than writing it at each size
            for( auto size = content.size() - 1; size >= header_size; size-- )
            {
                std::filesystem::resize_file( filename, size );
                check_file_exception(
                    filename, "", absl::StrCat( "file truncated at ", size ) );
            }
        }
    }

    void test_corrupted_counts()
    {
        for( const auto tag : { POINTS_TAG, TRIANGLES_TAG, BLOCKS_TAG,
                 BLOCKS_WITH_LINES_TAG, SURFACES_TAG, SURFACES_WITH_LINES_TAG,
                 MARKERS_TAG, LINES_TAG, CORNERS_TAG, GEOLOGY_TAG } )
        {
            Smh3dWriter writer{ {} };
            writer.add_uint( HUGE_COUNT );
            writer.write_record( tag );
            writer.write_end();
            check_data_exception( writer.content(), "count",
                absl::StrCat( "count of record ", tag ) );
        }
        Smh3dWriter indices{ {} };
        indices.add_uint( 1 );
        indices.add_id( { SURFACE_TYPE, 1 } );
        indices.add_string( "surface" );
        indices.add_uint( HUGE_COUNT );
        indices.add_string( "" );
        indices.write_record( SURFACES_TAG );
        indices.write_end();
        check_data_exception(
            indices.content(), "count", "count of surface triangles" );
        Smh3dWriter name{ {} };
        name.add_uint( 1 );
        name.add_id( { SURFACE_TYPE, 1 } );
        name.add_uint( HUGE_COUNT );
        name.add_uint( 0 );
        name.add_uint( 0 );
        name.write_record( SURFACES_TAG );
        name.write_end();
        check_data_exception( name.content(), "Truncated", "length of name" );
    }

    void test_corrupted_indices()
    {
        const Smh3dFormat with_lines{ false, true, 0 };
        auto vertex = layered_cube();
        vertex.triangles[3][1] = 12;
        check_data_exception(
            smh3d_content( vertex, {} ), "vertex 12", "triangle vertex" );
        auto triangle = layered_cube();
        triangle.surfaces[4].triangles[0] = 22;
        check_data_exception(
            smh3d_content( triangle, {} ), "triangle 22", "surface triangle" );
        auto twice = layered_cube();
        twice.surfaces[4].triangles.push_back( 0 );
        check_data_exception( smh3d_content( twice, {} ), "several surfaces",
            "triangle in two surfaces" );
        auto none = layered_cube();
        none.surfaces[4].triangles.pop_back();
        check_data_exception(
            smh3d_content( none, {} ), "no surface", "triangle in no surface" );
        auto line = layered_cube_with_lines();
        line.lines[0].vertices[2] = 12;
        check_data_exception(
            smh3d_content( line, with_lines ), "vertex 12", "line vertex" );
        auto corner = layered_cube_with_lines();
        corner.corners[1].vertex = 12;
        check_data_exception(
            smh3d_content( corner, with_lines ), "vertex 12", "corner vertex" );
        auto coordinate = layered_cube();
        coordinate.points[5].set_value(
            1, std::numeric_limits< double >::quiet_NaN() );
        check_data_exception(
            smh3d_content( coordinate, {} ), "coordinate", "NaN coordinate" );
        const geode::Point3D huge{ { 0., std::numeric_limits< double >::max(),
            0. } };
        auto overflow = layered_cube();
        overflow.points[5] = huge;
        Smh3dFormat with_origin;
        with_origin.origin = huge;
        check_data_exception( smh3d_content( overflow, with_origin ),
            "coordinate", "coordinate overflow with the origin" );
    }

    void test_corrupted_records()
    {
        Smh3dWriter property{ {} };
        property.add_uint( 1 );
        property.add_id( { 3, 1 } );
        property.add_string( "corner" );
        property.add_uint( 0 );
        property.add_string( "key" );
        property.add_uint( 5 );
        property.add_uint( 0 );
        property.add_string( "" );
        property.write_record( CORNERS_TAG );
        property.write_end();
        check_data_exception(
            property.content(), "property", "unknown property kind" );
        Smh3dWriter unread{ {} };
        unread.add_uint( 0 );
        unread.add_uint( 0 );
        unread.write_record( CORNERS_TAG );
        unread.write_end();
        check_data_exception( unread.content(), "unread", "unread bytes" );
        Smh3dWriter markers{ {} };
        markers.add_uint( 2 );
        for( const auto x : { 0.25, 0.75 } )
        {
            markers.add_id( { MARKER_TYPE, 1 } );
            markers.add_string( "marker" );
            markers.add_uint( 1 );
            markers.add_point( geode::Point3D{ { x, 0.5, 0.5 } } );
            markers.add_string( "" );
        }
        markers.write_record( MARKERS_TAG );
        markers.write_end();
        check_data_exception(
            markers.content(), "marker", "two markers with the same id" );
        Smh3dWriter end{ {} };
        end.write_supermesh( layered_cube() );
        end.add_uint( 0 );
        end.write_end();
        check_data_exception( end.content(), "unread", "end with content" );
        Smh3dWriter after{ {} };
        after.write_supermesh( layered_cube() );
        after.write_end();
        after.write_record( UNKNOWN_TAG );
        check_data_exception(
            after.content(), "after the end", "record after the end" );
    }

    void test_corrupted()
    {
        test_truncated();
        test_corrupted_counts();
        test_corrupted_indices();
        test_corrupted_records();
    }

    void test_not_smh3d()
    {
        for( const std::string_view content :
            { "", "SMH3D ASCII 1.0\n", "SMH3D BIN" } )
        {
            Exception::test(
                !geode::internal::is_smh3d( write_file( content ) ),
                "File should not be a binary supermesh: ", content );
            check_data_exception( content, "header", "wrong header" );
        }
        Exception::test( !geode::internal::is_smh3d( "missing_file.smh3d" ),
            "Missing file should not be a binary supermesh" );
    }

    /*!
     * The layered cube with its 8 half sides in one surface
     */
    Supermesh layered_cube_with_one_side()
    {
        auto cube = layered_cube();
        auto& side = cube.surfaces[3];
        side.name = "Side";
        for( const auto surface : geode::Range{ 4, 11 } )
        {
            for( const auto triangle : cube.surfaces[surface].triangles )
            {
                side.triangles.push_back( triangle );
            }
        }
        cube.surfaces.resize( 4 );
        return cube;
    }

    geode::index_t add_vertex(
        Supermesh& supermesh, const geode::Point3D& point )
    {
        supermesh.points.push_back( point );
        return static_cast< geode::index_t >( supermesh.points.size() - 1 );
    }

    void add_triangle( Supermesh& supermesh,
        geode::index_t surface,
        const std::array< geode::index_t, 3 >& vertices )
    {
        supermesh.surfaces[surface].triangles.push_back(
            static_cast< geode::index_t >( supermesh.triangles.size() ) );
        supermesh.triangles.push_back( vertices );
    }

    void add_surface( Supermesh& supermesh,
        std::string_view name,
        absl::Span< const std::array< geode::index_t, 3 > > triangles )
    {
        const auto surface =
            static_cast< geode::index_t >( supermesh.surfaces.size() );
        supermesh.surfaces.push_back(
            { { SURFACE_TYPE, surface + 1 }, std::string{ name }, {} } );
        for( const auto& triangle : triangles )
        {
            add_triangle( supermesh, surface, triangle );
        }
    }

    struct TopologySizes
    {
        std::size_t corners{ 0 };
        std::size_t curves{ 0 };
        std::size_t patches{ 0 };
    };

    void check_patches( const SupermeshTopology& topology )
    {
        std::vector< geode::index_t > triangles;
        for( const auto& patch : topology.patches )
        {
            Exception::test(
                !patch.triangles.empty(), "Patch should have triangles" );
            triangles.insert( triangles.end(), patch.triangles.begin(),
                patch.triangles.end() );
        }
        absl::c_sort( triangles );
        Exception::test( triangles.size() == topology.triangles.size(),
            "Wrong number of triangles in the patches" );
        for( const auto triangle : geode::Indices{ triangles } )
        {
            Exception::test( triangles[triangle] == triangle, "Triangle ",
                triangle, " should be in one patch" );
        }
    }

    void check_curves( const SupermeshTopology& topology )
    {
        for( const auto& curve : topology.curves )
        {
            Exception::test(
                curve.vertices.size() > 1, "Curve should have an edge" );
            for( const auto position : geode::Indices{ curve.vertices } )
            {
                const auto end =
                    position == 0 || position + 1 == curve.vertices.size();
                Exception::test( end
                                     == absl::c_binary_search( topology.corners,
                                         curve.vertices[position] ),
                    "Curves should have corners at their ends only, see "
                    "vertex ",
                    curve.vertices[position] );
            }
            Exception::test( absl::c_is_sorted( curve.patches ),
                "Patches of a curve should be sorted" );
        }
    }

    SupermeshTopology check_topology( const Supermesh& supermesh,
        const TopologySizes& sizes,
        bool altered,
        std::string_view what )
    {
        auto topology = geode::internal::compute_smh3d_topology( supermesh );
        Exception::test( topology.corners.size() == sizes.corners,
            "Wrong number of corners for ", what, ": ",
            topology.corners.size() );
        Exception::test( topology.curves.size() == sizes.curves,
            "Wrong number of curves for ", what, ": ", topology.curves.size() );
        Exception::test( topology.patches.size() == sizes.patches,
            "Wrong number of patches for ", what, ": ",
            topology.patches.size() );
        Exception::test(
            topology.altered == altered, "Wrong alteration of ", what );
        Exception::test(
            absl::c_is_sorted( topology.corners ), "Corners should be sorted" );
        check_patches( topology );
        check_curves( topology );
        return topology;
    }

    const geode::internal::SupermeshCurve& find_curve(
        const SupermeshTopology& topology,
        absl::Span< const geode::index_t > vertices )
    {
        const auto curve = absl::c_find_if(
            topology.curves, [vertices]( const auto& candidate ) {
                return absl::c_equal( candidate.vertices, vertices )
                       || std::equal( candidate.vertices.rbegin(),
                           candidate.vertices.rend(), vertices.begin(),
                           vertices.end() );
            } );
        Exception::test( curve != topology.curves.end(),
            "Missing curve starting with vertex ", vertices.front() );
        return *curve;
    }

    void test_topology()
    {
        const auto cube = layered_cube();
        const auto topology =
            check_topology( cube, { 12, 20, 11 }, false, "layered cube" );
        Exception::test( topology.triangles == cube.triangles,
            "Triangles should not change" );
        for( const auto patch : geode::Indices{ topology.patches } )
        {
            Exception::test( topology.patches[patch].surface == patch
                                 && topology.patches[patch].triangles
                                        == cube.surfaces[patch].triangles,
                "Patch ", patch, " should be a whole surface" );
        }
        const std::vector< geode::index_t > patches{ 2, 3, 7 };
        Exception::test( find_curve( topology, { 4, 5 } ).patches == patches,
            "Wrong patches around an edge of the horizon" );
    }

    void test_closed_curves()
    {
        const auto topology = check_topology( layered_cube_with_one_side(),
            { 3, 3, 5 }, false, "cube with one side" );
        for( const auto& curve : topology.curves )
        {
            Exception::test(
                curve.vertices.size() == 5
                    && curve.vertices.front() == curve.vertices.back(),
                "Curve should be closed" );
        }
    }

    void test_corner_on_closed_curve()
    {
        // Tetrahedron touching the top border at vertex 9
        auto cube = layered_cube_with_one_side();
        const auto first = add_vertex( cube, geode::Point3D{ { 2., 0., 1. } } );
        const auto second =
            add_vertex( cube, geode::Point3D{ { 2., 1., 1. } } );
        const auto third = add_vertex( cube, geode::Point3D{ { 2., 0., 2. } } );
        add_surface( cube, "touching",
            { { 9, first, second }, { 9, second, third }, { 9, third, first },
                { first, third, second } } );
        const auto topology = check_topology(
            cube, { 3, 3, 6 }, false, "patch touching a curve" );
        const std::vector< geode::index_t > corners{ 0, 4, 9 };
        Exception::test( topology.corners == corners,
            "Vertex touched by another patch should be a corner" );
    }

    void test_internal_curve()
    {
        auto cube = layered_cube_with_one_side();
        cube.lines.push_back( { "vertical line", { 0, 4 } } );
        const auto topology =
            check_topology( cube, { 3, 4, 5 }, false, "line inside a patch" );
        const auto& patches = find_curve( topology, { 0, 4 } ).patches;
        Exception::test( patches.size() == 2 && patches[0] == patches[1]
                             && topology.patches[patches[0]].surface == 3,
            "Patch should be on both sides of the line" );
    }

    /*!
     * Layered cube with two lines in its upper block and a point in the lower
     * one, all without triangles. The point is the last vertex.
     */
    Supermesh cube_with_free_lines_and_point()
    {
        auto cube = layered_cube();
        for( const auto x : { 0.2, 0.4, 0.6 } )
        {
            for( const auto y : { 0.4, 0.6 } )
            {
                add_vertex( cube, geode::Point3D{ { x, y, 0.7 } } );
            }
        }
        cube.lines.push_back( { "open line", { 12, 13, 14 } } );
        cube.lines.push_back( { "closed line", { 17, 15, 16, 17 } } );
        cube.corners.push_back( { "point on corner", 0 } );
        const auto point =
            add_vertex( cube, geode::Point3D{ { 0.1, 0.1, 0.1 } } );
        cube.corners.push_back( { "free point", point } );
        return cube;
    }

    void test_free_lines_and_points()
    {
        const auto cube = cube_with_free_lines_and_point();
        const auto point =
            static_cast< geode::index_t >( cube.points.size() - 1 );
        const auto topology = check_topology(
            cube, { 16, 22, 11 }, false, "lines on no triangle" );
        Exception::test( find_curve( topology, { 12, 13, 14 } ).patches.empty(),
            "Open line should have no patch" );
        Exception::test( absl::c_count_if( topology.curves,
                             []( const auto& curve ) {
                                 return curve.patches.empty();
                             } )
                             == 2,
            "Two curves should have no patch" );
        const std::vector< geode::index_t > corners{ 0, 1, 2, 3, 4, 5, 6, 7, 8,
            9, 10, 11, 12, 14, 15, point };
        Exception::test( topology.corners == corners, "Wrong corners" );
    }

    /*!
     * Cylinder around two rings of 3 vertices, whose bases are cones with the
     * same apex: vertex 0
     */
    Supermesh pinched_cylinder()
    {
        Supermesh cylinder;
        cylinder.points.push_back( geode::Point3D{ { 0., 0., 0. } } );
        for( const auto z : { 1., -1. } )
        {
            cylinder.points.push_back( geode::Point3D{ { 1., 0., z } } );
            cylinder.points.push_back( geode::Point3D{ { -0.5, 0.8, z } } );
            cylinder.points.push_back( geode::Point3D{ { -0.5, -0.8, z } } );
        }
        add_surface( cylinder, "pinched",
            { { 0, 1, 2 }, { 0, 2, 3 }, { 0, 3, 1 }, { 1, 4, 2 }, { 2, 4, 5 },
                { 2, 5, 3 }, { 3, 5, 6 }, { 3, 6, 1 }, { 1, 6, 4 }, { 0, 5, 4 },
                { 0, 6, 5 }, { 0, 4, 6 } } );
        return cylinder;
    }

    void test_pinched_patch()
    {
        const auto topology =
            check_topology( pinched_cylinder(), { 1, 0, 1 }, false,
                "pinched "
                "cylinder" );
        Exception::test( topology.corners.front() == 0,
            "Pinched vertex should be a corner" );
    }

    void test_degenerated()
    {
        auto cube = layered_cube();
        const auto triangles = cube.triangles;
        // First in the list, to shift the indices of all the others
        cube.triangles.insert( cube.triangles.begin(), { 0, 0, 1 } );
        for( auto& surface : cube.surfaces )
        {
            for( auto& triangle : surface.triangles )
            {
                triangle++;
            }
        }
        cube.surfaces[0].triangles.push_back( 0 );
        const auto topology = check_topology(
            cube, { 12, 20, 11 }, true, "degenerated triangle" );
        Exception::test( topology.triangles == triangles,
            "Only the degenerated triangle should be dropped" );
        for( const auto patch : geode::Indices{ topology.patches } )
        {
            Exception::test( topology.patches[patch].surface == patch,
                "Wrong surface of patch ", patch );
        }
    }

    struct ModelSizes
    {
        geode::index_t corners{ 0 };
        geode::index_t lines{ 0 };
        geode::index_t surfaces{ 0 };
        geode::index_t blocks{ 0 };
        geode::index_t faults{ 0 };
        geode::index_t horizons{ 0 };
        geode::index_t fault_blocks{ 0 };
        geode::index_t units{ 0 };
        geode::index_t boundaries{ 0 };
    };

    constexpr ModelSizes LAYERED_CUBE_SIZES{ 12, 20, 11, 2, 0, 1, 1, 2, 3 };

    void check_sizes( const geode::StructuralModel& model,
        const ModelSizes& sizes,
        std::string_view what )
    {
        const auto check = [&what]( geode::index_t number,
                               geode::index_t answer,
                               std::string_view components ) {
            Exception::test( number == answer, "Wrong number of ", components,
                " for ", what, ": ", number, " instead of ", answer );
        };
        check( model.nb_corners(), sizes.corners, "corners" );
        check( model.nb_lines(), sizes.lines, "lines" );
        check( model.nb_surfaces(), sizes.surfaces, "surfaces" );
        check( model.nb_blocks(), sizes.blocks, "blocks" );
        check( model.nb_faults(), sizes.faults, "faults" );
        check( model.nb_horizons(), sizes.horizons, "horizons" );
        check( model.nb_fault_blocks(), sizes.fault_blocks, "fault blocks" );
        check( model.nb_stratigraphic_units(), sizes.units, "units" );
        check( model.nb_model_boundaries(), sizes.boundaries, "boundaries" );
    }

    geode::StructuralModel check_model( const Supermesh& supermesh,
        const ModelSizes& sizes,
        bool inspection_required,
        std::string_view what )
    {
        WarningsRecorder::messages().clear();
        auto result = geode::internal::build_smh3d_model( supermesh );
        check_sizes( result.model, sizes, what );
        Exception::test( result.inspection_required == inspection_required,
            "Wrong need of inspection for ", what );
        return std::move( result.model );
    }

    template < typename Range >
    const auto* find_component( Range components, std::string_view name )
    {
        for( const auto& component : components )
        {
            if( component.name() == name )
            {
                return &component;
            }
        }
        throw Exception{ nullptr, geode::OpenGeodeException::TYPE::data,
            "Missing component ", name };
    }

    void check_block( const geode::StructuralModel& model,
        std::string_view name,
        geode::index_t nb_boundaries,
        geode::index_t nb_internals )
    {
        const auto& block = *find_component( model.blocks(), name );
        Exception::test( model.nb_boundaries( block.id() ) == nb_boundaries,
            "Wrong number of boundaries for block ", name, ": ",
            model.nb_boundaries( block.id() ) );
        Exception::test( model.nb_internals( block.id() ) == nb_internals,
            "Wrong number of internal components for block ", name, ": ",
            model.nb_internals( block.id() ) );
    }

    void check_layered_cube( const Supermesh& cube, std::string_view what )
    {
        const auto model = check_model( cube, LAYERED_CUBE_SIZES, false, what );
        check_block( model, "lower", 6, 0 );
        check_block( model, "upper", 6, 0 );
        Exception::test( !model.name(), "Model should not have a name" );
        for( const auto& unit : model.stratigraphic_units() )
        {
            for( const auto& block : model.stratigraphic_unit_items( unit ) )
            {
                Exception::test( absl::StrCat( block.name().value(), "_unit" )
                                     == unit.name(),
                    "Wrong block in ", unit.name().value() );
            }
        }
    }

    void test_model()
    {
        auto cube = layered_cube();
        check_layered_cube( cube, "layered cube" );
        cube.corners.push_back( { "first corner", 0 } );
        const auto model =
            check_model( cube, LAYERED_CUBE_SIZES, false, "named corner" );
        const auto& corner = *find_component( model.corners(), "first corner" );
        Exception::test( corner.mesh().point( 0 ) == cube.points[0],
            "Wrong corner has a name" );
    }

    void test_georeferenced()
    {
        const geode::Point3D origin{ { 9.39e6, 1.11e7, 0. } };
        Smh3dFormat format;
        format.origin = origin;
        check_layered_cube( geode::internal::read_smh3d( write_file(
                                smh3d_content( layered_cube(), format ) ) ),
            "georeferenced cube" );
        // Its volume is lost in the rounding errors of large coordinates
        constexpr double SIZE{ 0.01 };
        auto cube = layered_cube();
        for( auto& point : cube.points )
        {
            point = point * SIZE + origin;
        }
        for( auto& [marker, points] : cube.markers )
        {
            geode_unused( marker );
            for( auto& point : points )
            {
                point = point * SIZE + origin;
            }
        }
        check_layered_cube( cube, "small georeferenced cube" );
    }

    void test_orientations()
    {
        auto cube = layered_cube();
        for( const auto triangle : geode::Indices{ cube.triangles } )
        {
            if( triangle % 2 == 0 )
            {
                std::swap(
                    cube.triangles[triangle][1], cube.triangles[triangle][2] );
            }
        }
        check_layered_cube( cube, "cube with mixed orientations" );
    }

    /*!
     * Add a box with its own points, and one surface per side
     */
    void add_box( Supermesh& supermesh,
        std::string_view name,
        const geode::Point3D& min,
        const geode::Point3D& max )
    {
        const auto first =
            static_cast< geode::index_t >( supermesh.points.size() );
        for( const auto z : { min.value( 2 ), max.value( 2 ) } )
        {
            for( const auto& [x, y] :
                { std::make_pair( min.value( 0 ), min.value( 1 ) ),
                    std::make_pair( max.value( 0 ), min.value( 1 ) ),
                    std::make_pair( max.value( 0 ), max.value( 1 ) ),
                    std::make_pair( min.value( 0 ), max.value( 1 ) ) } )
            {
                add_vertex( supermesh, geode::Point3D{ { x, y, z } } );
            }
        }
        for( const auto& quad : std::vector< std::array< geode::index_t, 4 > >{
                 { 0, 3, 2, 1 }, { 4, 5, 6, 7 }, { 0, 1, 5, 4 }, { 1, 2, 6, 5 },
                 { 2, 3, 7, 6 }, { 3, 0, 4, 7 } } )
        {
            add_quad( supermesh, name,
                { first + quad[0], first + quad[1], first + quad[2],
                    first + quad[3] } );
        }
    }

    void test_cavity()
    {
        auto cube = layered_cube();
        const SupermeshId marker{ MARKER_TYPE, 3 };
        cube.markers[marker] = { geode::Point3D{ { 0.5, 0.5, 0.3 } } };
        cube.markers[cube.blocks[0].markers[0]] = { geode::Point3D{
            { 0.1, 0.2, 0.1 } } };
        cube.blocks.push_back( { { BLOCK_TYPE, 3 }, "inner", {}, { marker } } );
        add_box( cube, "inner side", geode::Point3D{ { 0.4, 0.4, 0.2 } },
            geode::Point3D{ { 0.6, 0.6, 0.4 } } );
        for( const auto surface : geode::Range{ 11, 17 } )
        {
            cube.blocks[0].surfaces.push_back( cube.surfaces[surface].id );
            cube.blocks[2].surfaces.push_back( cube.surfaces[surface].id );
        }
        const auto model = check_model(
            cube, { 20, 32, 17, 3, 0, 1, 1, 2, 3 }, false, "cavity" );
        check_block( model, "lower", 12, 0 );
        check_block( model, "upper", 6, 0 );
        check_block( model, "inner", 6, 0 );
    }

    void test_internal_fault()
    {
        // The fault hangs from the two edges 12-13 and 13-14 of the horizon
        auto cube = layered_cube();
        for( const auto z : { 0.5, 0.25 } )
        {
            for( const auto x : { 0.25, 0.5, 0.75 } )
            {
                add_vertex( cube, geode::Point3D{ { x, 0.5, z } } );
            }
        }
        cube.triangles[4] = { 4, 5, 13 };
        cube.triangles[5] = { 5, 14, 13 };
        for( const auto& triangle :
            std::vector< std::array< geode::index_t, 3 > >{ { 4, 13, 12 },
                { 5, 6, 14 }, { 6, 13, 14 }, { 6, 7, 13 }, { 7, 12, 13 },
                { 7, 4, 12 } } )
        {
            add_triangle( cube, 2, triangle );
        }
        add_surface( cube, "fault",
            { { 12, 13, 16 }, { 12, 16, 15 }, { 13, 14, 17 },
                { 13, 17, 16 } } );
        const auto fault = cube.surfaces.back().id;
        cube.blocks[0].surfaces.push_back( fault );
        cube.faults.push_back( { "Fault", { fault } } );
        const auto model = check_model(
            cube, { 14, 22, 12, 2, 1, 1, 1, 2, 3 }, false, "internal fault" );
        check_block( model, "lower", 6, 1 );
        check_block( model, "upper", 6, 0 );
        const auto& surface = *find_component( model.surfaces(), "fault" );
        for( const auto& block : model.embedding_blocks( surface ) )
        {
            Exception::test(
                block.name() == "lower", "Fault should be in the lower block" );
        }
        const auto& horizon = *find_component( model.surfaces(), "horizon" );
        Exception::test( model.nb_internal_lines( horizon ) == 1,
            "Horizon should have one internal line" );
        for( const auto& line : model.internal_lines( horizon ) )
        {
            Exception::test( model.is_boundary( line, surface ),
                "Line inside the horizon should bound the fault" );
        }
        const auto& mesh = horizon.mesh();
        Exception::test( mesh.nb_vertices() == 8,
            "Vertex inside the internal line should be split, got ",
            mesh.nb_vertices(), " vertices" );
        geode::index_t nb_border_edges{ 0 };
        for( const auto polygon : geode::Range{ mesh.nb_polygons() } )
        {
            for( const auto edge : geode::LRange{ 3 } )
            {
                if( mesh.is_edge_on_border( { polygon, edge } ) )
                {
                    nb_border_edges++;
                }
            }
        }
        Exception::test( nb_border_edges == 8,
            "Horizon should be cut along its internal line, got ",
            nb_border_edges, " border edges" );
    }

    void remove_geology( Supermesh& supermesh )
    {
        supermesh.markers.clear();
        supermesh.blocks.clear();
        supermesh.units.clear();
        supermesh.interfaces.clear();
        supermesh.fault_blocks.clear();
        supermesh.boundaries.clear();
    }

    void test_crossing_fault()
    {
        auto cube = layered_cube();
        remove_geology( cube );
        check_model( cube, { 12, 20, 11, 2, 0, 0, 0, 0, 10 }, false,
            "cube without geology" );
        const auto first = static_cast< geode::index_t >( cube.points.size() );
        add_vertex( cube, geode::Point3D{ { 0.5, 0.3, 0.6 } } );
        add_vertex( cube, geode::Point3D{ { 1.5, 0.3, 0.6 } } );
        add_vertex( cube, geode::Point3D{ { 1.5, 0.3, 0.9 } } );
        add_vertex( cube, geode::Point3D{ { 0.5, 0.3, 0.9 } } );
        add_quad( cube, "Fault 1", { first, first + 1, first + 2, first + 3 } );
        check_topology( cube, { 13, 21, 12 }, false, "crossing fault" );
        const auto model = check_model(
            cube, { 13, 21, 12, 2, 1, 0, 0, 0, 10 }, false, "crossing fault" );
        const auto& fault = *find_component( model.faults(), "Fault 1" );
        Exception::test( model.nb_items( fault.id() ) == 1,
            "Fault should have one surface" );
    }

    /*!
     * Check that the unit of the lost block is not created, and that the model
     * has both volumes
     */
    void check_lost_block( const Supermesh& cube, std::string_view what )
    {
        auto sizes = LAYERED_CUBE_SIZES;
        sizes.units = 1;
        const auto model = check_model( cube, sizes, true, what );
        const auto& fault_block =
            *find_component( model.fault_blocks(), "fault_block" );
        Exception::test( model.nb_items( fault_block.id() ) == 1,
            "Fault block should have the known block only" );
    }

    void test_lost_blocks()
    {
        auto missing = layered_cube();
        missing.blocks.pop_back();
        check_lost_block( missing, "missing block" );
        auto markers = layered_cube();
        markers.markers[markers.blocks[0].markers[0]].push_back(
            geode::Point3D{ { 0.5, 0.5, 0.8 } } );
        check_lost_block( markers, "block with markers in several regions" );
    }

    void test_unknown_references()
    {
        const SupermeshId surface{ SURFACE_TYPE, 99 };
        const SupermeshId block{ BLOCK_TYPE, 99 };
        const SupermeshId marker{ MARKER_TYPE, 99 };
        auto groups = layered_cube();
        groups.interfaces[0].items.push_back( surface );
        check_model(
            groups, LAYERED_CUBE_SIZES, true, "unknown surface of a group" );
        groups = layered_cube();
        groups.units[0].items.push_back( block );
        check_model(
            groups, LAYERED_CUBE_SIZES, true, "unknown block of a group" );
        groups = layered_cube();
        groups.faults.push_back( { "unknown", { surface } } );
        check_model(
            groups, LAYERED_CUBE_SIZES, true, "group of unknown surfaces" );
        auto blocks = layered_cube();
        blocks.blocks[0].markers.push_back( marker );
        check_model(
            blocks, LAYERED_CUBE_SIZES, true, "unknown marker of a block" );
    }

    void test_empty_groups()
    {
        auto cube = layered_cube();
        cube.faults.push_back( { "empty", {} } );
        check_model( cube, LAYERED_CUBE_SIZES, false, "empty group" );
    }

    void test_components_without_surface()
    {
        const auto model = check_model( cube_with_free_lines_and_point(),
            { 16, 22, 11, 2, 0, 1, 1, 2, 3 }, false, "lines on no surface" );
        check_block( model, "lower", 6, 1 );
        check_block( model, "upper", 6, 2 );
    }

    void test_pinched_surface()
    {
        const auto model = check_model( pinched_cylinder(),
            { 1, 0, 1, 1, 0, 0, 0, 0, 1 }, false, "pinched surface" );
        const auto& surface = *find_component( model.surfaces(), "pinched" );
        Exception::test( surface.mesh().nb_vertices() == 8,
            "Surface should have two vertices at the apex, got ",
            surface.mesh().nb_vertices(), " vertices" );
        Exception::test( model.nb_internal_corners( surface ) == 1,
            "Apex should be inside the surface" );
    }

    void test_touching_blocks()
    {
        // Tetrahedron with only a vertex on the cube, outside then inside
        for( const auto offset : { 0.2, -0.2 } )
        {
            auto cube = layered_cube_with_one_side();
            remove_geology( cube );
            const auto first = add_vertex(
                cube, geode::Point3D{ { 1. + offset, 0.2, 1. + offset } } );
            const auto second = add_vertex(
                cube, geode::Point3D{ { 1. + offset, 0.3, 1. + offset } } );
            const auto third = add_vertex(
                cube, geode::Point3D{ { 1. + offset, 0.2, 1. + 2 * offset } } );
            add_surface( cube, "touching",
                { { 9, first, second }, { 9, second, third },
                    { 9, third, first }, { first, third, second } } );
            const auto outside = offset > 0;
            const geode::index_t nb_boundaries = outside ? 4 : 3;
            const auto model =
                check_model( cube, { 3, 3, 6, 3, 0, 0, 0, 0, nb_boundaries },
                    false, "touching blocks" );
            const auto& surface =
                *find_component( model.surfaces(), "touching" );
            Exception::test(
                model.nb_incidences( surface.id() ) == ( outside ? 1 : 2 ),
                "Wrong number of blocks around the tetrahedron" );
            Exception::test( model.nb_internal_corners( surface ) == 1,
                "Contact should be inside the surface of the tetrahedron" );
        }
    }

    void test_touching_fault()
    {
        // Inside the upper block, with only a vertex on its boundary
        auto cube = layered_cube();
        remove_geology( cube );
        const auto first =
            add_vertex( cube, geode::Point3D{ { 0.8, 0.2, 0.8 } } );
        const auto second =
            add_vertex( cube, geode::Point3D{ { 0.8, 0.3, 0.7 } } );
        add_surface( cube, "falla", { { 9, first, second } } );
        const auto model = check_model(
            cube, { 12, 21, 12, 2, 1, 0, 0, 0, 10 }, false, "touching fault" );
        const auto& fault = *find_component( model.surfaces(), "falla" );
        Exception::test( model.nb_embedding_blocks( fault ) == 1,
            "Fault should be inside a block" );
    }

    void test_mobius_strip()
    {
        Supermesh strip;
        strip.points = { geode::Point3D{ { 1., 0., 0. } },
            geode::Point3D{ { 0.3, 0.9, 0.4 } },
            geode::Point3D{ { -0.8, 0.6, -0.3 } },
            geode::Point3D{ { -0.8, -0.6, 0.7 } },
            geode::Point3D{ { 0.3, -0.9, -0.5 } } };
        add_surface( strip, "strip",
            { { 0, 1, 2 }, { 1, 2, 3 }, { 2, 3, 4 }, { 3, 4, 0 },
                { 4, 0, 1 } } );
        check_topology( strip, { 1, 1, 1 }, false, "Mobius strip" );
        check_model(
            strip, { 1, 1, 1, 0, 0, 0, 0, 0, 0 }, true, "Mobius strip" );
    }

    void check_boundary_counts( const geode::StructuralModel& model,
        absl::Span< const geode::index_t > answer,
        std::string_view what )
    {
        std::vector< geode::index_t > counts;
        for( const auto& block : model.blocks() )
        {
            counts.push_back( model.nb_boundaries( block.id() ) );
        }
        absl::c_sort( counts );
        Exception::test( absl::c_equal( counts, answer ),
            "Wrong numbers of block boundaries for ", what, ": ",
            absl::StrJoin( counts, " " ) );
    }

    void test_stacked_cubes()
    {
        for( const auto offset : { 0., 1e7 } )
        {
            for( const auto lowest_first : { true, false } )
            {
                Supermesh cubes;
                for( const auto z :
                    { lowest_first ? 0. : 1., lowest_first ? 1. : 0. } )
                {
                    add_box( cubes, absl::StrCat( "cube ", z ),
                        geode::Point3D{ { offset, offset, z } },
                        geode::Point3D{ { offset + 1, offset + 1, z + 1 } } );
                }
                check_topology( cubes, { 16, 24, 12 }, false, "stacked cubes" );
                const auto model = check_model( cubes,
                    { 16, 24, 12, 2, 0, 0, 0, 0, 2 }, false, "stacked cubes" );
                check_boundary_counts( model, { 6, 6 }, "stacked cubes" );
            }
        }
    }

    void test_box_on_horizon()
    {
        auto cube = layered_cube();
        add_box( cube, "box", geode::Point3D{ { 0.2, 0.2, 0.5 } },
            geode::Point3D{ { 0.4, 0.4, 0.8 } } );
        const auto model = check_model( cube, { 20, 32, 17, 3, 0, 1, 1, 2, 3 },
            false, "box on the horizon" );
        check_block( model, "lower", 6, 0 );
        check_block( model, "upper", 12, 0 );
        check_boundary_counts( model, { 6, 6, 12 }, "box on the horizon" );
    }

    void test_two_blocks_in_region()
    {
        auto cube = layered_cube();
        auto block = cube.blocks[1];
        block.id.number = 3;
        block.name = "other";
        cube.blocks.push_back( block );
        const auto model = check_model( cube, LAYERED_CUBE_SIZES, true,
            "two supermesh blocks in a region" );
        check_block( model, "upper", 6, 0 );
        check_warning( { "upper", "other" } );
    }

    /*!
     * Four unit cubes: two units crossed by a fault. The block bxz is at x and
     * z, in the unit z and the fault block x.
     */
    Supermesh faulted_cubes()
    {
        Supermesh cubes;
        for( const auto z : { 0., 1., 2. } )
        {
            for( const auto y : { 0., 1. } )
            {
                for( const auto x : { 0., 1., 2. } )
                {
                    add_vertex( cubes, geode::Point3D{ { x, y, z } } );
                }
            }
        }
        SupermeshGroup fault{ "fault", {} };
        SupermeshGroup interface_group{ "interface", {} };
        cubes.units = { { "unit0", {} }, { "unit1", {} } };
        cubes.fault_blocks = { { "fault_block0", {} }, { "fault_block1", {} } };
        for( const auto z : geode::Range{ 2 } )
        {
            for( const auto x : geode::Range{ 2 } )
            {
                const auto number = ( 2 * z ) + x + 1;
                const SupermeshId block{ BLOCK_TYPE, number };
                const SupermeshId marker{ MARKER_TYPE, number };
                cubes.markers[marker] = { geode::Point3D{
                    { x + 0.4, 0.3, z + 0.6 } } };
                cubes.blocks.push_back(
                    { block, absl::StrCat( "b", x, z ), {}, { marker } } );
                cubes.units[z].items.push_back( block );
                cubes.fault_blocks[x].items.push_back( block );
            }
        }
        const auto add_side = [&cubes](
                                  const std::array< geode::index_t, 4 >& quad,
                                  absl::Span< const geode::index_t > blocks ) {
            add_quad( cubes, "side", quad );
            for( const auto block : blocks )
            {
                cubes.blocks[block].surfaces.push_back(
                    cubes.surfaces.back().id );
            }
            return cubes.surfaces.back().id;
        };
        for( const auto side : geode::Range{ 2 } )
        {
            // Point and block at the lowest x and z
            const auto column = side;
            const auto layer = 6 * side;
            // Outer sides at x = 0 or 2, fault, outer sides at z = 0 or 2 and
            // interface
            add_side(
                { layer, layer + 3, layer + 9, layer + 6 }, { 2 * side } );
            add_side( { layer + 2, layer + 5, layer + 11, layer + 8 },
                { 2 * side + 1 } );
            fault.items.push_back(
                add_side( { layer + 1, layer + 4, layer + 10, layer + 7 },
                    { 2 * side, 2 * side + 1 } ) );
            add_side(
                { column, column + 1, column + 4, column + 3 }, { side } );
            add_side( { column + 12, column + 13, column + 16, column + 15 },
                { side + 2 } );
            interface_group.items.push_back(
                add_side( { column + 6, column + 7, column + 10, column + 9 },
                    { side, side + 2 } ) );
            for( const auto x : geode::Range{ 2 } )
            {
                for( const auto y : { 0U, 3U } )
                {
                    const auto first = layer + x + y;
                    add_side( { first, first + 1, first + 7, first + 6 },
                        { 2 * side + x } );
                }
            }
        }
        cubes.faults.push_back( fault );
        cubes.interfaces.push_back( interface_group );
        return cubes;
    }

    constexpr ModelSizes FAULTED_CUBES_SIZES{ 18, 33, 20, 4, 1, 1, 2, 2, 0 };

    void check_unit( const geode::StructuralModel& model,
        std::string_view name,
        absl::Span< const std::string_view > answer )
    {
        std::vector< std::string > blocks;
        for( const auto& block : model.stratigraphic_unit_items(
                 *find_component( model.stratigraphic_units(), name ) ) )
        {
            blocks.emplace_back( block.name().value_or( "unnamed" ) );
        }
        absl::c_sort( blocks );
        Exception::test( absl::c_equal( blocks, answer ), "Wrong blocks in ",
            name, ": ", absl::StrJoin( blocks, " " ) );
    }

    void test_faulted_cubes()
    {
        const auto model = check_model(
            faulted_cubes(), FAULTED_CUBES_SIZES, false, "faulted cubes" );
        check_unit( model, "unit0", { "b00", "b10" } );
        check_unit( model, "unit1", { "b01", "b11" } );
    }

    void test_missing_block_in_unit()
    {
        auto cubes = faulted_cubes();
        cubes.blocks.pop_back();
        const auto model = check_model(
            cubes, FAULTED_CUBES_SIZES, true, "missing block in a unit" );
        check_unit( model, "unit0", { "b00", "b10" } );
        check_unit( model, "unit1", { "b01" } );
    }

    void test_input()
    {
        const auto filename = write_file( smh3d_content( layered_cube(), {} ) );
        Exception::test(
            geode::is_structural_model_loadable( filename ).value() == 1,
            "Supermesh should be loadable" );
        const auto models = geode::load_structural_model( filename );
        Exception::test(
            models.size() == 1, "Supermesh should have one model" );
        check_sizes( models.front(), LAYERED_CUBE_SIZES, "loaded cube" );
        Exception::test( models.front().name() == "test_smh3d_generated",
            "Model should be named after the file" );
        const auto output =
            absl::StrCat( "test_smh3d.", models.front().native_extension() );
        geode::save_structural_model( models.front(), output );
        const auto reloaded = geode::load_structural_model( output );
        check_sizes( reloaded.front(), LAYERED_CUBE_SIZES, "reloaded cube" );
        Exception::test( geode::is_structural_model_loadable(
                             write_file( "not a supermesh" ) )
                                 .value()
                             == 0,
            "Garbage should not be loadable" );
    }
} // namespace

int main()
{
    try
    {
        geode::OpenGeodeGeosciencesIOModelLibrary::initialize();
        geode::LoggerManager::register_client(
            std::make_unique< WarningsRecorder >() );

        test_reader();
        test_origin();
        test_unknown_record();
        test_corrupted();
        test_not_smh3d();
        test_topology();
        test_closed_curves();
        test_corner_on_closed_curve();
        test_internal_curve();
        test_free_lines_and_points();
        test_pinched_patch();
        test_degenerated();
        test_model();
        test_georeferenced();
        test_orientations();
        test_cavity();
        test_internal_fault();
        test_crossing_fault();
        test_lost_blocks();
        test_unknown_references();
        test_empty_groups();
        test_components_without_surface();
        test_pinched_surface();
        test_touching_blocks();
        test_touching_fault();
        test_mobius_strip();
        test_stacked_cubes();
        test_box_on_horizon();
        test_two_blocks_in_region();
        test_faulted_cubes();
        test_missing_block_in_unit();
        test_input();

        geode::Logger::info( "[TEST SUCCESS]" );

        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
