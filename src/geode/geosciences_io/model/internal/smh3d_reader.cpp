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

#include <geode/geosciences_io/model/internal/smh3d_reader.hpp>

#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iterator>

#include <absl/strings/match.h>

#include <geode/basic/range.hpp>
#include <geode/basic/string.hpp>

// File content: a text line, then a big-endian XDR stream in RPC record
// marking. Each fragment is preceded by its length on 31 bits, the high bit
// marks the last fragment of a record. Each record starts with its tag.
//
// Types of the values, all indices start from 0:
// - uint: 4 bytes
// - string: uint length, then the bytes padded to a multiple of 4
// - id: uint type and uint number, or number << 3 | type on a single uint if
//   there is no "(v." in the text line
// - ids, indices, points: uint count, then the elements. A point is 3 doubles.
// - properties: (string key, uint kind, value) until an empty key. The value is
//   a string for the kind 8 and a uint for the kind 0x16.
//
// Records, where n x (...) is a uint count followed by the elements. The lists
// marked with * were empty in all the known files. Their meaning is unknown,
// they are read as ids and skipped.
//   300: origin, a point to add to all the others
//   500: points, n x (id, point)
//   600: triangles, n x (id, 3 uint vertices)
//   700: blocks, n x (id, string name, properties, ids of surfaces, 4 ids*,
//        ids of markers)
//   701: blocks, n x (id, string name, 5 ids*, properties, ids*), then for each
//        block (ids of surfaces, 3 ids*, ids of markers)
//   800: surfaces, n x (id, string name, indices of triangles, properties)
//   801: same as 800, then for each surface (ids of lines, skipped, 2 ids*)
//  1200: markers, n x (id, string name, points, properties)
//  1400: lines, n x (id, string name, indices of vertices, properties, ids of
//        end points, skipped)
//  1500: corners, n x (id, string name, uint vertex, properties)
//  9400: geology, 5 lists n x (id, string name, ids, properties):
//        stratigraphic units (ids of blocks), interfaces (ids of surfaces, with
//        other ids after the properties, skipped), fault blocks (ids of
//        blocks), faults and boundaries (ids of surfaces)
//  9900: end of the file, empty
// The other records are ignored.

namespace
{
    constexpr std::string_view SMH3D_HEADER{ "SMH3D BINARY 1.0" };
    constexpr std::uint32_t BYTE_BITS{ 8 };
    constexpr std::uint32_t UINT_BITS{ 32 };
    // A packed id is number << ID_TYPE_BITS | type
    constexpr std::uint32_t ID_TYPE_BITS{ 3 };
    constexpr std::uint32_t ID_TYPE_MASK{ 7 };
    constexpr std::size_t UINT_SIZE{ 4 };
    constexpr std::size_t POINT_SIZE{ 24 };

    // Tags of the decoded records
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

    template < typename... Args >
    void check_smh3d( bool condition, const Args&... message )
    {
        geode::OpenGeodeGeosciencesIOModelException::check_exception( condition,
            nullptr, geode::OpenGeodeException::TYPE::data, "[SMH3DInput] ",
            message... );
    }

    /*!
     * Sequential reader of XDR values, checking the remaining bytes before
     * each reading.
     */
    class XdrReader
    {
    public:
        XdrReader( std::string_view bytes, bool packed_ids )
            : bytes_{ bytes }, packed_ids_{ packed_ids }
        {
        }

        [[nodiscard]] bool empty() const
        {
            return bytes_.empty();
        }

        std::string_view read_bytes( std::size_t size )
        {
            check_smh3d( size <= bytes_.size(), "Truncated content: ", size,
                " bytes expected, ", bytes_.size(), " remaining" );
            const auto result = bytes_.substr( 0, size );
            bytes_.remove_prefix( size );
            return result;
        }

        std::uint32_t read_uint()
        {
            std::uint32_t value{ 0 };
            for( const auto byte : read_bytes( UINT_SIZE ) )
            {
                value =
                    value << BYTE_BITS | static_cast< std::uint8_t >( byte );
            }
            return value;
        }

        geode::Point3D read_point()
        {
            geode::Point3D point;
            for( const auto axis : geode::LRange{ 3 } )
            {
                point.set_value( axis, read_double() );
            }
            return point;
        }

        std::string read_string()
        {
            const std::size_t size{ read_uint() };
            const auto padded_size =
                ( size + UINT_SIZE - 1 ) / UINT_SIZE * UINT_SIZE;
            return std::string{ read_bytes( padded_size ).substr( 0, size ) };
        }

        geode::internal::SupermeshId read_id()
        {
            const auto value = read_uint();
            if( packed_ids_ )
            {
                return { value & ID_TYPE_MASK, value >> ID_TYPE_BITS };
            }
            return { value, read_uint() };
        }

        /*!
         * Read the number of elements of a list, each one using at least an id
         * and the given size.
         */
        geode::index_t read_nb_items( std::size_t min_size_without_id )
        {
            return read_count( id_size() + min_size_without_id );
        }

        std::vector< geode::internal::SupermeshId > read_ids()
        {
            std::vector< geode::internal::SupermeshId > ids(
                read_nb_items( 0 ) );
            for( auto& item : ids )
            {
                item = read_id();
            }
            return ids;
        }

        void skip_ids( geode::index_t nb_lists )
        {
            for( const auto list : geode::Range{ nb_lists } )
            {
                geode_unused( list );
                read_bytes( read_nb_items( 0 ) * id_size() );
            }
        }

        std::vector< geode::index_t > read_indices()
        {
            std::vector< geode::index_t > indices( read_count( UINT_SIZE ) );
            for( auto& index : indices )
            {
                index = read_uint();
            }
            return indices;
        }

        std::vector< geode::Point3D > read_points()
        {
            std::vector< geode::Point3D > points( read_count( POINT_SIZE ) );
            for( auto& point : points )
            {
                point = read_point();
            }
            return points;
        }

        void skip_properties()
        {
            constexpr std::uint32_t STRING_KIND{ 8 };
            constexpr std::uint32_t INTEGER_KIND{ 0x16 };
            for( auto key = read_string(); !key.empty(); key = read_string() )
            {
                const auto kind = read_uint();
                check_smh3d( kind == STRING_KIND || kind == INTEGER_KIND,
                    "Unknown kind ", kind, " of property ", key );
                if( kind == STRING_KIND )
                {
                    read_string();
                }
                else
                {
                    read_uint();
                }
            }
        }

    private:
        [[nodiscard]] std::size_t id_size() const
        {
            return packed_ids_ ? UINT_SIZE : 2 * UINT_SIZE;
        }

        double read_double()
        {
            const std::uint64_t high{ read_uint() };
            const auto bits = high << UINT_BITS | read_uint();
            double value{ 0 };
            std::memcpy( &value, &bits, sizeof( value ) );
            return value;
        }

        /*!
         * The count is checked, it can be used to allocate memory
         */
        geode::index_t read_count( std::size_t min_item_size )
        {
            const auto count = read_uint();
            check_smh3d( count <= bytes_.size() / min_item_size, "Wrong count ",
                count, ": only ", bytes_.size(), " bytes remaining" );
            return count;
        }

    private:
        std::string_view bytes_;
        bool packed_ids_;
    };

    class SMH3DReaderImpl
    {
    public:
        explicit SMH3DReaderImpl( std::string_view filename )
        {
            std::ifstream file{ geode::to_string( filename ),
                std::ios::binary };
            std::string header;
            std::getline( file, header );
            check_smh3d(
                file.good() && absl::StartsWith( header, SMH3D_HEADER ),
                "Wrong header in file ", filename );
            packed_ids_ = !absl::StrContains( header, "(v." );
            content_.assign( std::istreambuf_iterator< char >{ file }, {} );
        }

        geode::internal::Supermesh read()
        {
            XdrReader stream{ content_, packed_ids_ };
            while( read_record( stream ) )
            {
            }
            check_smh3d(
                stream.empty(), "Unexpected content after the end record" );
            check_vertices();
            check_surfaces();
            add_origin();
            return std::move( supermesh_ );
        }

    private:
        /*!
         * @return false if it is the end record
         */
        bool read_record( XdrReader& stream )
        {
            constexpr std::uint32_t LAST_FRAGMENT{ 0x80000000 };
            std::string bytes;
            for( auto last = false; !last; )
            {
                const auto mark = stream.read_uint();
                last = ( mark & LAST_FRAGMENT ) != 0;
                bytes += stream.read_bytes( mark & ~LAST_FRAGMENT );
            }
            XdrReader record{ bytes, packed_ids_ };
            const auto tag = record.read_uint();
            if( decode_record( tag, record ) )
            {
                check_smh3d( record.empty(), "Record ", tag,
                    " has unread bytes at its end" );
            }
            return tag != END_TAG;
        }

        /*!
         * @return false if the tag is unknown
         */
        bool decode_record( std::uint32_t tag, XdrReader& record )
        {
            switch( tag )
            {
                case ORIGIN_TAG:
                    origin_ = record.read_point();
                    return true;
                case POINTS_TAG:
                    read_points( record );
                    return true;
                case TRIANGLES_TAG:
                    read_triangles( record );
                    return true;
                case BLOCKS_TAG:
                    read_blocks( record );
                    return true;
                case BLOCKS_WITH_LINES_TAG:
                    read_blocks_with_lines( record );
                    return true;
                case SURFACES_TAG:
                    read_surfaces( record );
                    return true;
                case SURFACES_WITH_LINES_TAG:
                    record.skip_ids( 3 * read_surfaces( record ) );
                    return true;
                case MARKERS_TAG:
                    read_markers( record );
                    return true;
                case LINES_TAG:
                    read_lines( record );
                    return true;
                case CORNERS_TAG:
                    read_corners( record );
                    return true;
                case GEOLOGY_TAG:
                    read_geology( record );
                    return true;
                case END_TAG:
                    return true;
                default:
                    return false;
            }
        }

        void read_points( XdrReader& record )
        {
            const auto nb_points = record.read_nb_items( POINT_SIZE );
            supermesh_.points.reserve( supermesh_.points.size() + nb_points );
            for( const auto point_id : geode::Range{ nb_points } )
            {
                geode_unused( point_id );
                record.read_id();
                supermesh_.points.push_back( record.read_point() );
            }
        }

        void read_triangles( XdrReader& record )
        {
            const auto nb_triangles = record.read_nb_items( 3 * UINT_SIZE );
            supermesh_.triangles.reserve(
                supermesh_.triangles.size() + nb_triangles );
            for( const auto triangle_id : geode::Range{ nb_triangles } )
            {
                geode_unused( triangle_id );
                record.read_id();
                auto& triangle = supermesh_.triangles.emplace_back();
                for( auto& vertex : triangle )
                {
                    vertex = record.read_uint();
                }
            }
        }

        /*!
         * @return the number of surfaces of the record
         */
        geode::index_t read_surfaces( XdrReader& record )
        {
            const auto nb_surfaces = record.read_nb_items( 3 * UINT_SIZE );
            for( const auto surface_id : geode::Range{ nb_surfaces } )
            {
                geode_unused( surface_id );
                auto& surface = supermesh_.surfaces.emplace_back();
                surface.id = record.read_id();
                surface.name = record.read_string();
                surface.triangles = record.read_indices();
                record.skip_properties();
            }
            return nb_surfaces;
        }

        void read_lines( XdrReader& record )
        {
            const auto nb_lines = record.read_nb_items( 4 * UINT_SIZE );
            for( const auto line_id : geode::Range{ nb_lines } )
            {
                geode_unused( line_id );
                record.read_id();
                auto& line = supermesh_.lines.emplace_back();
                line.name = record.read_string();
                line.vertices = record.read_indices();
                record.skip_properties();
                record.skip_ids( 1 );
            }
        }

        void read_corners( XdrReader& record )
        {
            const auto nb_corners = record.read_nb_items( 3 * UINT_SIZE );
            for( const auto corner_id : geode::Range{ nb_corners } )
            {
                geode_unused( corner_id );
                record.read_id();
                auto& corner = supermesh_.corners.emplace_back();
                corner.name = record.read_string();
                corner.vertex = record.read_uint();
                record.skip_properties();
            }
        }

        void read_markers( XdrReader& record )
        {
            const auto nb_markers = record.read_nb_items( 3 * UINT_SIZE );
            for( const auto marker_id : geode::Range{ nb_markers } )
            {
                geode_unused( marker_id );
                const auto marker = record.read_id();
                const auto name = record.read_string();
                const auto is_new =
                    supermesh_.markers
                        .try_emplace( marker, record.read_points() )
                        .second;
                check_smh3d( is_new, "Several markers with the id (",
                    marker.type, ", ", marker.number, "), see ", name );
                record.skip_properties();
            }
        }

        void read_blocks( XdrReader& record )
        {
            const auto nb_blocks = record.read_nb_items( 8 * UINT_SIZE );
            for( const auto block_id : geode::Range{ nb_blocks } )
            {
                geode_unused( block_id );
                auto& block = supermesh_.blocks.emplace_back();
                block.id = record.read_id();
                block.name = record.read_string();
                record.skip_properties();
                block.surfaces = record.read_ids();
                record.skip_ids( 4 );
                block.markers = record.read_ids();
            }
        }

        void read_blocks_with_lines( XdrReader& record )
        {
            const auto first_block = supermesh_.blocks.size();
            const auto nb_blocks = record.read_nb_items( 8 * UINT_SIZE );
            for( const auto block_id : geode::Range{ nb_blocks } )
            {
                geode_unused( block_id );
                auto& block = supermesh_.blocks.emplace_back();
                block.id = record.read_id();
                block.name = record.read_string();
                record.skip_ids( 5 );
                record.skip_properties();
                record.skip_ids( 1 );
            }
            for( const auto block_id : geode::Range{ nb_blocks } )
            {
                auto& block = supermesh_.blocks[first_block + block_id];
                block.surfaces = record.read_ids();
                record.skip_ids( 3 );
                block.markers = record.read_ids();
            }
        }

        void read_groups( XdrReader& record,
            geode::index_t nb_trailing_lists,
            std::vector< geode::internal::SupermeshGroup >& groups )
        {
            const auto nb_groups = record.read_nb_items( 3 * UINT_SIZE );
            for( const auto group_id : geode::Range{ nb_groups } )
            {
                geode_unused( group_id );
                record.read_id();
                auto& group = groups.emplace_back();
                group.name = record.read_string();
                group.items = record.read_ids();
                record.skip_properties();
                record.skip_ids( nb_trailing_lists );
            }
        }

        void read_geology( XdrReader& record )
        {
            read_groups( record, 0, supermesh_.units );
            read_groups( record, 1, supermesh_.interfaces );
            read_groups( record, 0, supermesh_.fault_blocks );
            read_groups( record, 0, supermesh_.faults );
            read_groups( record, 0, supermesh_.boundaries );
        }

        void check_vertex( geode::index_t vertex, std::string_view user ) const
        {
            check_smh3d( vertex < supermesh_.points.size(), "Wrong vertex ",
                vertex, " in a ", user, ": the file has ",
                supermesh_.points.size(), " points" );
        }

        void check_vertices() const
        {
            for( const auto& triangle : supermesh_.triangles )
            {
                for( const auto vertex : triangle )
                {
                    check_vertex( vertex, "triangle" );
                }
            }
            for( const auto& line : supermesh_.lines )
            {
                for( const auto vertex : line.vertices )
                {
                    check_vertex( vertex, "line" );
                }
            }
            for( const auto& corner : supermesh_.corners )
            {
                check_vertex( corner.vertex, "point" );
            }
        }

        void check_surfaces() const
        {
            std::vector< bool > in_surface(
                supermesh_.triangles.size(), false );
            for( const auto& surface : supermesh_.surfaces )
            {
                for( const auto triangle : surface.triangles )
                {
                    check_smh3d( triangle < in_surface.size(),
                        "Wrong triangle ", triangle, " in surface ",
                        surface.name, ": the file has ", in_surface.size(),
                        " triangles" );
                    check_smh3d( !in_surface[triangle], "Triangle ", triangle,
                        " is in several surfaces" );
                    in_surface[triangle] = true;
                }
            }
            for( const auto triangle : geode::Indices{ in_surface } )
            {
                check_smh3d( in_surface[triangle], "Triangle ", triangle,
                    " is in no surface" );
            }
        }

        void add_origin( geode::Point3D& point ) const
        {
            point += origin_;
            for( const auto axis : geode::LRange{ 3 } )
            {
                check_smh3d( std::isfinite( point.value( axis ) ),
                    "Invalid coordinate" );
            }
        }

        void add_origin()
        {
            for( auto& point : supermesh_.points )
            {
                add_origin( point );
            }
            for( auto& marker : supermesh_.markers )
            {
                for( auto& point : marker.second )
                {
                    add_origin( point );
                }
            }
        }

    private:
        std::string content_;
        bool packed_ids_{ false };
        geode::Point3D origin_;
        geode::internal::Supermesh supermesh_;
    };
} // namespace

namespace geode::internal
{
    bool is_smh3d( std::string_view filename )
    {
        std::ifstream file{ to_string( filename ), std::ios::binary };
        std::string start( SMH3D_HEADER.size(), '\0' );
        file.read(
            start.data(), static_cast< std::streamsize >( start.size() ) );
        return file.good() && start == SMH3D_HEADER;
    }

    Supermesh read_smh3d( std::string_view filename )
    {
        return SMH3DReaderImpl{ filename }.read();
    }
} // namespace geode::internal
