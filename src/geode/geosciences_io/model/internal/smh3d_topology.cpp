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

#include <geode/geosciences_io/model/internal/smh3d_topology.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <iterator>
#include <optional>
#include <tuple>
#include <utility>
#include <vector>

#include <absl/algorithm/container.h>
#include <absl/container/btree_set.h>
#include <absl/container/flat_hash_map.h>
#include <absl/container/flat_hash_set.h>
#include <absl/container/inlined_vector.h>
#include <absl/types/span.h>

#include <geode/basic/algorithm.hpp>
#include <geode/basic/logger.hpp>
#include <geode/basic/range.hpp>

#include <geode/geometry/aabb.hpp>
#include <geode/geometry/basic_objects/segment.hpp>
#include <geode/geometry/basic_objects/triangle.hpp>
#include <geode/geometry/bounding_box.hpp>
#include <geode/geometry/distance.hpp>
#include <geode/geometry/point.hpp>
#include <geode/geometry/vector.hpp>

#include <geode/geosciences_io/model/internal/smh3d_helpers.hpp>
#include <geode/geosciences_io/model/internal/smh3d_reader.hpp>

namespace
{
    using Triangle = std::array< geode::index_t, 3 >;
    using Edge = geode::internal::SMH3DEdge;
    using geode::internal::smh3d_sorted_edge;

    // Maximum distance from a vertex to an edge or triangle in contact,
    // relative to the length of the edge or of the longest edge of the
    // triangle. Around a common vertex or edge, it is relative to the distance
    // to it: this is the smallest angle between components which are not in
    // contact.
    constexpr double CONTACT_TOLERANCE{ 1e-6 };

    /*!
     * Unique edges of triangles, sorted by vertices. The edge i of a triangle
     * links its vertices i and i+1.
     */
    class TriangleEdges
    {
    public:
        explicit TriangleEdges( absl::Span< const Triangle > triangles )
            : triangle_edges_( triangles.size() )
        {
            struct TriangleSide
            {
                Edge vertices;
                geode::index_t triangle;
                geode::local_index_t side;
            };
            std::vector< TriangleSide > sides;
            sides.reserve( 3 * triangles.size() );
            for( const auto triangle : geode::Indices{ triangles } )
            {
                const auto& vertices = triangles[triangle];
                for( const auto side : geode::LRange{ 3 } )
                {
                    sides.push_back( { smh3d_sorted_edge( vertices.at( side ),
                                           vertices.at( ( side + 1 ) % 3 ) ),
                        triangle, side } );
                }
            }
            absl::c_sort( sides, []( const auto& lhs, const auto& rhs ) {
                return std::tie( lhs.vertices, lhs.triangle )
                       < std::tie( rhs.vertices, rhs.triangle );
            } );
            triangles_.reserve( sides.size() );
            for( const auto& side : sides )
            {
                if( vertices_.empty() || vertices_.back() != side.vertices )
                {
                    vertices_.push_back( side.vertices );
                    begins_.push_back( triangles_.size() );
                }
                triangles_.push_back( side.triangle );
                triangle_edges_[side.triangle].at( side.side ) =
                    static_cast< geode::index_t >( vertices_.size() - 1 );
            }
            begins_.push_back( triangles_.size() );
        }

        [[nodiscard]] geode::index_t nb_edges() const
        {
            return static_cast< geode::index_t >( vertices_.size() );
        }

        [[nodiscard]] const Edge& vertices( geode::index_t edge ) const
        {
            return vertices_[edge];
        }

        [[nodiscard]] absl::Span< const geode::index_t > triangles(
            geode::index_t edge ) const
        {
            return absl::MakeConstSpan( triangles_ )
                .subspan( begins_[edge], begins_[edge + 1] - begins_[edge] );
        }

        [[nodiscard]] const std::array< geode::index_t, 3 >& triangle_edges(
            geode::index_t triangle ) const
        {
            return triangle_edges_[triangle];
        }

        [[nodiscard]] bool exists( const Edge& vertices ) const
        {
            return absl::c_binary_search( vertices_, vertices );
        }

        /*!
         * @return The other triangle of an edge with two triangles
         */
        [[nodiscard]] geode::index_t opposite_triangle(
            geode::index_t edge, geode::index_t triangle ) const
        {
            const auto both = triangles( edge );
            return both[0] == triangle ? both[1] : both[0];
        }

    private:
        std::vector< Edge > vertices_;
        // Position in triangles_ of the first triangle of each edge
        std::vector< std::size_t > begins_;
        std::vector< geode::index_t > triangles_;
        std::vector< std::array< geode::index_t, 3 > > triangle_edges_;
    };

    /*!
     * @return The relative position of the vertex on the edge, if it is
     * strictly inside
     */
    [[nodiscard]] std::optional< double > position_on_edge(
        const geode::Point3D& begin,
        const geode::Point3D& end,
        const geode::Point3D& vertex )
    {
        const geode::Vector3D edge{ begin, end };
        const geode::Vector3D to_vertex{ begin, vertex };
        const auto length2 = edge.length2();
        if( length2 <= 0 )
        {
            return std::nullopt;
        }
        const auto position = to_vertex.dot( edge ) / length2;
        const auto distance = ( to_vertex - edge * position ).length();
        if( position <= 0 || position >= 1
            || distance > CONTACT_TOLERANCE * edge.length() )
        {
            return std::nullopt;
        }
        return position;
    }

    /*!
     * Finds the border edges, i.e. with a single triangle, along which other
     * border edges are linked end to end.
     */
    class HangingNodes
    {
    public:
        HangingNodes( const std::vector< geode::Point3D >& points,
            const TriangleEdges& edges )
            : points_( points )
        {
            for( const auto edge : geode::Range{ edges.nb_edges() } )
            {
                if( edges.triangles( edge ).size() == 1 )
                {
                    const auto& [vertex0, vertex1] = edges.vertices( edge );
                    border_neighbours_[vertex0].push_back( vertex1 );
                    border_neighbours_[vertex1].push_back( vertex0 );
                }
            }
        }

        /*!
         * @return The single chain of border edges linking the first vertex of
         * the edge to its second one, through all the vertices reached along
         * the edge. Empty if there is no such chain.
         */
        [[nodiscard]] std::vector< geode::index_t > chain_along(
            const Edge& edge ) const
        {
            const auto nodes = nodes_along( edge );
            if( nodes.size() == 2 )
            {
                return {};
            }
            std::vector< geode::index_t > chain{ edge[0] };
            for( std::size_t node = 1; node < nodes.size(); node++ )
            {
                const auto& [previous_position, previous] = nodes[node - 1];
                const auto& [position, vertex] = nodes[node];
                if( position <= previous_position
                    || !absl::c_linear_search(
                        border_neighbours_.at( previous ), vertex ) )
                {
                    return {};
                }
                chain.push_back( vertex );
            }
            return chain;
        }

    private:
        using Node = std::pair< double, geode::index_t >;

        /*!
         * @return The ends of the edge, and the vertices strictly inside it
         * reached from the first end by going forward on border edges, with
         * their relative position on the edge. They are sorted by position.
         */
        [[nodiscard]] std::vector< Node > nodes_along( const Edge& edge ) const
        {
            const auto& [begin, end] = edge;
            std::vector< Node > nodes{ { 0., begin } };
            absl::flat_hash_set< geode::index_t > visited{ begin, end };
            for( std::size_t node = 0; node < nodes.size(); node++ )
            {
                const auto [current_position, current] = nodes[node];
                for( const auto next : border_neighbours_.at( current ) )
                {
                    if( visited.contains( next ) )
                    {
                        continue;
                    }
                    const auto position = position_on_edge(
                        points_[begin], points_[end], points_[next] );
                    if( position && position.value() > current_position )
                    {
                        visited.insert( next );
                        nodes.emplace_back( position.value(), next );
                    }
                }
            }
            nodes.emplace_back( 1., end );
            absl::c_sort( nodes );
            return nodes;
        }

    private:
        const std::vector< geode::Point3D >& points_;
        absl::flat_hash_map< geode::index_t,
            absl::InlinedVector< geode::index_t, 2 > >
            border_neighbours_;
    };

    /*!
     * Distances between vertices, edges and triangles, ignoring the vertices
     * they share
     */
    class TriangleContacts
    {
    public:
        TriangleContacts( const std::vector< geode::Point3D >& points,
            absl::Span< const Triangle > triangles )
            : points_( points ), triangles_( triangles )
        {
        }

        [[nodiscard]] const geode::Point3D& point( geode::index_t vertex ) const
        {
            return points_[vertex];
        }

        [[nodiscard]] absl::Span< const Triangle > triangles() const
        {
            return triangles_;
        }

        [[nodiscard]] geode::Triangle3D geometry(
            const Triangle& vertices ) const
        {
            return { points_[vertices[0]], points_[vertices[1]],
                points_[vertices[2]] };
        }

        [[nodiscard]] geode::AABBTree3D triangle_tree() const
        {
            std::vector< geode::BoundingBox3D > boxes;
            boxes.reserve( triangles_.size() );
            for( const auto& triangle : triangles_ )
            {
                boxes.push_back( contact_box( triangle ) );
            }
            return geode::AABBTree3D{ boxes };
        }

        /*!
         * @return false if the vertex is one of the triangle
         */
        [[nodiscard]] bool is_vertex_on_triangle(
            geode::index_t vertex, const Triangle& triangle ) const
        {
            if( absl::c_linear_search( triangle, vertex ) )
            {
                return false;
            }
            const auto distance = std::get< 0 >( geode::point_triangle_distance(
                points_[vertex], geometry( triangle ) ) );
            return distance <= CONTACT_TOLERANCE * longest_edge( triangle );
        }

        /*!
         * @return true if the edge, which is not one of the triangle, crosses
         * or touches it elsewhere than at their common vertex
         */
        [[nodiscard]] bool is_edge_on_triangle(
            const Edge& edge, const Triangle& triangle ) const
        {
            const auto common = common_vertices( edge, triangle );
            if( common.size() > 1 )
            {
                return false;
            }
            if( common.empty() )
            {
                const auto distance =
                    std::get< 0 >( geode::segment_triangle_distance(
                        geometry( edge ), geometry( triangle ) ) );
                return distance <= CONTACT_TOLERANCE
                                       * std::min( longest_edge( edge ),
                                           longest_edge( triangle ) );
            }
            // Out of the common vertex, the end of the edge is on the triangle
            // or the edge crosses the opposite side of the triangle
            const auto vertex = common.front();
            const auto end = edge[0] == vertex ? edge[1] : edge[0];
            const auto end_distance =
                std::get< 0 >( geode::point_triangle_distance(
                    points_[end], geometry( triangle ) ) );
            if( is_contact_away_from_vertex(
                    vertex, edge, points_[end], end_distance ) )
            {
                return true;
            }
            const auto side = opposite_edge( triangle, vertex );
            const auto [distance, on_side, on_edge] =
                geode::segment_segment_distance(
                    geometry( side ), geometry( edge ) );
            geode_unused( on_edge );
            return is_contact_away_from_vertex(
                vertex, side, on_side, distance );
        }

        /*!
         * @return true if the triangles cross, touch or overlap each other
         * elsewhere than on their common vertices and edge
         */
        [[nodiscard]] bool are_triangles_in_contact(
            const Triangle& triangle0, const Triangle& triangle1 ) const
        {
            const auto common = common_vertices( triangle0, triangle1 );
            switch( common.size() )
            {
                case 0: {
                    const auto distance =
                        std::get< 0 >( geode::triangle_triangle_distance(
                            geometry( triangle0 ), geometry( triangle1 ) ) );
                    return distance
                           <= CONTACT_TOLERANCE
                                  * std::min( longest_edge( triangle0 ),
                                      longest_edge( triangle1 ) );
                }
                case 1:
                    // The intersection of the triangles starts from the vertex
                    // and leaves one of them through its opposite edge
                    return is_opposite_edge_on_triangle(
                               common.front(), triangle0, triangle1 )
                           || is_opposite_edge_on_triangle(
                               common.front(), triangle1, triangle0 );
                case 2:
                    return are_overlapping_around_edge(
                        { common[0], common[1] }, triangle0, triangle1 );
                default:
                    return true;
            }
        }

        template < std::size_t nb_vertices >
        [[nodiscard]] double longest_edge(
            const std::array< geode::index_t, nb_vertices >& vertices ) const
        {
            double result{ 0 };
            auto previous = vertices.back();
            for( const auto vertex : vertices )
            {
                result = std::max(
                    result, geode::point_point_distance(
                                points_[previous], points_[vertex] ) );
                previous = vertex;
            }
            return result;
        }

        /*!
         * @return The box of an edge or triangle, with all the points in
         * contact with it
         */
        template < std::size_t nb_vertices >
        [[nodiscard]] geode::BoundingBox3D contact_box(
            const std::array< geode::index_t, nb_vertices >& vertices ) const
        {
            geode::BoundingBox3D box;
            for( const auto vertex : vertices )
            {
                box.add_point( points_[vertex] );
            }
            box.extends( CONTACT_TOLERANCE * longest_edge( vertices ) );
            return box;
        }

    private:
        template < std::size_t nb_vertices >
        [[nodiscard]] static absl::InlinedVector< geode::index_t, 3 >
            common_vertices(
                const std::array< geode::index_t, nb_vertices >& vertices,
                const Triangle& triangle )
        {
            absl::InlinedVector< geode::index_t, 3 > result;
            for( const auto vertex : vertices )
            {
                if( absl::c_linear_search( triangle, vertex ) )
                {
                    result.push_back( vertex );
                }
            }
            return result;
        }

        /*!
         * @return The first vertex of the triangle which is not in the edge
         */
        [[nodiscard]] static geode::index_t opposite_vertex(
            const Triangle& triangle, const Edge& edge )
        {
            return *absl::c_find_if( triangle, [&edge]( const auto vertex ) {
                return !absl::c_linear_search( edge, vertex );
            } );
        }

        [[nodiscard]] static Edge opposite_edge(
            const Triangle& triangle, geode::index_t vertex )
        {
            if( triangle[0] == vertex )
            {
                return { triangle[1], triangle[2] };
            }
            return { triangle[0],
                triangle[1] == vertex ? triangle[2] : triangle[1] };
        }

        [[nodiscard]] geode::Segment3D geometry( const Edge& edge ) const
        {
            return { points_[edge[0]], points_[edge[1]] };
        }

        /*!
         * Components with a common vertex are always close to each other around
         * it, even if they only meet there: what matters is the angle.
         * @param[in] contact Closest point of the edge to the other component
         */
        [[nodiscard]] bool is_contact_away_from_vertex( geode::index_t vertex,
            const Edge& edge,
            const geode::Point3D& contact,
            double distance ) const
        {
            const auto offset =
                geode::point_point_distance( points_[vertex], contact );
            return offset > CONTACT_TOLERANCE * longest_edge( edge )
                   && distance <= CONTACT_TOLERANCE * offset;
        }

        [[nodiscard]] bool is_opposite_edge_on_triangle( geode::index_t vertex,
            const Triangle& triangle,
            const Triangle& other_triangle ) const
        {
            const auto edge = opposite_edge( triangle, vertex );
            const auto [distance, on_edge, on_triangle] =
                geode::segment_triangle_distance(
                    geometry( edge ), geometry( other_triangle ) );
            geode_unused( on_triangle );
            return is_contact_away_from_vertex(
                vertex, edge, on_edge, distance );
        }

        /*!
         * @return true if the triangles are coplanar and on the same side of
         * their common edge
         */
        [[nodiscard]] bool are_overlapping_around_edge( const Edge& edge,
            const Triangle& triangle0,
            const Triangle& triangle1 ) const
        {
            const auto height0 =
                height( edge, opposite_vertex( triangle0, edge ) );
            const auto height1 =
                height( edge, opposite_vertex( triangle1, edge ) );
            if( height0.length()
                    <= CONTACT_TOLERANCE * longest_edge( triangle0 )
                || height1.length()
                       <= CONTACT_TOLERANCE * longest_edge( triangle1 ) )
            {
                // A flat triangle has no side
                return false;
            }
            return height0.dot( height1 ) > 0
                   && height0.cross( height1 ).length()
                          <= CONTACT_TOLERANCE * height0.length()
                                 * height1.length();
        }

        /*!
         * @return The vector from the line of the edge to the vertex,
         * orthogonal to the edge. It is null if the edge is a point.
         */
        [[nodiscard]] geode::Vector3D height(
            const Edge& edge, geode::index_t vertex ) const
        {
            const geode::Vector3D direction{ points_[edge[0]],
                points_[edge[1]] };
            const geode::Vector3D to_vertex{ points_[edge[0]],
                points_[vertex] };
            const auto length2 = direction.length2();
            if( length2 <= 0 )
            {
                return {};
            }
            return to_vertex
                   - direction * ( to_vertex.dot( direction ) / length2 );
        }

    private:
        const std::vector< geode::Point3D >& points_;
        absl::Span< const Triangle > triangles_;
    };

    /*!
     * Finds the vertices strictly inside a border edge, i.e. with a single
     * triangle, or inside an edge used to split triangles, and the vertices of
     * border edges on a triangle, without being connected to them. Also finds
     * the pairs of triangles which cross, touch or overlap each other
     * elsewhere than on their common vertices and edge.
     */
    class NonConformingContacts
    {
    public:
        NonConformingContacts( const std::vector< geode::Point3D >& points,
            absl::Span< const Triangle > triangles,
            const TriangleEdges& edges,
            absl::Span< const Edge > split_edges )
            : contacts_( points, triangles ),
              in_contact_( points.size(), false )
        {
            for( const auto edge : geode::Range{ edges.nb_edges() } )
            {
                if( edges.triangles( edge ).size() == 1 )
                {
                    border_edges_.push_back( edges.vertices( edge ) );
                }
            }
            std::vector< Edge > tested_edges{ split_edges.begin(),
                split_edges.end() };
            tested_edges.insert( tested_edges.end(), border_edges_.begin(),
                border_edges_.end() );
            if( !tested_edges.empty() )
            {
                find_vertices_inside_edges( tested_edges );
            }
            if( !border_edges_.empty() )
            {
                find_border_vertices_on_triangles();
            }
            find_intersecting_triangles();
        }

        /*!
         * @return the number of vertices in contact
         */
        [[nodiscard]] geode::index_t nb_vertices() const
        {
            return static_cast< geode::index_t >(
                absl::c_count( in_contact_, true ) );
        }

        [[nodiscard]] geode::index_t nb_triangle_pairs() const
        {
            return nb_triangle_pairs_;
        }

    private:
        void find_vertices_inside_edges( absl::Span< const Edge > edges )
        {
            std::vector< geode::BoundingBox3D > boxes;
            boxes.reserve( edges.size() );
            for( const auto& edge : edges )
            {
                boxes.push_back( contacts_.contact_box( edge ) );
            }
            const geode::AABBTree3D tree{ boxes };
            for( const auto vertex : unique_vertices( contacts_.triangles() ) )
            {
                const auto& point = contacts_.point( vertex );
                in_contact_[vertex] = absl::c_any_of(
                    tree.containing_boxes( point ), [&]( const auto edge ) {
                        const auto& [begin, end] = edges[edge];
                        return vertex != begin && vertex != end
                               && position_on_edge( contacts_.point( begin ),
                                   contacts_.point( end ), point );
                    } );
            }
        }

        void find_border_vertices_on_triangles()
        {
            const auto tree = contacts_.triangle_tree();
            for( const auto vertex :
                unique_vertices( absl::MakeConstSpan( border_edges_ ) ) )
            {
                if( !in_contact_[vertex] )
                {
                    in_contact_[vertex] = absl::c_any_of(
                        tree.containing_boxes( contacts_.point( vertex ) ),
                        [this, vertex]( const auto triangle ) {
                            return contacts_.is_vertex_on_triangle(
                                vertex, contacts_.triangles()[triangle] );
                        } );
                }
            }
        }

        void find_intersecting_triangles()
        {
            if( contacts_.triangles().empty() )
            {
                return;
            }
            const auto tree = contacts_.triangle_tree();
            // Called by several threads
            const auto pairs = tree.compute_self_element_bbox_intersections(
                [this]( const auto triangle0, const auto triangle1 ) {
                    return triangle0 != triangle1
                           && contacts_.are_triangles_in_contact(
                               contacts_.triangles()[triangle0],
                               contacts_.triangles()[triangle1] );
                } );
            nb_triangle_pairs_ = static_cast< geode::index_t >( pairs.size() );
        }

        /*!
         * Sorted vertices of edges or triangles
         */
        template < std::size_t nb_vertices >
        [[nodiscard]] static std::vector< geode::index_t > unique_vertices(
            absl::Span< const std::array< geode::index_t, nb_vertices > >
                items )
        {
            std::vector< geode::index_t > result;
            result.reserve( nb_vertices * items.size() );
            for( const auto& vertices : items )
            {
                result.insert( result.end(), vertices.begin(), vertices.end() );
            }
            geode::sort_unique( result );
            return result;
        }

    private:
        const TriangleContacts contacts_;
        std::vector< Edge > border_edges_;
        std::vector< bool > in_contact_;
        geode::index_t nb_triangle_pairs_{ 0 };
    };

    class SMH3DTopologyImpl
    {
    public:
        explicit SMH3DTopologyImpl(
            const geode::internal::Supermesh& supermesh )
            : supermesh_( supermesh )
        {
            for( const auto& line : supermesh.lines )
            {
                for( std::size_t end = 1; end < line.vertices.size(); end++ )
                {
                    if( line.vertices[end - 1] != line.vertices[end] )
                    {
                        line_edges_.insert( smh3d_sorted_edge(
                            line.vertices[end - 1], line.vertices[end] ) );
                    }
                }
            }
        }

        [[nodiscard]] geode::internal::SupermeshTopology compute()
        {
            copy_triangles();
            const auto edges = split_hanging_nodes();
            find_nonconforming_contacts( edges );
            find_curve_edges( edges );
            compute_patches( edges );
            compute_curve_edges( edges );
            find_corners( edges );
            compute_curves();
            for( const auto vertex : geode::Indices{ is_corner_ } )
            {
                if( is_corner_[vertex] )
                {
                    topology_.corners.push_back( vertex );
                }
            }
            find_free_contacts();
            return std::move( topology_ );
        }

    private:
        struct CurveEdge
        {
            Edge vertices{ geode::NO_ID, geode::NO_ID };
            std::vector< geode::index_t > patches;
        };

        void copy_triangles()
        {
            std::vector< geode::index_t > surfaces(
                supermesh_.triangles.size(), geode::NO_ID );
            for( const auto surface : geode::Indices{ supermesh_.surfaces } )
            {
                for( const auto triangle :
                    supermesh_.surfaces[surface].triangles )
                {
                    surfaces[triangle] = surface;
                }
            }
            topology_.triangles.reserve( surfaces.size() );
            surfaces_.reserve( surfaces.size() );
            for( const auto triangle : geode::Indices{ surfaces } )
            {
                const auto& [vertex0, vertex1, vertex2] =
                    supermesh_.triangles[triangle];
                if( vertex0 == vertex1 || vertex1 == vertex2
                    || vertex2 == vertex0 )
                {
                    continue;
                }
                topology_.triangles.push_back( supermesh_.triangles[triangle] );
                surfaces_.push_back( surfaces[triangle] );
            }
            const auto nb_dropped =
                surfaces.size() - topology_.triangles.size();
            if( nb_dropped != 0 )
            {
                topology_.altered = true;
                geode::Logger::warning( "[SMH3DInput] Dropped ", nb_dropped,
                    " degenerated triangles, using a vertex twice" );
            }
        }

        /*!
         * @return The edges of the final triangles
         */
        [[nodiscard]] TriangleEdges split_hanging_nodes()
        {
            TriangleEdges edges{ topology_.triangles };
            // An edge is repaired if the vertices found along it make a single
            // chain of border edges. One pass is enough for these ones, even if
            // they are nested in each other: splitting only creates edges with
            // several triangles, so no other chain can appear. In the other
            // cases, the vertices left inside a border edge or an edge of a
            // chain are found later by the detection of non-conforming
            // contacts. The tolerance is relative to each edge: a vertex may be
            // on a long edge without being on a shorter one along the same
            // line.
            const auto nb_hanging_nodes = split_triangles( edges );
            if( nb_hanging_nodes != 0 )
            {
                topology_.altered = true;
                geode::Logger::warning( "[SMH3DInput] Split triangles at ",
                    nb_hanging_nodes,
                    " hanging nodes, on the edge of a triangle without being "
                    "one of its vertices" );
                edges = TriangleEdges{ topology_.triangles };
            }
            return edges;
        }

        void find_nonconforming_contacts( const TriangleEdges& edges )
        {
            const NonConformingContacts contacts{ supermesh_.points,
                topology_.triangles, edges, chain_edges_ };
            const auto nb_contacts = contacts.nb_vertices();
            if( nb_contacts != 0 )
            {
                topology_.nonconforming = true;
                geode::Logger::warning( "[SMH3DInput] Found ", nb_contacts,
                    " non-conforming contacts, i.e. vertices on edges or "
                    "triangles without being connected to them" );
            }
            const auto nb_pairs = contacts.nb_triangle_pairs();
            if( nb_pairs != 0 )
            {
                topology_.nonconforming = true;
                geode::Logger::warning( "[SMH3DInput] Found ", nb_pairs,
                    " pairs of triangles crossing, touching or overlapping "
                    "each other elsewhere than on their common vertices" );
            }
        }

        /*!
         * Split each triangle along all its border edges with hanging nodes
         * @param[in] edges Edges of the triangles before any splitting
         * @return the number of hanging nodes added to the triangles
         */
        [[nodiscard]] geode::index_t split_triangles(
            const TriangleEdges& edges )
        {
            const HangingNodes hanging_nodes{ supermesh_.points, edges };
            const auto nb_triangles =
                static_cast< geode::index_t >( topology_.triangles.size() );
            geode::index_t nb_nodes{ 0 };
            for( const auto triangle : geode::Range{ nb_triangles } )
            {
                const auto vertices = topology_.triangles[triangle];
                // The triangle and the ones added by its splitting
                std::vector< geode::index_t > parts{ triangle };
                for( const auto side : geode::LRange{ 3 } )
                {
                    const auto edge =
                        edges.triangle_edges( triangle ).at( side );
                    if( edges.triangles( edge ).size() != 1 )
                    {
                        continue;
                    }
                    const auto begin = vertices.at( side );
                    const auto end = vertices.at( ( side + 1 ) % 3 );
                    const auto [part, apex] =
                        part_with_edge( parts, begin, end );
                    // The choice does not depend on the triangle orientation
                    auto chain =
                        hanging_nodes.chain_along( edges.vertices( edge ) );
                    // A flat triangle cannot be split at its own vertex
                    if( chain.empty() || absl::c_linear_search( chain, apex )
                        || position_on_edge( supermesh_.points[begin],
                            supermesh_.points[end],
                            supermesh_
                                .points[vertices.at( ( side + 2 ) % 3 )] ) )
                    {
                        continue;
                    }
                    replace_edge( edges.vertices( edge ), chain );
                    if( chain.front() != begin )
                    {
                        absl::c_reverse( chain );
                    }
                    split_triangle( part, chain, apex, parts );
                    nb_nodes +=
                        static_cast< geode::index_t >( chain.size() - 2 );
                }
            }
            return nb_nodes;
        }

        /*!
         * @return The triangle among the parts with the oriented edge, and its
         * vertex opposite to this edge
         */
        [[nodiscard]] std::pair< geode::index_t, geode::index_t >
            part_with_edge( absl::Span< const geode::index_t > parts,
                geode::index_t begin,
                geode::index_t end ) const
        {
            for( const auto part : parts )
            {
                const auto& vertices = topology_.triangles[part];
                for( const auto side : geode::LRange{ 3 } )
                {
                    if( vertices.at( side ) == begin
                        && vertices.at( ( side + 1 ) % 3 ) == end )
                    {
                        return { part, vertices.at( ( side + 2 ) % 3 ) };
                    }
                }
            }
            throw geode::OpenGeodeGeosciencesIOModelException{ nullptr,
                geode::OpenGeodeException::TYPE::internal, "[SMH3DInput] Edge ",
                begin, " - ", end,
                " not found in the parts of a split triangle" };
        }

        void split_triangle( geode::index_t triangle,
            absl::Span< const geode::index_t > chain,
            geode::index_t apex,
            std::vector< geode::index_t >& parts )
        {
            topology_.triangles[triangle] = { chain[0], chain[1], apex };
            for( std::size_t end = 2; end < chain.size(); end++ )
            {
                parts.push_back( static_cast< geode::index_t >(
                    topology_.triangles.size() ) );
                topology_.triangles.push_back(
                    { chain[end - 1], chain[end], apex } );
                surfaces_.push_back( surfaces_[triangle] );
            }
        }

        /*!
         * Keep the edges of the chain, and use them in the lines with the edge
         */
        void replace_edge(
            const Edge& edge, absl::Span< const geode::index_t > chain )
        {
            const auto on_line = line_edges_.erase( edge ) != 0;
            for( std::size_t end = 1; end < chain.size(); end++ )
            {
                const auto chain_edge =
                    smh3d_sorted_edge( chain[end - 1], chain[end] );
                chain_edges_.push_back( chain_edge );
                if( on_line )
                {
                    line_edges_.insert( chain_edge );
                }
            }
        }

        void find_curve_edges( const TriangleEdges& edges )
        {
            on_curve_.resize( edges.nb_edges() );
            for( const auto edge : geode::Range{ edges.nb_edges() } )
            {
                const auto triangles = edges.triangles( edge );
                on_curve_[edge] =
                    triangles.size() != 2
                    || surfaces_[triangles[0]] != surfaces_[triangles[1]]
                    || line_edges_.contains( edges.vertices( edge ) );
            }
        }

        void fill_patch( const TriangleEdges& edges,
            geode::index_t first_triangle,
            geode::index_t patch )
        {
            patch_of_[first_triangle] = patch;
            std::vector< geode::index_t > to_visit{ first_triangle };
            while( !to_visit.empty() )
            {
                const auto triangle = to_visit.back();
                to_visit.pop_back();
                for( const auto edge : edges.triangle_edges( triangle ) )
                {
                    if( on_curve_[edge] )
                    {
                        continue;
                    }
                    const auto next = edges.opposite_triangle( edge, triangle );
                    if( patch_of_[next] == geode::NO_ID )
                    {
                        patch_of_[next] = patch;
                        to_visit.push_back( next );
                    }
                }
            }
        }

        void compute_patches( const TriangleEdges& edges )
        {
            patch_of_.resize( topology_.triangles.size(), geode::NO_ID );
            geode::index_t nb_patches{ 0 };
            for( const auto first : geode::Indices{ patch_of_ } )
            {
                if( patch_of_[first] != geode::NO_ID )
                {
                    continue;
                }
                fill_patch( edges, first, nb_patches );
                nb_patches++;
            }
            topology_.patches.resize( nb_patches );
            for( const auto triangle : geode::Indices{ patch_of_ } )
            {
                auto& patch = topology_.patches[patch_of_[triangle]];
                patch.surface = surfaces_[triangle];
                patch.triangles.push_back( triangle );
            }
        }

        void compute_curve_edges( const TriangleEdges& edges )
        {
            for( const auto edge : geode::Range{ edges.nb_edges() } )
            {
                if( !on_curve_[edge] )
                {
                    continue;
                }
                auto& curve_edge = curve_edges_.emplace_back();
                curve_edge.vertices = edges.vertices( edge );
                for( const auto triangle : edges.triangles( edge ) )
                {
                    curve_edge.patches.push_back( patch_of_[triangle] );
                }
                absl::c_sort( curve_edge.patches );
            }
            for( const auto& line_edge : line_edges_ )
            {
                if( !edges.exists( line_edge ) )
                {
                    curve_edges_.push_back( { line_edge, {} } );
                }
            }
            absl::c_sort( curve_edges_, []( const auto& lhs, const auto& rhs ) {
                return lhs.vertices < rhs.vertices;
            } );
            vertex_curve_edges_.resize( supermesh_.points.size() );
            for( const auto edge : geode::Indices{ curve_edges_ } )
            {
                for( const auto vertex : curve_edges_[edge].vertices )
                {
                    vertex_curve_edges_[vertex].push_back( edge );
                }
            }
        }

        void find_corners( const TriangleEdges& edges )
        {
            is_corner_.resize( supermesh_.points.size(), false );
            for( const auto& corner : supermesh_.corners )
            {
                is_corner_[corner.vertex] = true;
            }
            for( const auto vertex : geode::Indices{ vertex_curve_edges_ } )
            {
                const auto& around = vertex_curve_edges_[vertex];
                if( !around.empty()
                    && ( around.size() != 2
                         || curve_edges_[around[0]].patches
                                != curve_edges_[around[1]].patches ) )
                {
                    is_corner_[vertex] = true;
                }
            }
            find_corners_from_triangles( edges );
        }

        void find_corners_from_triangles( const TriangleEdges& edges )
        {
            struct VertexTriangles
            {
                geode::index_t first{ geode::NO_ID };
                geode::index_t number{ 0 };
            };
            std::vector< VertexTriangles > inside_patches(
                supermesh_.points.size() );
            for( const auto triangle : geode::Indices{ topology_.triangles } )
            {
                for( const auto vertex : topology_.triangles[triangle] )
                {
                    const auto& around = vertex_curve_edges_[vertex];
                    if( around.empty() )
                    {
                        inside_patches[vertex].first = triangle;
                        inside_patches[vertex].number++;
                    }
                    else if( !absl::c_binary_search(
                                 curve_edges_[around[0]].patches,
                                 patch_of_[triangle] ) )
                    {
                        // Another patch touches the curve at this vertex
                        is_corner_[vertex] = true;
                    }
                }
            }
            for( const auto vertex : geode::Indices{ inside_patches } )
            {
                const auto& [first, number] = inside_patches[vertex];
                if( number != 0 && !is_corner_[vertex]
                    && nb_triangles_around( edges, vertex, first ) != number )
                {
                    // Several patches, or several parts of one, only share
                    // this vertex
                    is_corner_[vertex] = true;
                }
            }
        }

        /*!
         * Turn around a vertex on no curve, whose edges all have two triangles
         * @return The number of triangles until the first one is reached again
         */
        [[nodiscard]] geode::index_t nb_triangles_around(
            const TriangleEdges& edges,
            geode::index_t vertex,
            geode::index_t first ) const
        {
            geode::index_t result{ 0 };
            auto triangle = first;
            auto previous_edge = geode::NO_ID;
            do
            {
                const auto side = static_cast< geode::local_index_t >(
                    absl::c_find( topology_.triangles[triangle], vertex )
                    - topology_.triangles[triangle].begin() );
                const auto& triangle_edges = edges.triangle_edges( triangle );
                const auto edge = triangle_edges.at( side ) == previous_edge
                                      ? triangle_edges.at( ( side + 2 ) % 3 )
                                      : triangle_edges.at( side );
                triangle = edges.opposite_triangle( edge, triangle );
                previous_edge = edge;
                result++;
            } while( triangle != first );
            return result;
        }

        void compute_curves()
        {
            std::vector< bool > visited( curve_edges_.size(), false );
            for( const auto vertex : geode::Indices{ vertex_curve_edges_ } )
            {
                if( !is_corner_[vertex] )
                {
                    continue;
                }
                for( const auto edge : vertex_curve_edges_[vertex] )
                {
                    if( !visited[edge] )
                    {
                        add_curve( vertex, edge, visited );
                    }
                }
            }
            for( const auto edge : geode::Indices{ curve_edges_ } )
            {
                if( !visited[edge] )
                {
                    // Closed curve without any corner
                    const auto vertex = curve_edges_[edge].vertices[0];
                    is_corner_[vertex] = true;
                    add_curve( vertex, edge, visited );
                }
            }
        }

        void add_curve( geode::index_t corner,
            geode::index_t first_edge,
            std::vector< bool >& visited )
        {
            auto& curve = topology_.curves.emplace_back();
            curve.patches = curve_edges_[first_edge].patches;
            curve.vertices.push_back( corner );
            auto edge = first_edge;
            while( true )
            {
                visited[edge] = true;
                const auto& [vertex0, vertex1] = curve_edges_[edge].vertices;
                const auto vertex =
                    vertex0 == curve.vertices.back() ? vertex1 : vertex0;
                curve.vertices.push_back( vertex );
                if( is_corner_[vertex] )
                {
                    return;
                }
                const auto& around = vertex_curve_edges_[vertex];
                edge = around[0] == edge ? around[1] : around[0];
            }
        }

        /*!
         * Find the curves and corners on no triangle which are in contact with
         * a triangle elsewhere than at a common vertex
         */
        void find_free_contacts()
        {
            std::vector< geode::index_t > curves;
            for( const auto curve : geode::Indices{ topology_.curves } )
            {
                if( topology_.curves[curve].patches.empty() )
                {
                    curves.push_back( curve );
                }
            }
            const auto corners = isolated_corners();
            if( topology_.triangles.empty()
                || ( curves.empty() && corners.empty() ) )
            {
                return;
            }
            const TriangleContacts contacts{ supermesh_.points,
                topology_.triangles };
            const auto tree = contacts.triangle_tree();
            const auto nb_curves =
                absl::c_count_if( curves, [&]( const auto curve ) {
                    return is_curve_on_triangles(
                        topology_.curves[curve], contacts, tree );
                } );
            const auto nb_corners =
                absl::c_count_if( corners, [&]( const auto corner ) {
                    return absl::c_any_of(
                        tree.containing_boxes( supermesh_.points[corner] ),
                        [&]( const auto triangle ) {
                            return contacts.is_vertex_on_triangle(
                                corner, topology_.triangles[triangle] );
                        } );
                } );
            if( nb_curves != 0 || nb_corners != 0 )
            {
                topology_.nonconforming = true;
                geode::Logger::warning( "[SMH3DInput] Found ", nb_curves,
                    " lines and ", nb_corners,
                    " points without any surface, crossing or touching "
                    "triangles without being connected to them" );
            }
        }

        [[nodiscard]] bool is_curve_on_triangles(
            const geode::internal::SupermeshCurve& curve,
            const TriangleContacts& contacts,
            const geode::AABBTree3D& tree ) const
        {
            for( const auto end : geode::Range{ 1, curve.vertices.size() } )
            {
                const Edge edge{ curve.vertices[end - 1], curve.vertices[end] };
                auto in_contact{ false };
                auto test_triangle = [&]( const auto triangle ) {
                    in_contact = contacts.is_edge_on_triangle(
                        edge, topology_.triangles[triangle] );
                    return in_contact;
                };
                tree.compute_bbox_element_bbox_intersections(
                    contacts.contact_box( edge ), test_triangle );
                if( in_contact )
                {
                    return true;
                }
            }
            return false;
        }

        /*!
         * @return The corners on no curve and no triangle
         */
        [[nodiscard]] std::vector< geode::index_t > isolated_corners() const
        {
            std::vector< bool > on_triangle( supermesh_.points.size(), false );
            for( const auto& triangle : topology_.triangles )
            {
                for( const auto vertex : triangle )
                {
                    on_triangle[vertex] = true;
                }
            }
            std::vector< geode::index_t > result;
            absl::c_copy_if( topology_.corners, std::back_inserter( result ),
                [this, &on_triangle]( const auto corner ) {
                    return !on_triangle[corner]
                           && vertex_curve_edges_[corner].empty();
                } );
            return result;
        }

    private:
        const geode::internal::Supermesh& supermesh_;
        geode::internal::SupermeshTopology topology_;
        // Edges of the supermesh lines
        absl::btree_set< Edge > line_edges_;
        // Edges of the chains used to split triangles
        std::vector< Edge > chain_edges_;
        // Surface and patch of each final triangle
        std::vector< geode::index_t > surfaces_;
        std::vector< geode::index_t > patch_of_;
        // For each edge of the final triangles
        std::vector< bool > on_curve_;
        std::vector< CurveEdge > curve_edges_;
        // For each point of the supermesh
        std::vector< absl::InlinedVector< geode::index_t, 2 > >
            vertex_curve_edges_;
        std::vector< bool > is_corner_;
    };
} // namespace

namespace geode::internal
{
    SupermeshTopology compute_smh3d_topology( const Supermesh& supermesh )
    {
        return SMH3DTopologyImpl{ supermesh }.compute();
    }
} // namespace geode::internal
