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

#include <array>
#include <cstddef>
#include <tuple>
#include <utility>
#include <vector>

#include <absl/algorithm/container.h>
#include <absl/container/btree_set.h>
#include <absl/container/inlined_vector.h>
#include <absl/types/span.h>

#include <geode/basic/algorithm.hpp>
#include <geode/basic/logger.hpp>
#include <geode/basic/range.hpp>

#include <geode/geosciences_io/model/internal/smh3d_helpers.hpp>
#include <geode/geosciences_io/model/internal/smh3d_reader.hpp>

namespace
{
    using Triangle = std::array< geode::index_t, 3 >;
    using Edge = geode::internal::SMH3DEdge;
    using geode::internal::smh3d_sorted_edge;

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
            const TriangleEdges edges{ topology_.triangles };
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

    private:
        const geode::internal::Supermesh& supermesh_;
        geode::internal::SupermeshTopology topology_;
        // Edges of the supermesh lines
        absl::btree_set< Edge > line_edges_;
        // Surface and patch of each triangle of the topology
        std::vector< geode::index_t > surfaces_;
        std::vector< geode::index_t > patch_of_;
        // For each edge of the triangles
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
