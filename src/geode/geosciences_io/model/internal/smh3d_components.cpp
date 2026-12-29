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

#include <geode/geosciences_io/model/internal/smh3d_components.hpp>

#include <algorithm>
#include <array>
#include <iterator>
#include <tuple>
#include <utility>
#include <vector>

#include <absl/algorithm/container.h>
#include <absl/types/span.h>

#include <geode/basic/algorithm.hpp>
#include <geode/basic/range.hpp>

#include <geode/geometry/point.hpp>

#include <geode/mesh/builder/edged_curve_builder.hpp>
#include <geode/mesh/builder/point_set_builder.hpp>
#include <geode/mesh/builder/triangulated_surface_builder.hpp>
#include <geode/mesh/core/edged_curve.hpp>
#include <geode/mesh/core/mesh_factory.hpp>
#include <geode/mesh/core/point_set.hpp>
#include <geode/mesh/core/triangulated_surface.hpp>
#include <geode/mesh/helpers/repair_polygon_orientations.hpp>

#include <geode/model/mixin/core/corner.hpp>
#include <geode/model/mixin/core/line.hpp>
#include <geode/model/mixin/core/surface.hpp>

#include <geode/geosciences/explicit/representation/builder/structural_model_builder.hpp>
#include <geode/geosciences/explicit/representation/core/structural_model.hpp>

#include <geode/geosciences_io/model/internal/smh3d_helpers.hpp>
#include <geode/geosciences_io/model/internal/smh3d_reader.hpp>
#include <geode/geosciences_io/model/internal/smh3d_topology.hpp>

namespace
{
    using TriangleVertices = std::array< geode::index_t, 3 >;

    /*!
     * Creates the corners, lines and surfaces of the model
     */
    class ComponentsBuilder
    {
    public:
        ComponentsBuilder( const geode::internal::Supermesh& supermesh,
            const geode::internal::SupermeshTopology& topology,
            const geode::StructuralModel& model,
            geode::StructuralModelBuilder& builder,
            geode::internal::SMH3DDoubtLogger& doubts )
            : supermesh_( supermesh ),
              topology_( topology ),
              model_( model ),
              builder_( builder ),
              doubts_( doubts ),
              corner_ids_( supermesh.points.size(), geode::NO_ID )
        {
            for( const auto corner : geode::Indices{ topology.corners } )
            {
                corner_ids_[topology.corners[corner]] = corner;
            }
        }

        [[nodiscard]] geode::internal::SMH3DComponents build()
        {
            create_unique_vertices();
            add_corners();
            for( const auto& patch : topology_.patches )
            {
                add_surface( patch );
            }
            for( const auto& curve : topology_.curves )
            {
                add_line( curve );
            }
            add_corner_relations();
            return std::move( components_ );
        }

    private:
        using PatchIds = std::vector< geode::index_t >;

        /*!
         * Mesh of a patch, with one vertex per point and fan of triangles
         * around it
         */
        struct PatchMesh
        {
            std::vector< geode::index_t > points;
            std::vector< TriangleVertices > triangles;
        };

        void create_unique_vertices()
        {
            std::vector< bool > used( supermesh_.points.size(), false );
            for( const auto& triangle : topology_.triangles )
            {
                for( const auto vertex : triangle )
                {
                    used[vertex] = true;
                }
            }
            for( const auto& curve : topology_.curves )
            {
                for( const auto vertex : curve.vertices )
                {
                    used[vertex] = true;
                }
            }
            for( const auto corner : topology_.corners )
            {
                used[corner] = true;
            }
            unique_vertices_.resize( used.size(), geode::NO_ID );
            geode::index_t nb_unique_vertices{ 0 };
            for( const auto point : geode::Indices{ used } )
            {
                if( used[point] )
                {
                    unique_vertices_[point] = nb_unique_vertices++;
                }
            }
            builder_.create_unique_vertices( nb_unique_vertices );
        }

        void set_unique_vertices( const geode::ComponentID& component,
            absl::Span< const geode::index_t > points )
        {
            for( const auto vertex : geode::Indices{ points } )
            {
                builder_.set_unique_vertex(
                    { component, static_cast< geode::index_t >( vertex ) },
                    unique_vertices_[points[vertex]] );
            }
        }

        void add_corners()
        {
            for( const auto point : topology_.corners )
            {
                const auto& corner = model_.corner( builder_.add_corner() );
                builder_.corner_mesh_builder( corner )->create_point(
                    supermesh_.points[point] );
                set_unique_vertices( corner.component_id(), { point } );
                components_.corners.push_back( corner.id() );
            }
            for( const auto& [name, vertex] : supermesh_.corners )
            {
                if( !name.empty() )
                {
                    builder_.set_corner_name( corner_at( vertex ), name );
                }
            }
        }

        [[nodiscard]] const geode::Corner3D& corner_at(
            geode::index_t vertex ) const
        {
            return model_.corner( components_.corners[corner_ids_[vertex]] );
        }

        void add_line( const geode::internal::SupermeshCurve& curve )
        {
            const auto& line = model_.line( builder_.add_line() );
            components_.lines.push_back( line.id() );
            {
                const auto mesh_builder = builder_.line_mesh_builder( line );
                for( const auto point : curve.vertices )
                {
                    mesh_builder->create_point( supermesh_.points[point] );
                }
                for( const auto end : geode::Range{ 1, curve.vertices.size() } )
                {
                    mesh_builder->create_edge( end - 1, end );
                }
            }
            set_unique_vertices( line.component_id(), curve.vertices );
            builder_.add_corner_line_boundary_relationship(
                corner_at( curve.vertices.front() ), line );
            if( curve.vertices.front() != curve.vertices.back() )
            {
                builder_.add_corner_line_boundary_relationship(
                    corner_at( curve.vertices.back() ), line );
            }
            add_line_relations( line, curve.patches );
        }

        /*!
         * @param[in] patches Sorted, a patch on both sides of the line is there
         * several times
         */
        void add_line_relations( const geode::Line3D& line,
            absl::Span< const geode::index_t > patches )
        {
            for( const auto* patch = patches.begin(); patch != patches.end(); )
            {
                const auto* next =
                    std::upper_bound( patch, patches.end(), *patch );
                const auto& surface =
                    model_.surface( components_.surfaces[*patch] );
                if( next - patch == 1 )
                {
                    builder_.add_line_surface_boundary_relationship(
                        line, surface );
                }
                else
                {
                    builder_.add_line_surface_internal_relationship(
                        line, surface );
                }
                patch = next;
            }
        }

        void add_surface( const geode::internal::SupermeshPatch& patch )
        {
            const auto& surface = model_.surface(
                builder_.add_surface( geode::MeshFactory::default_impl(
                    geode::TriangulatedSurface3D::type_name_static() ) ) );
            components_.surfaces.push_back( surface.id() );
            const auto& name = supermesh_.surfaces[patch.surface].name;
            builder_.set_surface_name( surface, name );
            const auto mesh = patch_mesh( patch );
            const auto mesh_builder =
                builder_.surface_mesh_builder< geode::TriangulatedSurface3D >(
                    surface );
            for( const auto point : mesh.points )
            {
                mesh_builder->create_point( supermesh_.points[point] );
            }
            for( const auto& triangle : mesh.triangles )
            {
                mesh_builder->create_triangle( triangle );
            }
            mesh_builder->compute_polygon_adjacencies();
            set_unique_vertices( surface.component_id(), mesh.points );
            try
            {
                geode::repair_polygon_orientations< 3 >(
                    surface.mesh(), *mesh_builder );
            }
            catch( const geode::OpenGeodeException& exception )
            {
                doubts_.warn( exception.what() );
            }
            add_oriented_triangles( surface.mesh(), mesh.points );
        }

        [[nodiscard]] PatchMesh patch_mesh(
            const geode::internal::SupermeshPatch& patch ) const
        {
            // Vertex j of triangle i is the element 3*i+j
            auto fans = triangle_fans( patch );
            PatchMesh mesh;
            mesh.triangles.resize( patch.triangles.size() );
            std::vector< geode::index_t > fan_vertices(
                3 * patch.triangles.size() );
            for( const auto triangle : geode::Indices{ patch.triangles } )
            {
                const auto& points =
                    topology_.triangles[patch.triangles[triangle]];
                for( const auto vertex : geode::LRange{ 3 } )
                {
                    const auto element =
                        static_cast< geode::index_t >( 3 * triangle + vertex );
                    const auto fan = fans.find( element );
                    if( fan == element )
                    {
                        fan_vertices[fan] =
                            static_cast< geode::index_t >( mesh.points.size() );
                        mesh.points.push_back( points.at( vertex ) );
                    }
                    mesh.triangles[triangle].at( vertex ) = fan_vertices[fan];
                }
            }
            return mesh;
        }

        /*!
         * Join the vertices of the triangles sharing an edge with only one
         * other triangle of the patch
         */
        [[nodiscard]] geode::internal::SMH3DDisjointSets triangle_fans(
            const geode::internal::SupermeshPatch& patch ) const
        {
            struct TriangleEdge
            {
                // Sorted
                std::array< geode::index_t, 2 > points;
                // In the same order as the points
                std::array< geode::index_t, 2 > elements;
            };
            std::vector< TriangleEdge > edges;
            edges.reserve( 3 * patch.triangles.size() );
            for( const auto triangle : geode::Indices{ patch.triangles } )
            {
                const auto& points =
                    topology_.triangles[patch.triangles[triangle]];
                for( const auto vertex : geode::Range{ 3 } )
                {
                    const auto next = ( vertex + 1 ) % 3;
                    const auto first =
                        points.at( vertex ) < points.at( next ) ? vertex : next;
                    const auto second = first == vertex ? next : vertex;
                    edges.push_back(
                        { { points.at( first ), points.at( second ) },
                            { 3 * triangle + first, 3 * triangle + second } } );
                }
            }
            absl::c_sort( edges, []( const auto& lhs, const auto& rhs ) {
                return std::tie( lhs.points, lhs.elements )
                       < std::tie( rhs.points, rhs.elements );
            } );
            geode::internal::SMH3DDisjointSets fans{ 3
                                                     * patch.triangles.size() };
            for( auto edge = edges.begin(); edge != edges.end(); )
            {
                const auto next = std::find_if(
                    edge, edges.end(), [&edge]( const auto& other ) {
                        return edge->points != other.points;
                    } );
                if( next - edge == 2 )
                {
                    const auto& other = *( edge + 1 );
                    fans.join( edge->elements[0], other.elements[0] );
                    fans.join( edge->elements[1], other.elements[1] );
                }
                edge = next;
            }
            return fans;
        }

        void add_oriented_triangles( const geode::SurfaceMesh3D& mesh,
            absl::Span< const geode::index_t > points )
        {
            auto& triangles = components_.triangles.emplace_back();
            triangles.reserve( mesh.nb_polygons() );
            for( const auto polygon : geode::Range{ mesh.nb_polygons() } )
            {
                auto& triangle = triangles.emplace_back();
                for( const auto vertex : geode::LRange{ 3 } )
                {
                    triangle.at( vertex ) =
                        points[mesh.polygon_vertex( { polygon, vertex } )];
                }
            }
        }

        /*!
         * The corners on a patch without being at the end of one of its curves
         * are inside its surface
         */
        void add_corner_relations()
        {
            const auto around = patches_around_corners();
            std::vector< PatchIds > bounded( topology_.corners.size() );
            std::vector< bool > on_curve( topology_.corners.size(), false );
            for( const auto& curve : topology_.curves )
            {
                for( const auto vertex :
                    { curve.vertices.front(), curve.vertices.back() } )
                {
                    const auto corner = corner_ids_[vertex];
                    geode::concatenate( bounded[corner], curve.patches );
                    on_curve[corner] = true;
                }
            }
            for( const auto corner : geode::Indices{ around } )
            {
                geode::sort_unique( bounded[corner] );
                PatchIds embedding;
                absl::c_set_difference( around[corner], bounded[corner],
                    std::back_inserter( embedding ) );
                for( const auto patch : embedding )
                {
                    builder_.add_corner_surface_internal_relationship(
                        model_.corner( components_.corners[corner] ),
                        model_.surface( components_.surfaces[patch] ) );
                }
                if( around[corner].empty() && !on_curve[corner] )
                {
                    components_.isolated_corners.push_back( corner );
                }
            }
        }

        /*!
         * @return The sorted patches using each corner
         */
        [[nodiscard]] std::vector< PatchIds > patches_around_corners() const
        {
            std::vector< PatchIds > result( topology_.corners.size() );
            for( const auto patch : geode::Indices{ components_.triangles } )
            {
                for( const auto& triangle : components_.triangles[patch] )
                {
                    for( const auto vertex : triangle )
                    {
                        const auto corner = corner_ids_[vertex];
                        if( corner != geode::NO_ID
                            && ( result[corner].empty()
                                 || result[corner].back() != patch ) )
                        {
                            result[corner].push_back( patch );
                        }
                    }
                }
            }
            return result;
        }

    private:
        const geode::internal::Supermesh& supermesh_;
        const geode::internal::SupermeshTopology& topology_;
        const geode::StructuralModel& model_;
        geode::StructuralModelBuilder& builder_;
        geode::internal::SMH3DDoubtLogger& doubts_;
        geode::internal::SMH3DComponents components_;
        // For each point of the supermesh, NO_ID if there is none
        std::vector< geode::index_t > corner_ids_;
        std::vector< geode::index_t > unique_vertices_;
    };
} // namespace

namespace geode::internal
{
    SMH3DComponents build_smh3d_components( const Supermesh& supermesh,
        const SupermeshTopology& topology,
        const StructuralModel& model,
        StructuralModelBuilder& builder,
        SMH3DDoubtLogger& doubts )
    {
        return ComponentsBuilder{ supermesh, topology, model, builder, doubts }
            .build();
    }
} // namespace geode::internal
