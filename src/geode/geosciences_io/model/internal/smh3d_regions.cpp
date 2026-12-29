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

#include <geode/geosciences_io/model/internal/smh3d_regions.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <utility>
#include <vector>

#include <absl/algorithm/container.h>
#include <absl/container/btree_map.h>
#include <absl/container/flat_hash_map.h>
#include <absl/container/flat_hash_set.h>
#include <absl/types/span.h>

#include <geode/basic/algorithm.hpp>
#include <geode/basic/pimpl_impl.hpp>
#include <geode/basic/range.hpp>
#include <geode/basic/uuid.hpp>

#include <geode/geometry/basic_objects/triangle.hpp>
#include <geode/geometry/bounding_box.hpp>
#include <geode/geometry/point.hpp>
#include <geode/geometry/vector.hpp>

#include <geode/model/helpers/surface_radial_sort.hpp>
#include <geode/model/mixin/core/line.hpp>

#include <geode/geosciences/explicit/representation/core/structural_model.hpp>

#include <geode/geosciences_io/model/internal/smh3d_components.hpp>
#include <geode/geosciences_io/model/internal/smh3d_helpers.hpp>
#include <geode/geosciences_io/model/internal/smh3d_reader.hpp>
#include <geode/geosciences_io/model/internal/smh3d_topology.hpp>

namespace
{
    // Volume of a set of open surfaces, relative to the one of the bounding box
    constexpr double NULL_VOLUME{ 1e-9 };
    // Maximum number of points used to locate surfaces
    constexpr std::size_t NB_LOCATED_POINTS{ 16 };
    // Tolerance to consider that a point is on a triangle, relative to its
    // distances to the vertices
    constexpr double ON_TRIANGLE{ 1e-6 };
    // Maximum distance to 0 or 1 of the fraction of the sphere covered by a
    // closed boundary around a point which is not on it
    constexpr double COVERED_FRACTION{ 1e-3 };
    // Enlargement of the boxes of the regions, relative to their diagonal
    constexpr double BOX_MARGIN{ 1e-6 };
} // namespace

namespace geode::internal
{
    class SMH3DRegions::Impl
    {
    public:
        Impl( const geode::internal::Supermesh& supermesh,
            const geode::internal::SupermeshTopology& topology,
            const geode::StructuralModel& model,
            const SMH3DComponents& components,
            SMH3DDoubtLogger& doubts )
            : supermesh_( supermesh ),
              topology_( topology ),
              model_( model ),
              components_( components ),
              doubts_( doubts )
        {
            compute_connected_sets();
            compute_patch_geometries();
            const auto side_sets = glue_sides();
            add_regions( side_sets );
            check_volumes( side_sets );
            add_cavities( side_sets );
            add_floating_surfaces( side_sets );
            for( auto& region : regions_ )
            {
                geode::sort_unique( region.boundaries );
                geode::sort_unique( region.internals );
            }
        }

        [[nodiscard]] const std::vector< SMH3DRegion >& regions() const
        {
            return regions_;
        }

        /*!
         * @return The region containing the point, NO_ID if there is none or if
         * the point is on the boundary of a region
         */
        [[nodiscard]] geode::index_t locate( const geode::Point3D& point ) const
        {
            return locate( point, geode::NO_ID ).value_or( geode::NO_ID );
        }

    private:
        using SideSet = std::vector< geode::index_t >;
        // Number of points for each region, NO_ID being the outside of the
        // model
        using RegionCounts = absl::btree_map< geode::index_t, geode::index_t >;

        void compute_connected_sets()
        {
            SMH3DDisjointSets sets{ topology_.patches.size() };
            for( const auto& curve : topology_.curves )
            {
                for( const auto patch : curve.patches )
                {
                    sets.join( curve.patches.front(), patch );
                }
            }
            for( const auto patch : geode::Indices{ topology_.patches } )
            {
                connected_sets_.push_back( sets.find( patch ) );
            }
        }

        void compute_patch_geometries()
        {
            geode::BoundingBox3D box;
            for( const auto& triangles : components_.triangles )
            {
                auto& patch_box = patch_boxes_.emplace_back();
                for( const auto& triangle : triangles )
                {
                    for( const auto vertex : triangle )
                    {
                        patch_box.add_point( supermesh_.points[vertex] );
                    }
                }
                box.add_box( patch_box );
            }
            if( patch_boxes_.empty() )
            {
                return;
            }
            null_volume_ = NULL_VOLUME * box.n_volume();
            // Coordinates may be large compared to the size of the supermesh
            const auto center = box.center();
            for( const auto& triangles : components_.triangles )
            {
                auto& volume = patch_volumes_.emplace_back( 0 );
                for( const auto& triangle : triangles )
                {
                    const auto [first, second, third] =
                        vectors_to_vertices( center, triangle );
                    volume += first.dot( second.cross( third ) ) / 6;
                }
            }
        }

        [[nodiscard]] std::array< geode::Vector3D, 3 > vectors_to_vertices(
            const geode::Point3D& point,
            const std::array< geode::index_t, 3 >& triangle ) const
        {
            return { geode::Vector3D{ point, supermesh_.points[triangle[0]] },
                geode::Vector3D{ point, supermesh_.points[triangle[1]] },
                geode::Vector3D{ point, supermesh_.points[triangle[2]] } };
        }

        [[nodiscard]] std::vector< SideSet > glue_sides() const
        {
            absl::flat_hash_map< geode::uuid, geode::index_t > patches;
            for( const auto patch : geode::Indices{ components_.surfaces } )
            {
                patches.emplace( components_.surfaces[patch], patch );
            }
            const auto side_index =
                [&patches]( const geode::SidedSurface& sided_surface ) {
                    return SMH3DPatchSide{ patches.at( sided_surface.id ),
                        sided_surface.side }
                        .index();
                };
            check_curves();
            SMH3DDisjointSets sides{ 2 * components_.surfaces.size() };
            for( const auto curve : geode::Indices{ topology_.curves } )
            {
                if( topology_.curves[curve].patches.empty() )
                {
                    continue;
                }
                const auto sorted = geode::surface_radial_sort(
                    model_, model_.line( components_.lines[curve] ) );
                for( const auto position : geode::Indices{ sorted.surfaces } )
                {
                    sides.join( side_index( sorted.surfaces[position] ),
                        side_index(
                            sorted.surfaces[sorted.next( position )] ) );
                }
            }
            return sides.sets();
        }

        /*!
         * The surfaces are sorted around the first edge of a curve without any
         * degenerated triangle
         */
        void check_curves() const
        {
            const auto edges = degenerated_triangle_edges();
            const auto nb_unsorted = absl::c_count_if(
                topology_.curves, [&edges]( const auto& curve ) {
                    for( const auto end :
                        geode::Range{ 1, curve.vertices.size() } )
                    {
                        if( !edges.contains( geode::internal::smh3d_sorted_edge(
                                curve.vertices[end - 1],
                                curve.vertices[end] ) ) )
                        {
                            return false;
                        }
                    }
                    return !curve.patches.empty();
                } );
            if( nb_unsorted != 0 )
            {
                doubts_.warn( "Found ", nb_unsorted,
                    " lines with degenerated triangles along all their edges, "
                    "the blocks around them are not reliable" );
            }
        }

        [[nodiscard]] absl::flat_hash_set< geode::internal::SMH3DEdge >
            degenerated_triangle_edges() const
        {
            absl::flat_hash_set< geode::internal::SMH3DEdge > edges;
            for( const auto& vertices : topology_.triangles )
            {
                const geode::Triangle3D triangle{
                    supermesh_.points[vertices[0]],
                    supermesh_.points[vertices[1]],
                    supermesh_.points[vertices[2]]
                };
                if( triangle.is_degenerated() )
                {
                    edges.insert( geode::internal::smh3d_sorted_edge(
                        vertices[0], vertices[1] ) );
                    edges.insert( geode::internal::smh3d_sorted_edge(
                        vertices[1], vertices[2] ) );
                    edges.insert( geode::internal::smh3d_sorted_edge(
                        vertices[2], vertices[0] ) );
                }
            }
            return edges;
        }

        /*!
         * @return true if both sides of all the patches are in the set
         */
        [[nodiscard]] static bool is_open( const SideSet& side_set )
        {
            return absl::c_all_of( side_set, [&side_set]( const auto index ) {
                return absl::c_binary_search(
                    side_set, opposite_side( index ) );
            } );
        }

        /*!
         * Both sides of a patch have consecutive indices
         */
        [[nodiscard]] static geode::index_t opposite_side(
            geode::index_t index )
        {
            return index ^ 1U;
        }

        [[nodiscard]] double signed_volume( const SideSet& side_set ) const
        {
            double volume{ 0 };
            for( const auto index : side_set )
            {
                const SMH3DPatchSide side{ index };
                volume += side.sign() * patch_volumes_[side.patch];
            }
            return volume;
        }

        /*!
         * Add the patches with one side in the set to the boundaries of the
         * region, and the ones with both sides to its internal patches
         */
        void add_sides( SMH3DRegion& region, const SideSet& side_set ) const
        {
            for( const auto index : side_set )
            {
                const SMH3DPatchSide side{ index };
                if( absl::c_binary_search( side_set, opposite_side( index ) ) )
                {
                    region.internals.push_back( side.patch );
                    continue;
                }
                region.boundaries.push_back( side.patch );
                region.sides.push_back( side );
                region.box.add_box( patch_boxes_[side.patch] );
            }
        }

        void add_regions( absl::Span< const SideSet > side_sets )
        {
            for( const auto& side_set : side_sets )
            {
                const auto volume = signed_volume( side_set );
                if( volume <= null_volume_ )
                {
                    continue;
                }
                auto& region = regions_.emplace_back();
                region.volume = volume;
                region.connected_set = connected_set( side_set );
                add_sides( region, side_set );
                region.box.extends(
                    BOX_MARGIN * region.box.diagonal().length() );
            }
        }

        /*!
         * Check that closed surfaces bound a region
         */
        void check_volumes( absl::Span< const SideSet > side_sets )
        {
            // By connected set
            std::vector< bool > is_lost( topology_.patches.size(), false );
            for( const auto patch : geode::Indices{ topology_.patches } )
            {
                is_lost[connected_sets_[patch]] = true;
            }
            for( const auto& curve : topology_.curves )
            {
                if( curve.patches.size() == 1 )
                {
                    is_lost[connected_sets_[curve.patches.front()]] = false;
                }
            }
            for( const auto& region : regions_ )
            {
                is_lost[region.connected_set] = false;
            }
            for( const auto& side_set : side_sets )
            {
                if( std::fabs( signed_volume( side_set ) ) <= null_volume_
                    && !is_open( side_set ) )
                {
                    is_lost[connected_set( side_set )] = true;
                }
            }
            const auto nb_lost = absl::c_count( is_lost, true );
            if( nb_lost != 0 )
            {
                doubts_.warn( "Found ", nb_lost,
                    " sets of closed surfaces with a volume which is null or "
                    "negligible, they do not bound a block" );
            }
        }

        [[nodiscard]] geode::index_t connected_set(
            const SideSet& side_set ) const
        {
            return connected_sets_[SMH3DPatchSide{ side_set.front() }.patch];
        }

        /*!
         * The outside of connected patches is either the outside of the model
         * or in a region of other ones
         */
        void add_cavities( absl::Span< const SideSet > side_sets )
        {
            std::vector< std::pair< geode::index_t, const SideSet* > > cavities;
            geode::index_t nb_unlocated{ 0 };
            for( const auto& side_set : side_sets )
            {
                if( signed_volume( side_set ) >= -null_volume_ )
                {
                    continue;
                }
                const auto counts = count_by_region(
                    set_patches( side_set ), connected_set( side_set ) );
                if( counts.size() != 1 )
                {
                    nb_unlocated++;
                    continue;
                }
                const auto region = counts.begin()->first;
                if( region != geode::NO_ID )
                {
                    cavities.emplace_back( region, &side_set );
                }
            }
            // Not before, the regions with cavities do not contain them
            for( const auto& [region, side_set] : cavities )
            {
                add_sides( regions_[region], *side_set );
            }
            if( nb_unlocated != 0 )
            {
                doubts_.warn( "Found ", nb_unlocated,
                    " sets of closed surfaces which cannot be located inside "
                    "or outside the others, they are not cavities" );
            }
        }

        [[nodiscard]] static std::vector< geode::index_t > set_patches(
            const SideSet& side_set )
        {
            std::vector< geode::index_t > patches;
            patches.reserve( side_set.size() );
            for( const auto index : side_set )
            {
                patches.push_back( SMH3DPatchSide{ index }.patch );
            }
            geode::sort_unique( patches );
            return patches;
        }

        /*!
         * Add the surfaces without volume to the region around them
         */
        void add_floating_surfaces( absl::Span< const SideSet > side_sets )
        {
            geode::index_t nb_crossing_surfaces{ 0 };
            for( const auto& side_set : side_sets )
            {
                if( std::fabs( signed_volume( side_set ) ) > null_volume_ )
                {
                    continue;
                }
                const auto patches = set_patches( side_set );
                const auto counts = count_by_region( patches, geode::NO_ID );
                if( counts.size() != 1 )
                {
                    nb_crossing_surfaces +=
                        static_cast< geode::index_t >( patches.size() );
                }
                const auto region = absl::c_max_element(
                    counts, []( const auto& lhs, const auto& rhs ) {
                        return lhs.second < rhs.second;
                    } );
                if( region != counts.end() && region->first != geode::NO_ID )
                {
                    geode::concatenate(
                        regions_[region->first].internals, patches );
                }
            }
            if( nb_crossing_surfaces != 0 )
            {
                doubts_.warn( "Found ", nb_crossing_surfaces,
                    " surfaces crossing others or lying on them without being "
                    "connected to them" );
            }
        }

        /*!
         * Locate some vertices and triangle centers of patches. The ones on the
         * boundary of a region are ignored, their location is ambiguous.
         */
        [[nodiscard]] RegionCounts count_by_region(
            absl::Span< const geode::index_t > patches,
            geode::index_t ignored_connected_set ) const
        {
            const auto points = patch_points( patches );
            const auto nb_located =
                std::min( points.size(), NB_LOCATED_POINTS );
            RegionCounts counts;
            for( const auto i : geode::Range{ nb_located } )
            {
                const auto region =
                    locate( points[i * points.size() / nb_located],
                        ignored_connected_set );
                if( region )
                {
                    counts[region.value()]++;
                }
            }
            return counts;
        }

        /*!
         * @return The vertices and the centers of the triangles
         */
        [[nodiscard]] std::vector< geode::Point3D > patch_points(
            absl::Span< const geode::index_t > patches ) const
        {
            std::vector< geode::index_t > vertices;
            std::vector< geode::Point3D > centers;
            for( const auto patch : patches )
            {
                for( const auto& triangle : components_.triangles[patch] )
                {
                    vertices.insert(
                        vertices.end(), triangle.begin(), triangle.end() );
                    centers.push_back( ( supermesh_.points[triangle[0]]
                                           + supermesh_.points[triangle[1]]
                                           + supermesh_.points[triangle[2]] )
                                       / 3. );
                }
            }
            geode::sort_unique( vertices );
            std::vector< geode::Point3D > points;
            points.reserve( vertices.size() + centers.size() );
            for( const auto vertex : vertices )
            {
                points.push_back( supermesh_.points[vertex] );
            }
            geode::concatenate( points, centers );
            return points;
        }

        /*!
         * @return The smallest region containing the point without being
         * bounded by the given set of connected patches, NO_ID if there is
         * none. Nothing if the point is on the boundary of such a region.
         */
        [[nodiscard]] std::optional< geode::index_t > locate(
            const geode::Point3D& point,
            geode::index_t ignored_connected_set ) const
        {
            auto result = geode::NO_ID;
            for( const auto region_id : geode::Indices{ regions_ } )
            {
                const auto& region = regions_[region_id];
                if( region.connected_set == ignored_connected_set
                    || !region.box.contains( point ) )
                {
                    continue;
                }
                const auto is_inside = contains( region, point );
                if( !is_inside )
                {
                    return std::nullopt;
                }
                if( is_inside.value()
                    && ( result == geode::NO_ID
                         || region.volume < regions_[result].volume ) )
                {
                    result = region_id;
                }
            }
            return result;
        }

        /*!
         * @return Nothing if the point is on the boundary of the region
         */
        [[nodiscard]] std::optional< bool > contains(
            const SMH3DRegion& region, const geode::Point3D& point ) const
        {
            // Fraction of the sphere around the point covered by the region
            // boundary: 1 inside, 0 outside
            double fraction{ 0 };
            for( const auto& side : region.sides )
            {
                const auto angle = solid_angle( point, side.patch );
                if( !angle )
                {
                    return std::nullopt;
                }
                fraction += side.sign() * angle.value();
            }
            fraction /= 4 * M_PI;
            const auto is_inside = fraction > 0.5;
            if( std::fabs( fraction - ( is_inside ? 1. : 0. ) )
                > COVERED_FRACTION )
            {
                return std::nullopt;
            }
            return is_inside;
        }

        /*!
         * Signed solid angle of a patch seen from a point, with the formula of
         * Van Oosterom and Strackee
         * @return Nothing if the point is on the patch, where the angle can
         * have any sign
         */
        [[nodiscard]] std::optional< double > solid_angle(
            const geode::Point3D& point, geode::index_t patch ) const
        {
            double result{ 0 };
            for( const auto& triangle : components_.triangles[patch] )
            {
                const auto [first, second, third] =
                    vectors_to_vertices( point, triangle );
                const auto length0 = first.length();
                const auto length1 = second.length();
                const auto length2 = third.length();
                const auto lengths = length0 * length1 * length2;
                const auto numerator = first.dot( second.cross( third ) );
                const auto denominator = lengths
                                         + ( first.dot( second ) * length2 )
                                         + ( second.dot( third ) * length0 )
                                         + ( third.dot( first ) * length1 );
                const auto tolerance = ON_TRIANGLE * lengths;
                if( std::fabs( numerator ) <= tolerance
                    && denominator <= tolerance )
                {
                    return std::nullopt;
                }
                result += 2 * std::atan2( numerator, denominator );
            }
            return result;
        }

    private:
        const geode::internal::Supermesh& supermesh_;
        const geode::internal::SupermeshTopology& topology_;
        const geode::StructuralModel& model_;
        const SMH3DComponents& components_;
        SMH3DDoubtLogger& doubts_;
        std::vector< SMH3DRegion > regions_;
        // For each patch
        std::vector< geode::index_t > connected_sets_;
        std::vector< geode::BoundingBox3D > patch_boxes_;
        std::vector< double > patch_volumes_;
        double null_volume_{ 0 };
    };

    SMH3DRegions::SMH3DRegions( const Supermesh& supermesh,
        const SupermeshTopology& topology,
        const StructuralModel& model,
        const SMH3DComponents& components,
        SMH3DDoubtLogger& doubts )
        : impl_{ supermesh, topology, model, components, doubts }
    {
    }

    SMH3DRegions::~SMH3DRegions() = default;

    const std::vector< SMH3DRegion >& SMH3DRegions::regions() const
    {
        return impl_->regions();
    }

    index_t SMH3DRegions::locate( const Point3D& point ) const
    {
        return impl_->locate( point );
    }
} // namespace geode::internal
