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

#include <geode/geosciences_io/model/internal/smh3d_geology.hpp>

#include <algorithm>
#include <string_view>
#include <utility>
#include <vector>

#include <absl/algorithm/container.h>
#include <absl/container/btree_set.h>
#include <absl/container/flat_hash_map.h>
#include <absl/container/inlined_vector.h>
#include <absl/types/span.h>

#include <geode/basic/algorithm.hpp>
#include <geode/basic/pimpl_impl.hpp>
#include <geode/basic/range.hpp>

#include <geode/geometry/point.hpp>

#include <geode/geosciences_io/model/internal/smh3d_helpers.hpp>
#include <geode/geosciences_io/model/internal/smh3d_reader.hpp>
#include <geode/geosciences_io/model/internal/smh3d_regions.hpp>
#include <geode/geosciences_io/model/internal/smh3d_topology.hpp>

namespace geode::internal
{
    class SMH3DGeology::Impl
    {
    public:
        using Items = std::vector< geode::index_t >;

        Impl( const geode::internal::Supermesh& supermesh,
            const geode::internal::SupermeshTopology& topology,
            const SMH3DRegions& regions,
            SMH3DDoubtLogger& doubts )
            : supermesh_( supermesh ),
              regions_( regions ),
              doubts_( doubts ),
              patch_regions_( topology.patches.size() ),
              region_blocks_( regions.regions().size(), geode::NO_ID )
        {
            for( const auto& surface : supermesh.surfaces )
            {
                surface_patches_.try_emplace( surface.id );
            }
            for( const auto patch : geode::Indices{ topology.patches } )
            {
                const auto surface = topology.patches[patch].surface;
                surface_patches_[supermesh.surfaces[surface].id].push_back(
                    patch );
            }
            for( const auto region : geode::Indices{ regions.regions() } )
            {
                for( const auto patch : regions.regions()[region].boundaries )
                {
                    patch_regions_[patch].push_back( region );
                }
            }
            match_blocks();
            unit_regions_ = find_items( supermesh.units, block_regions_ );
            fault_block_regions_ =
                find_items( supermesh.fault_blocks, block_regions_ );
            interface_patches_ =
                find_items( supermesh.interfaces, surface_patches_ );
            fault_patches_ = find_items( supermesh.faults, surface_patches_ );
            boundary_patches_ =
                find_items( supermesh.boundaries, surface_patches_ );
            infer_units();
        }

        /*!
         * @return The first block of the supermesh in the region, NO_ID if
         * there is none
         */
        [[nodiscard]] geode::index_t region_block( geode::index_t region ) const
        {
            return region_blocks_[region];
        }

        [[nodiscard]] absl::Span< const Items > unit_regions() const
        {
            return unit_regions_;
        }

        [[nodiscard]] absl::Span< const Items > fault_block_regions() const
        {
            return fault_block_regions_;
        }

        [[nodiscard]] absl::Span< const Items > interface_patches() const
        {
            return interface_patches_;
        }

        [[nodiscard]] absl::Span< const Items > fault_patches() const
        {
            return fault_patches_;
        }

        [[nodiscard]] absl::Span< const Items > boundary_patches() const
        {
            return boundary_patches_;
        }

    private:
        using ItemsById =
            absl::flat_hash_map< geode::internal::SupermeshId, Items >;

        void match_blocks()
        {
            for( const auto block : geode::Indices{ supermesh_.blocks } )
            {
                const auto region = find_region( supermesh_.blocks[block] );
                auto& block_regions =
                    block_regions_[supermesh_.blocks[block].id];
                if( region == geode::NO_ID )
                {
                    continue;
                }
                block_regions.push_back( region );
                check_surfaces( supermesh_.blocks[block], region );
                if( region_blocks_[region] == geode::NO_ID )
                {
                    region_blocks_[region] = block;
                    continue;
                }
                doubts_.warn( "Blocks ",
                    supermesh_.blocks[region_blocks_[region]].name, " and ",
                    supermesh_.blocks[block].name,
                    " are in the same closed volume, only the first one is "
                    "kept" );
            }
            const auto nb_unknown =
                absl::c_count( region_blocks_, geode::NO_ID );
            if( !supermesh_.blocks.empty() && nb_unknown != 0 )
            {
                doubts_.warn( "Found ", nb_unknown,
                    " volumes in no block of the supermesh" );
            }
        }

        [[nodiscard]] geode::index_t find_region(
            const geode::internal::SupermeshBlock& block )
        {
            Items regions;
            for( const auto& marker : block.markers )
            {
                const auto points = supermesh_.markers.find( marker );
                if( points == supermesh_.markers.end() )
                {
                    doubts_.warn(
                        "Block ", block.name, " refers to an unknown marker" );
                    continue;
                }
                for( const auto& point : points->second )
                {
                    regions.push_back( regions_.locate( point ) );
                }
            }
            geode::sort_unique( regions );
            if( regions.size() != 1 || regions.front() == geode::NO_ID )
            {
                doubts_.warn( "Block ", block.name,
                    " is ignored, its markers are not in one closed volume" );
                return geode::NO_ID;
            }
            return regions.front();
        }

        void check_surfaces( const geode::internal::SupermeshBlock& block,
            geode::index_t region )
        {
            const auto block_patches =
                find_items( block.name, block.surfaces, surface_patches_ );
            auto region_patches = regions_.regions()[region].boundaries;
            geode::concatenate(
                region_patches, regions_.regions()[region].internals );
            geode::sort_unique( region_patches );
            if( block_patches != region_patches )
            {
                doubts_.warn( "Block ", block.name,
                    " does not have the same surfaces in the supermesh and "
                    "around its markers" );
            }
        }

        /*!
         * @return The sorted items of a block or group
         */
        [[nodiscard]] Items find_items( std::string_view name,
            absl::Span< const geode::internal::SupermeshId > ids,
            const ItemsById& items_by_id )
        {
            Items result;
            geode::index_t nb_unknown{ 0 };
            for( const auto& item : ids )
            {
                const auto items = items_by_id.find( item );
                if( items == items_by_id.end() )
                {
                    nb_unknown++;
                    continue;
                }
                geode::concatenate( result, items->second );
            }
            if( nb_unknown != 0 )
            {
                doubts_.warn( name, " refers to ", nb_unknown,
                    " unknown surfaces or blocks" );
            }
            geode::sort_unique( result );
            return result;
        }

        [[nodiscard]] std::vector< Items > find_items(
            absl::Span< const geode::internal::SupermeshGroup > groups,
            const ItemsById& items_by_id )
        {
            std::vector< Items > result;
            for( const auto& group : groups )
            {
                result.push_back(
                    find_items( group.name, group.items, items_by_id ) );
            }
            return result;
        }

        /*!
         * Find the units and fault blocks of the regions in no block, from the
         * units on the other side of the interfaces. The interface i is
         * expected between the units i and i+1. The regions common to a
         * completed unit and to the one on the other side are removed from the
         * completed unit.
         */
        void infer_units()
        {
            if( unit_regions_.size() != interface_patches_.size() + 1 )
            {
                return;
            }
            inferred_regions_.resize( unit_regions_.size() );
            for( const auto horizon : geode::Indices{ interface_patches_ } )
            {
                for( const auto patch : interface_patches_[horizon] )
                {
                    const auto& sides = patch_regions_[patch];
                    if( sides.size() == 2 )
                    {
                        infer_unit( horizon, sides[0], sides[1] );
                        infer_unit( horizon, sides[1], sides[0] );
                    }
                }
            }
            // One after the other, for the common regions to stay in a unit
            for( const auto& [unit, opposite] : completed_units_ )
            {
                auto& regions = unit_regions_[unit];
                const auto& opposite_regions = unit_regions_[opposite];
                regions.erase( std::remove_if( regions.begin(), regions.end(),
                                   [&opposite_regions]( const auto region ) {
                                       return absl::c_binary_search(
                                           opposite_regions, region );
                                   } ),
                    regions.end() );
            }
            for( const auto unit : geode::Indices{ inferred_regions_ } )
            {
                geode::concatenate(
                    unit_regions_[unit], inferred_regions_[unit] );
                absl::c_sort( unit_regions_[unit] );
            }
        }

        /*!
         * Find the unit of the region if it has no block, from the one of its
         * neighbor on the other side of the interface
         */
        void infer_unit( geode::index_t horizon,
            geode::index_t region,
            geode::index_t neighbor )
        {
            if( region_blocks_[region] != geode::NO_ID
                || absl::c_any_of(
                    inferred_regions_, [region]( const auto& regions ) {
                        return absl::c_linear_search( regions, region );
                    } ) )
            {
                return;
            }
            const auto is_before =
                absl::c_binary_search( unit_regions_[horizon], neighbor );
            const auto is_after =
                absl::c_binary_search( unit_regions_[horizon + 1], neighbor );
            if( !is_before && !is_after )
            {
                return;
            }
            const auto unit = is_after ? horizon : horizon + 1;
            const auto opposite = is_after ? horizon + 1 : horizon;
            if( is_before && is_after )
            {
                doubts_.warn( "The unit of a volume in no block is ambiguous: ",
                    supermesh_.units[unit].name,
                    " is chosen, but its neighbor ", block_name( neighbor ),
                    " is in both ", supermesh_.units[horizon].name, " and ",
                    supermesh_.units[horizon + 1].name );
            }
            inferred_regions_[unit].push_back( region );
            completed_units_.emplace( unit, opposite );
            add_to_fault_blocks( region, neighbor );
        }

        [[nodiscard]] std::string_view block_name( geode::index_t region ) const
        {
            const auto block = region_blocks_[region];
            if( block == geode::NO_ID )
            {
                return "?";
            }
            return supermesh_.blocks[block].name;
        }

        void add_to_fault_blocks(
            geode::index_t region, geode::index_t neighbor )
        {
            for( auto& regions : fault_block_regions_ )
            {
                if( absl::c_binary_search( regions, neighbor ) )
                {
                    regions.push_back( region );
                    absl::c_sort( regions );
                }
            }
        }

    private:
        const geode::internal::Supermesh& supermesh_;
        const SMH3DRegions& regions_;
        SMH3DDoubtLogger& doubts_;
        ItemsById surface_patches_;
        ItemsById block_regions_;
        // Regions bounded by each patch
        std::vector< absl::InlinedVector< geode::index_t, 2 > > patch_regions_;
        // Block of the supermesh for each region
        std::vector< geode::index_t > region_blocks_;
        // Sorted items for each group of the supermesh
        std::vector< Items > unit_regions_;
        std::vector< Items > fault_block_regions_;
        std::vector< Items > interface_patches_;
        std::vector< Items > fault_patches_;
        std::vector< Items > boundary_patches_;
        // Regions in no block of the supermesh, for each unit
        std::vector< Items > inferred_regions_;
        // Units with inferred regions, and the ones on the other side of the
        // interfaces used to find them
        absl::btree_set< std::pair< geode::index_t, geode::index_t > >
            completed_units_;
    };

    SMH3DGeology::SMH3DGeology( const Supermesh& supermesh,
        const SupermeshTopology& topology,
        const SMH3DRegions& regions,
        SMH3DDoubtLogger& doubts )
        : impl_{ supermesh, topology, regions, doubts }
    {
    }

    SMH3DGeology::~SMH3DGeology() = default;

    index_t SMH3DGeology::region_block( index_t region ) const
    {
        return impl_->region_block( region );
    }

    absl::Span< const SMH3DGeology::Items > SMH3DGeology::unit_regions() const
    {
        return impl_->unit_regions();
    }

    absl::Span< const SMH3DGeology::Items >
        SMH3DGeology::fault_block_regions() const
    {
        return impl_->fault_block_regions();
    }

    absl::Span< const SMH3DGeology::Items >
        SMH3DGeology::interface_patches() const
    {
        return impl_->interface_patches();
    }

    absl::Span< const SMH3DGeology::Items > SMH3DGeology::fault_patches() const
    {
        return impl_->fault_patches();
    }

    absl::Span< const SMH3DGeology::Items >
        SMH3DGeology::boundary_patches() const
    {
        return impl_->boundary_patches();
    }
} // namespace geode::internal
