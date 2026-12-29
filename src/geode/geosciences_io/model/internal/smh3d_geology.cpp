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

#include <string_view>
#include <vector>

#include <absl/algorithm/container.h>
#include <absl/container/flat_hash_map.h>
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
            match_blocks();
            unit_regions_ = find_items( supermesh.units, block_regions_ );
            fault_block_regions_ =
                find_items( supermesh.fault_blocks, block_regions_ );
            interface_patches_ =
                find_items( supermesh.interfaces, surface_patches_ );
            fault_patches_ = find_items( supermesh.faults, surface_patches_ );
            boundary_patches_ =
                find_items( supermesh.boundaries, surface_patches_ );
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

        /*!
         * @return The sorted items of a group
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

    private:
        const geode::internal::Supermesh& supermesh_;
        const SMH3DRegions& regions_;
        SMH3DDoubtLogger& doubts_;
        ItemsById surface_patches_;
        ItemsById block_regions_;
        // Block of the supermesh for each region
        std::vector< geode::index_t > region_blocks_;
        // Sorted items for each group of the supermesh
        std::vector< Items > unit_regions_;
        std::vector< Items > fault_block_regions_;
        std::vector< Items > interface_patches_;
        std::vector< Items > fault_patches_;
        std::vector< Items > boundary_patches_;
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
