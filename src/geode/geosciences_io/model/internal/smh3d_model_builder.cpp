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

#include <geode/geosciences_io/model/internal/smh3d_model_builder.hpp>

#include <string>
#include <string_view>
#include <vector>

#include <absl/strings/match.h>
#include <absl/strings/str_join.h>
#include <absl/types/span.h>

#include <geode/basic/logger.hpp>
#include <geode/basic/range.hpp>
#include <geode/basic/uuid.hpp>

#include <geode/geometry/point.hpp>

#include <geode/model/helpers/detail/build_model_boundaries.hpp>
#include <geode/model/helpers/detail/split_along_surface_mesh_borders.hpp>
#include <geode/model/mixin/core/block.hpp>
#include <geode/model/mixin/core/corner.hpp>
#include <geode/model/mixin/core/line.hpp>
#include <geode/model/mixin/core/model_boundary.hpp>
#include <geode/model/mixin/core/surface.hpp>
#include <geode/model/representation/core/brep.hpp>

#include <geode/geosciences/explicit/mixin/core/fault.hpp>
#include <geode/geosciences/explicit/mixin/core/fault_block.hpp>
#include <geode/geosciences/explicit/mixin/core/horizon.hpp>
#include <geode/geosciences/explicit/mixin/core/stratigraphic_unit.hpp>
#include <geode/geosciences/explicit/representation/builder/structural_model_builder.hpp>
#include <geode/geosciences/explicit/representation/core/structural_model.hpp>

#include <geode/geosciences_io/model/internal/smh3d_components.hpp>
#include <geode/geosciences_io/model/internal/smh3d_geology.hpp>
#include <geode/geosciences_io/model/internal/smh3d_helpers.hpp>
#include <geode/geosciences_io/model/internal/smh3d_reader.hpp>
#include <geode/geosciences_io/model/internal/smh3d_regions.hpp>
#include <geode/geosciences_io/model/internal/smh3d_topology.hpp>

namespace
{
    class SMH3DModelBuilderImpl
    {
    public:
        SMH3DModelBuilderImpl( const geode::internal::Supermesh& supermesh,
            geode::StructuralModel& model )
            : supermesh_( supermesh ),
              topology_( geode::internal::compute_smh3d_topology( supermesh ) ),
              model_( model ),
              builder_{ model }
        {
        }

        /*!
         * @return true if the model should be inspected
         */
        [[nodiscard]] bool build()
        {
            components_ = geode::internal::build_smh3d_components(
                supermesh_, topology_, model_, builder_, doubts_ );
            const geode::internal::SMH3DRegions regions{ supermesh_, topology_,
                model_, components_, doubts_ };
            const geode::internal::SMH3DGeology geology{ supermesh_, topology_,
                regions, doubts_ };
            add_blocks( regions.regions(), geology );
            add_components_without_surface( regions );
            if( has_groups() )
            {
                add_groups( geology );
            }
            else
            {
                add_faults_from_surface_names();
                geode::detail::build_model_boundaries( model_, builder_ );
            }
            geode::detail::SplitAlongSurfaceMeshBorders< geode::BRep >{ model_,
                builder_ }
                .split_all_surfaces();
            return topology_.altered || topology_.nonconforming
                   || doubts_.has_doubts();
        }

    private:
        using Items = geode::internal::SMH3DGeology::Items;

        [[nodiscard]] const geode::Surface3D& surface(
            geode::index_t patch ) const
        {
            return model_.surface( components_.surfaces[patch] );
        }

        [[nodiscard]] const geode::Block3D& block( geode::index_t region ) const
        {
            return model_.block( blocks_[region] );
        }

        void add_blocks(
            absl::Span< const geode::internal::SMH3DRegion > regions,
            const geode::internal::SMH3DGeology& geology )
        {
            if( regions.empty() && !topology_.patches.empty() )
            {
                doubts_.warn( "Found no block bounded by the ",
                    topology_.patches.size(), " surfaces" );
            }
            for( const auto region : geode::Indices{ regions } )
            {
                blocks_.push_back( builder_.add_block() );
                const auto supermesh_block = geology.region_block( region );
                if( supermesh_block != geode::NO_ID )
                {
                    builder_.set_block_name( block( region ),
                        supermesh_.blocks[supermesh_block].name );
                }
                for( const auto patch : regions[region].boundaries )
                {
                    builder_.add_surface_block_boundary_relationship(
                        surface( patch ), block( region ) );
                }
                for( const auto patch : regions[region].internals )
                {
                    builder_.add_surface_block_internal_relationship(
                        surface( patch ), block( region ) );
                }
            }
        }

        void add_components_without_surface(
            const geode::internal::SMH3DRegions& regions )
        {
            for( const auto curve : geode::Indices{ topology_.curves } )
            {
                const auto& [vertices, patches] = topology_.curves[curve];
                if( !patches.empty() )
                {
                    continue;
                }
                const auto middle = ( supermesh_.points[vertices[0]]
                                        + supermesh_.points[vertices[1]] )
                                    / 2.;
                const auto region = regions.locate( middle );
                if( region != geode::NO_ID )
                {
                    builder_.add_line_block_internal_relationship(
                        model_.line( components_.lines[curve] ),
                        block( region ) );
                }
            }
            for( const auto corner : components_.isolated_corners )
            {
                const auto region = regions.locate(
                    supermesh_.points[topology_.corners[corner]] );
                if( region != geode::NO_ID )
                {
                    builder_.add_corner_block_internal_relationship(
                        model_.corner( components_.corners[corner] ),
                        block( region ) );
                }
            }
        }

        [[nodiscard]] bool has_groups() const
        {
            return !supermesh_.units.empty() || !supermesh_.interfaces.empty()
                   || !supermesh_.fault_blocks.empty()
                   || !supermesh_.faults.empty()
                   || !supermesh_.boundaries.empty();
        }

        void add_groups( const geode::internal::SMH3DGeology& geology )
        {
            for_each_group( supermesh_.faults, geology.fault_patches(),
                [this]( std::string_view name, const Items& patches ) {
                    add_fault( name, patches );
                } );
            for_each_group( supermesh_.interfaces, geology.interface_patches(),
                [this]( std::string_view name, const Items& patches ) {
                    add_horizon( name, patches );
                } );
            for_each_group( supermesh_.fault_blocks,
                geology.fault_block_regions(),
                [this]( std::string_view name, const Items& regions ) {
                    add_fault_block( name, regions );
                } );
            for_each_group( supermesh_.units, geology.unit_regions(),
                [this]( std::string_view name, const Items& regions ) {
                    add_unit( name, regions );
                } );
            for_each_group( supermesh_.boundaries, geology.boundary_patches(),
                [this]( std::string_view name, const Items& patches ) {
                    add_boundary( name, patches );
                } );
            if( !empty_groups_.empty() )
            {
                // Nothing is lost, the model does not need to be inspected
                geode::Logger::warning( "[SMH3DInput] Skipped ",
                    empty_groups_.size(), " groups without geometry: ",
                    absl::StrJoin( empty_groups_, ", " ) );
            }
        }

        template < typename AddGroup >
        void for_each_group(
            absl::Span< const geode::internal::SupermeshGroup > groups,
            absl::Span< const Items > items,
            const AddGroup& add_group )
        {
            for( const auto group : geode::Indices{ groups } )
            {
                if( items[group].empty() )
                {
                    empty_groups_.push_back( groups[group].name );
                    continue;
                }
                add_group( groups[group].name, items[group] );
            }
        }

        void add_fault( std::string_view name, const Items& patches )
        {
            const auto& fault = model_.fault( builder_.add_fault() );
            builder_.set_fault_name( fault, name );
            for( const auto patch : patches )
            {
                builder_.add_surface_in_fault( surface( patch ), fault );
            }
        }

        void add_horizon( std::string_view name, const Items& patches )
        {
            const auto& horizon = model_.horizon( builder_.add_horizon() );
            builder_.set_horizon_name( horizon, name );
            for( const auto patch : patches )
            {
                builder_.add_surface_in_horizon( surface( patch ), horizon );
            }
        }

        void add_boundary( std::string_view name, const Items& patches )
        {
            const auto& boundary =
                model_.model_boundary( builder_.add_model_boundary() );
            builder_.set_model_boundary_name( boundary, name );
            for( const auto patch : patches )
            {
                builder_.add_surface_in_model_boundary(
                    surface( patch ), boundary );
            }
        }

        void add_fault_block( std::string_view name, const Items& regions )
        {
            const auto& fault_block =
                model_.fault_block( builder_.add_fault_block() );
            builder_.set_fault_block_name( fault_block, name );
            for( const auto region : regions )
            {
                builder_.add_block_in_fault_block(
                    block( region ), fault_block );
            }
        }

        void add_unit( std::string_view name, const Items& regions )
        {
            const auto& unit =
                model_.stratigraphic_unit( builder_.add_stratigraphic_unit() );
            builder_.set_stratigraphic_unit_name( unit, name );
            for( const auto region : regions )
            {
                builder_.add_block_in_stratigraphic_unit(
                    block( region ), unit );
            }
        }

        void add_faults_from_surface_names()
        {
            std::vector< Items > surface_patches( supermesh_.surfaces.size() );
            for( const auto patch : geode::Indices{ topology_.patches } )
            {
                surface_patches[topology_.patches[patch].surface].push_back(
                    patch );
            }
            for( const auto surface_id : geode::Indices{ surface_patches } )
            {
                const auto& name = supermesh_.surfaces[surface_id].name;
                if( !surface_patches[surface_id].empty()
                    && ( absl::StartsWithIgnoreCase( name, "fault" )
                         || absl::StartsWithIgnoreCase( name, "falla" ) ) )
                {
                    add_fault( name, surface_patches[surface_id] );
                }
            }
        }

    private:
        const geode::internal::Supermesh& supermesh_;
        const geode::internal::SupermeshTopology topology_;
        const geode::StructuralModel& model_;
        geode::StructuralModelBuilder builder_;
        geode::internal::SMH3DDoubtLogger doubts_;
        geode::internal::SMH3DComponents components_;
        // For each region
        std::vector< geode::uuid > blocks_;
        std::vector< std::string > empty_groups_;
    };
} // namespace

namespace geode::internal
{
    SMH3DModel build_smh3d_model( const Supermesh& supermesh )
    {
        SMH3DModel result;
        result.inspection_required =
            SMH3DModelBuilderImpl{ supermesh, result.model }.build();
        return result;
    }
} // namespace geode::internal
