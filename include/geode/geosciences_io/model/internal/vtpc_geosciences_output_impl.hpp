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

#pragma once

#include <string_view>

#include <pugixml.hpp>

#include <geode/io/model/detail/vtpc_output.hpp>

#include <geode/geosciences/explicit/mixin/core/embedded_well.hpp>
#include <geode/geosciences/explicit/mixin/core/fault.hpp>
#include <geode/geosciences/explicit/mixin/core/fault_block.hpp>
#include <geode/geosciences/explicit/mixin/core/horizon.hpp>
#include <geode/geosciences/explicit/mixin/core/stratigraphic_unit.hpp>

namespace geode::internal
{
    /*!
     * VTPC output of a model with Horizons and StratigraphicUnits:
     * the generic model assembly, the derived classes add the
     * Horizons and StratigraphicUnits groups with write_stratigraphic_groups
     */
    template < typename Model, index_t dimension >
    class VTPCStratigraphicOutputImpl
        : public detail::VTPCOutputImpl< Model, dimension >
    {
    public:
        VTPCStratigraphicOutputImpl(
            std::string_view filename, const Model& model )
            : detail::VTPCOutputImpl< Model, dimension >{ filename, model }
        {
        }

    protected:
        void write_stratigraphic_groups( pugi::xml_node assembly_root )
        {
            const auto& model = this->mesh();
            this->add_assembly_collections( assembly_root, "Horizons",
                model.horizons(), [&model]( const auto& horizon ) {
                    return model.horizon_items( horizon );
                } );
            this->add_assembly_collections( assembly_root, "StratigraphicUnits",
                model.stratigraphic_units(), [&model]( const auto& unit ) {
                    return model.stratigraphic_unit_items( unit );
                } );
        }
    };

    /*!
     * VTPC output of a geological model (StructuralModel, CrossSection):
     * the generic model assembly plus the Faults, Horizons,
     * StratigraphicUnits, FaultBlocks and EmbeddedWells groups
     */
    template < typename Model, index_t dimension >
    class VTPCGeosciencesOutputImpl
        : public VTPCStratigraphicOutputImpl< Model, dimension >
    {
    public:
        VTPCGeosciencesOutputImpl(
            std::string_view filename, const Model& model )
            : VTPCStratigraphicOutputImpl< Model, dimension >{ filename, model }
        {
        }

    protected:
        void write_assembly_groups( pugi::xml_node assembly_root ) override
        {
            detail::VTPCOutputImpl< Model, dimension >::write_assembly_groups(
                assembly_root );
            const auto& model = this->mesh();
            this->add_assembly_collections( assembly_root, "Faults",
                model.faults(), [&model]( const auto& fault ) {
                    return model.fault_items( fault );
                } );
            this->write_stratigraphic_groups( assembly_root );
            this->add_assembly_collections( assembly_root, "FaultBlocks",
                model.fault_blocks(), [&model]( const auto& fault_block ) {
                    return model.fault_block_items( fault_block );
                } );
            this->add_assembly_collections( assembly_root, "EmbeddedWells",
                model.embedded_wells(), [&model]( const auto& embedded_well ) {
                    return model.embedded_well_items( embedded_well );
                } );
        }
    };
} // namespace geode::internal
