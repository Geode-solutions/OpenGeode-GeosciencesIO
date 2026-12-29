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

#include <vector>

#include <absl/types/span.h>

#include <geode/basic/pimpl.hpp>

#include <geode/geosciences_io/model/common.hpp>

namespace geode::internal
{
    class SMH3DDoubtLogger;
    class SMH3DRegions;
    struct Supermesh;
    struct SupermeshTopology;
} // namespace geode::internal

namespace geode::internal
{
    /*!
     * Finds the regions and patches of the blocks and groups of the supermesh
     */
    class SMH3DGeology
    {
    public:
        using Items = std::vector< index_t >;

        SMH3DGeology( const Supermesh& supermesh,
            const SupermeshTopology& topology,
            const SMH3DRegions& regions,
            SMH3DDoubtLogger& doubts );
        ~SMH3DGeology();

        /*!
         * @return The first block of the supermesh in the region, NO_ID if
         * there is none
         */
        [[nodiscard]] index_t region_block( index_t region ) const;

        [[nodiscard]] absl::Span< const Items > unit_regions() const;

        [[nodiscard]] absl::Span< const Items > fault_block_regions() const;

        [[nodiscard]] absl::Span< const Items > interface_patches() const;

        [[nodiscard]] absl::Span< const Items > fault_patches() const;

        [[nodiscard]] absl::Span< const Items > boundary_patches() const;

    private:
        IMPLEMENTATION_MEMBER( impl_ );
    };
} // namespace geode::internal
