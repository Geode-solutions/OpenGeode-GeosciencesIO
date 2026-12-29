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

#include <geode/basic/pimpl.hpp>

#include <geode/geometry/bounding_box.hpp>

#include <geode/model/helpers/surface_radial_sort.hpp>

#include <geode/geosciences_io/model/common.hpp>

namespace geode
{
    FORWARD_DECLARATION_DIMENSION_CLASS( Point );
    ALIAS_3D( Point );
    class StructuralModel;
} // namespace geode

namespace geode::internal
{
    class SMH3DDoubtLogger;
    struct SMH3DComponents;
    struct Supermesh;
    struct SupermeshTopology;
} // namespace geode::internal

namespace geode::internal
{
    /*!
     * Side of a patch. The normals of the triangles are on the positive one.
     */
    struct SMH3DPatchSide
    {
        SMH3DPatchSide( index_t patch_in, local_index_t side_in )
            : patch( patch_in ), side( side_in )
        {
        }

        explicit SMH3DPatchSide( index_t index )
            : SMH3DPatchSide(
                  index / 2, static_cast< local_index_t >( index % 2 ) )
        {
        }

        [[nodiscard]] index_t index() const
        {
            return ( 2 * patch ) + side;
        }

        /*!
         * Sign of the normals when the volume is on this side: positive if they
         * go out of it
         */
        [[nodiscard]] double sign() const
        {
            return side == SidedSurface::NEGATIVE ? 1. : -1.;
        }

        index_t patch;
        local_index_t side;
    };

    /*!
     * Volume closed by patches
     */
    struct SMH3DRegion
    {
        /// Sides of the boundary patches facing the region
        std::vector< SMH3DPatchSide > sides;
        BoundingBox3D box;
        double volume{ 0 };
        /// Sorted patches
        std::vector< index_t > boundaries;
        std::vector< index_t > internals;
        /// Set of patches connected by curves
        index_t connected_set{ NO_ID };
    };

    /*!
     * Finds the regions by gluing the patch sides facing each other around the
     * curves
     */
    class SMH3DRegions
    {
    public:
        SMH3DRegions( const Supermesh& supermesh,
            const SupermeshTopology& topology,
            const StructuralModel& model,
            const SMH3DComponents& components,
            SMH3DDoubtLogger& doubts );
        ~SMH3DRegions();

        [[nodiscard]] const std::vector< SMH3DRegion >& regions() const;

        /*!
         * @return The region containing the point, NO_ID if there is none or if
         * the point is on the boundary of a region
         */
        [[nodiscard]] index_t locate( const Point3D& point ) const;

    private:
        IMPLEMENTATION_MEMBER( impl_ );
    };
} // namespace geode::internal
