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

#include <array>
#include <vector>

#include <geode/basic/types.hpp>

#include <geode/geosciences_io/model/common.hpp>

namespace geode::internal
{
    struct Supermesh;
} // namespace geode::internal

namespace geode::internal
{
    /*!
     * Triangles of one supermesh surface connected without crossing a curve.
     */
    struct SupermeshPatch
    {
        index_t surface{ NO_ID };
        std::vector< index_t > triangles;
    };

    /*!
     * Polyline from corner to corner, closed if both are the same one. There is
     * no corner between them.
     */
    struct SupermeshCurve
    {
        std::vector< index_t > vertices;
        /// Sorted, one entry per incident triangle: a patch on both sides of
        /// the curve is there twice. Empty if the curve is on no triangle.
        std::vector< index_t > patches;
    };

    /*!
     * The vertices are the point indices of the supermesh.
     */
    struct SupermeshTopology
    {
        /// Triangles of the supermesh without the dropped ones
        std::vector< std::array< index_t, 3 > > triangles;
        std::vector< SupermeshPatch > patches;
        std::vector< SupermeshCurve > curves;
        /// Sorted vertices
        std::vector< index_t > corners;
        /// True if some triangles of the supermesh are dropped
        bool altered{ false };
    };

    /*!
     * Finds the corners, curves and surface patches of a supermesh.
     * The triangles using a vertex twice are dropped. The geometry is not
     * checked: components in contact without common vertices are not connected.
     */
    [[nodiscard]] SupermeshTopology opengeode_geosciencesio_model_api
        compute_smh3d_topology( const Supermesh& supermesh );
} // namespace geode::internal
