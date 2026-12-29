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

#include <geode/basic/uuid.hpp>

#include <geode/geosciences_io/model/common.hpp>

namespace geode
{
    class StructuralModel;
    class StructuralModelBuilder;
} // namespace geode

namespace geode::internal
{
    class SMH3DDoubtLogger;
    struct Supermesh;
    struct SupermeshTopology;
} // namespace geode::internal

namespace geode::internal
{
    /*!
     * Components of the model for each curve and patch of the topology
     */
    struct SMH3DComponents
    {
        std::vector< uuid > corners;
        std::vector< uuid > lines;
        std::vector< uuid > surfaces;
        /// Triangles of each patch with the same orientation as in its surface,
        /// the vertices are the points of the supermesh
        std::vector< std::vector< std::array< index_t, 3 > > > triangles;
        /// Corners on no curve nor patch
        std::vector< index_t > isolated_corners;
    };

    /*!
     * Creates the corners, lines and surfaces of the model
     */
    [[nodiscard]] SMH3DComponents build_smh3d_components(
        const Supermesh& supermesh,
        const SupermeshTopology& topology,
        const StructuralModel& model,
        StructuralModelBuilder& builder,
        SMH3DDoubtLogger& doubts );
} // namespace geode::internal
