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

#include <geode/geosciences/explicit/representation/core/structural_model.hpp>

#include <geode/geosciences_io/model/common.hpp>

namespace geode::internal
{
    struct Supermesh;
} // namespace geode::internal

namespace geode::internal
{
    struct SMH3DModel
    {
        StructuralModel model;
        /// True if the supermesh was altered or if something in the model is
        /// doubtful. The reasons are logged as warnings.
        bool inspection_required{ false };
    };

    /*!
     * Builds the StructuralModel of a supermesh. Its blocks are the volumes
     * closed by the surfaces, the blocks of the supermesh only name them.
     * The model has no name.
     */
    [[nodiscard]] SMH3DModel opengeode_geosciencesio_model_api
        build_smh3d_model( const Supermesh& supermesh );
} // namespace geode::internal
