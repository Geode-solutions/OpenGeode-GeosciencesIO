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

#include <absl/types/span.h>

#include <geode/geosciences_io/model/common.hpp>

namespace geode
{
    class Well;
} // namespace geode

namespace geode
{
    /*!
     * Applies a Petrel well tops file (BEGIN HEADER ... END HEADER with at
     * least the columns Well, Surface and MD) to Wells.
     * Each top is matched by name with the Well of its Well column: the Well
     * gets a Corner at the measured depth of the top, in a Horizon named
     * after the Surface (created if needed). The measured depth is located on
     * the Well through its "MD" log when it has one (.dev files), else it is
     * taken as the abscissa (Wells from Petrel well heads, vertical).
     * The Well is rebuilt from its trajectory to insert the Corners: its
     * name, logs, Horizons and StratigraphicUnits are kept.
     * Tops of Wells that are not in the given Wells, without valid measured
     * depth or deeper than the Well are skipped with a warning.
     * @param[in,out] wells The Wells to complete.
     * @param[in] filename The Petrel well tops file.
     */
    void opengeode_geosciencesio_model_api apply_petrel_well_tops(
        absl::Span< Well > wells, std::string_view filename );
} // namespace geode
