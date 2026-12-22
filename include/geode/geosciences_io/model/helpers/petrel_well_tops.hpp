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
#include <vector>

#include <geode/geosciences_io/model/common.hpp>

namespace geode
{
    class Well;
} // namespace geode

namespace geode
{
    /*!
     * Apply a Petrel well tops file (BEGIN HEADER ... END HEADER with at
     * least the columns Well, Surface and MD) to the Wells: each top is
     * matched by name with the Well of its Well column and becomes a Corner
     * at its measured depth in a Horizon named after the Surface (created if
     * needed). Tops of unknown Wells, without a valid measured depth or
     * outside the abscissa range of their Well are skipped with a warning.
     * The Wells with tops are rebuilt (name, logs, geographic CRS, Horizons
     * and StratigraphicUnits are kept).
     *
     * The measured depth of the top is
     * taken as the abscissa of the Well, which is exact for the Wells read
     * with their measured depth (.dev, .wl, LAS, CSV drillholes, Petrel well
     * heads) unless the reader fell back to the polyline length (measured
     * depths not finite and strictly increasing, with a warning). For a Well
     * whose abscissa is the length of its trajectory polyline (that fallback,
     * .dat or .txt points without MD, JSON drillholes), the top is placed at
     * that length, which is shorter than the measured depth on curved
     * holes.
     * A Well with tops is rebuilt from its trajectory to insert the Corners.
     * The logs are the double attributes of its first Line; a Line without
     * one of them gets NaN values for it. The tops of unknown Wells are
     * warned in the order of the well names.
     * @param[in] wells The Wells to complete, consumed.
     * @param[in] filename The Petrel well tops file.
     * @return The Wells in the input order, completed when they have tops.
     * @exception OpenGeodeException if the file cannot be opened, has no
     * BEGIN HEADER ... END HEADER block, a row has not as many values as the
     * header has columns, the columns Well, Surface or MD are missing, or a
     * Well with tops has no Line (data error)
     */
    [[nodiscard]] std::vector< Well >
        opengeode_geosciencesio_model_api apply_petrel_well_tops(
            std::vector< Well > wells, std::string_view filename );
} // namespace geode
