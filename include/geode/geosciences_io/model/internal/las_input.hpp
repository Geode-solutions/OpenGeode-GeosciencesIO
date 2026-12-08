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

#include <geode/geosciences/explicit/representation/io/well_input.hpp>

#include <geode/geosciences_io/model/common.hpp>

namespace geode::internal
{
    /*!
     * Reader of the CWLS Log ASCII Standard 2.0 and 3.0 files, one Well per
     * file named after the WELL entry (the file name without extension if
     * missing).
     * - Well head: X/Y from the numeric X|XCOORD|EAST and Y|YCOORD|NORTH
     * entries of the well section (0 with a warning otherwise, the geographic
     * LATI/LONG are not projected) and the elevation from the first numeric
     * KB|EKB|EDF|EGL|ELEV|EREF entry (0 otherwise).
     * - Trajectory: the LAS 3 inclinometry (or directional, survey) section
     * (measured depth, azimuth, deviation from the vertical) desurveyed by
     * the minimum curvature method; without survey the hole is vertical. It
     * goes down to the deepest of STRT, STOP, the tops, the survey and the
     * log depths.
     * - Logs: one double vertex attribute named after each curve of the curve
     * section, but the depth index (the first curve), the NULL value being
     * NaN. A vertex is inserted at each log depth. The curves with text
     * values are skipped with a warning and the units are not stored. The
     * data can be wrapped (LAS 2) and the LAS 3 columns separated by commas,
     * tabs or spaces.
     * - Tops (LAS 3 TOPS section): a Horizon named after each top at its top
     * depth and a StratigraphicUnit between the top and the base depths.
     * The depths of the tops and logs are measured depths, the abscissa along
     * the Well being the length of the desurveyed polyline.
     */
    class LASInput final : public WellInput
    {
    public:
        explicit LASInput( std::string_view filename ) : WellInput( filename )
        {
        }

        static std::string_view extension()
        {
            static constexpr auto EXT = "las";
            return EXT;
        }

        std::vector< Well > read() final;

        AdditionalFiles additional_files() const final
        {
            return {};
        }

        index_t object_priority() const final
        {
            return 0;
        }

        Percentage is_loadable() const final;
    };
} // namespace geode::internal
