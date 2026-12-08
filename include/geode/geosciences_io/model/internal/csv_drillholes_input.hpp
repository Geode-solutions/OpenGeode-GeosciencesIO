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
     * Reader of the drillhole tables used by Leapfrog, Datamine or Micromine.
     * The file given is the collar table, one Well per hole:
     *   <stem>.csv            HOLEID, X, Y, Z [, max depth]
     *   <stem>_survey.csv     HOLEID, DEPTH, DIP or INCLINATION, AZIMUTH
     *   <stem>_intervals.csv  HOLEID, FROM, TO, <category columns>
     *   <stem>_markers.csv    HOLEID, MD (or DEPTH), HORIZON (or SURFACE,
     *                         MARKER, TOP)
     * The survey, intervals and markers files are optional and looked for in
     * the directory of the collar file. Without survey the holes are vertical,
     * without intervals the Wells have no StratigraphicUnit, without markers
     * no Horizon. A marker is a Corner at its measured depth, in the Horizon
     * named after it; a marker beyond the hole length or of an unknown hole
     * is skipped with a warning.
     * The header names are case-insensitive, with aliases (BHID, HOLE_ID, EAST,
     * NORTH, RL, ELEV, FROM, TO, INCL, ...). A DIP column is negative downward
     * (inclination from vertical = 90 + dip), an INCL/INCLINATION column is the
     * angle from the vertical. Azimuths are clockwise from the north.
     * The holes are desurveyed by the minimum curvature method and split at
     * every interval boundary. Each Line is put in the StratigraphicUnit
     * named after the value of the first category column; the Lines of the
     * gaps between intervals are in no unit.
     */
    class CSVDrillholesInput final : public WellInput
    {
    public:
        explicit CSVDrillholesInput( std::string_view filename )
            : WellInput( filename )
        {
        }

        static std::string_view extension()
        {
            static constexpr auto EXT = "csv";
            return EXT;
        }

        std::vector< Well > read() final;

        AdditionalFiles additional_files() const final;

        index_t object_priority() const final
        {
            return 0;
        }

        Percentage is_loadable() const final;
    };
} // namespace geode::internal
