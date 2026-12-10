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

#include <fstream>
#include <optional>
#include <string>
#include <vector>

#include <geode/geometry/point.hpp>

#include <geode/geosciences_io/mesh/common.hpp>
#include <geode/geosciences_io/mesh/internal/gocad_common.hpp>

namespace geode::internal
{
    /*!
     * Trajectory of a gOcad Well: header, CRS, WREF and PATH lines.
     * Both the curve reader (mesh library) and the Well reader (model library)
     * rely on it.
     */
    struct WLTrajectory
    {
        std::optional< std::string > name;
        CRSData crs;
        /// Well reference point followed by the PATH points
        std::vector< Point3D > points;
        /// Measured depth of each point (same size as points)
        std::vector< double > measured_depths;
    };

    /*!
     * Goes to the next "GOCAD Well" of the file and reads its trajectory.
     * The file is left at the beginning of the first line following the PATH
     * lines, so that the caller can go on reading the Well data.
     * @return the trajectory, or nothing if no Well remains in the file.
     */
    std::optional< WLTrajectory > opengeode_geosciencesio_mesh_api
        read_wl_trajectory( std::ifstream& file );
} // namespace geode::internal
