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

#include <geode/geometry/point.hpp>

#include <geode/geosciences_io/model/common.hpp>

namespace geode::internal
{
    /*!
     * Orientation of a drillhole at a measured depth.
     * The inclination is the angle from the vertical (0 = going straight down,
     * 90 = horizontal), the azimuth is clockwise from the north (+Y), the
     * east being +X. Both are in degrees.
     */
    struct SurveyStation
    {
        double depth;
        double inclination;
        double azimuth;
    };

    /*!
     * Positions along a drillhole with the minimum curvature method (the
     * path between two stations is a circular arc). Z is positive up, so going
     * down decreases Z.
     * Before the first station and after the last one the orientation is the
     * one of the nearest station; without station the hole is vertical.
     * @param[in] collar Position of the measured depth 0.
     * @param[in] stations Survey stations, sorted by increasing depth.
     * @param[in] depths Measured depths (>= 0) from the collar where the
     * positions are computed, in any order.
     * @return The position of each depth, in the order of depths.
     */
    [[nodiscard]] std::vector< Point3D >
        opengeode_geosciencesio_model_api desurvey( const Point3D& collar,
            absl::Span< const SurveyStation > stations,
            absl::Span< const double > depths );
} // namespace geode::internal
