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

#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <utility>

#include <absl/types/span.h>

#include <geode/basic/variable_attribute.hpp>

#include <geode/mesh/core/edged_curve.hpp>

#include <geode/geosciences_io/model/common.hpp>

namespace geode
{
    class Well;
    class WellBuilder;
    struct GeographicCoordinateSystemInfo;
} // namespace geode

namespace geode::internal
{
    /*!
     * Returns the double vertex attribute of the curve called name, with NaN
     * as default value (unknown log value), creating it if needed. The
     * attribute is interpolated when the Well is built from the curve.
     */
    [[nodiscard]] std::shared_ptr< VariableAttribute< double > >
        opengeode_geosciencesio_model_api create_log_attribute(
            EdgedCurve3D& curve, std::string_view name );

    /*!
     * Puts in a Horizon named after each marker the Corner of the Well at the
     * abscissa of the marker. The Horizon is created at the first marker of
     * a name. Each abscissa should be the one of a Corner of the Well.
     */
    void opengeode_geosciencesio_model_api add_horizons( const Well& well,
        WellBuilder& builder,
        absl::Span< const std::pair< std::string, double > > markers );

    /*!
     * @return The geographic coordinate system info of the 3D CRS
     * COMPONENT_MESH_3D_CRS_NAME
     * of the first Corner of the Well, empty if the CRS is not geographic.
     */
    [[nodiscard]] std::optional< GeographicCoordinateSystemInfo >
        opengeode_geosciencesio_model_api trajectory_geographic_info(
            const Well& well );

    /*!
     * Makes the 3D CRS COMPONENT_MESH_3D_CRS_NAME of every Corner and Line of
     * the Well a geographic CRS with the given info (it is a plain CRS
     * otherwise).
     */
    void opengeode_geosciencesio_model_api set_trajectory_geographic_info(
        const Well& well,
        WellBuilder& builder,
        const GeographicCoordinateSystemInfo& info );

    /*!
     * Checks that measured depths, given in the order of the trajectory
     * vertices from its first end, can be the abscissas of the Well: they
     * should be finite and strictly increasing. Otherwise a warning says that
     * the abscissa of the Well is the length of its trajectory polyline.
     * @param[in] log_prefix Prefix of the warning, such as "[WLWellInput]".
     * @param[in] well_name Name of the Well, for the warning.
     * @return true if the measured depths are the abscissas of the Well.
     */
    [[nodiscard]] bool opengeode_geosciencesio_model_api
        measured_depths_are_abscissas(
            absl::Span< const double > measured_depths,
            std::string_view log_prefix,
            std::string_view well_name );

    /*!
     * Interval of a Well, given by the abscissas of its ends along the Well.
     */
    struct AbscissaInterval
    {
        std::string name;
        double start;
        double end;
    };

    /*!
     * Puts in a StratigraphicUnit named after the interval each Line of the
     * Well lying inside the interval. The StratigraphicUnit is created when
     * the first Line of an interval of its name is added (a unit is never
     * empty), the following intervals of the name complete it. A Line already
     * in another StratigraphicUnit (overlapping intervals) is skipped with a
     * warning: a Line is in at most one StratigraphicUnit. The interval ends
     * should be at Corners of the Well.
     */
    void opengeode_geosciencesio_model_api add_stratigraphic_units(
        const Well& well,
        WellBuilder& builder,
        absl::Span< const AbscissaInterval > intervals );
} // namespace geode::internal
