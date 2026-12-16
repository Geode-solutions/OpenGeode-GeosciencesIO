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

#include <string>
#include <vector>

#include <absl/types/span.h>

namespace geode
{
    class PhysicalProblem;
    struct RateStep;
    struct Schedule;
    struct SourceTerm;
} // namespace geode

namespace geode::internal
{
    /// True if the source has several rates: a single rate is constant
    [[nodiscard]] bool has_rate_schedule( const SourceTerm& source_term );

    /*!
     * Shift (s) after the time of each step from which the exported tables give
     * its rate. Simulators apply the rate at the end of a time step to the
     * whole step: the step ending at a change, whose time is rounded, must get
     * the previous rate. 0 for the first time, otherwise GLOBAL_EPSILON times
     * the duration between the change and the closest of the other times and of
     * the start and end of the simulation, and always enough to be kept by the
     * rounding of the time.
     */
    [[nodiscard]] std::vector< double > rate_change_shifts(
        absl::Span< const RateStep > rates, const Schedule& schedule );

    /// Times strictly inside the simulation schedule at which the rate of a
    /// source term on one of the exported wells changes: sorted, without
    /// duplicates
    [[nodiscard]] std::vector< double > rate_change_times(
        const PhysicalProblem& problem,
        absl::Span< const std::string > well_names );
} // namespace geode::internal
