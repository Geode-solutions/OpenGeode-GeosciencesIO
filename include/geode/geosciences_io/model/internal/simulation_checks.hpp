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

#include <absl/types/span.h>

#include <geode/geosciences/simulation/helpers/simulation_report.hpp>

namespace geode
{
    struct HeatSource;
    struct SourceTerm;
} // namespace geode

namespace geode::internal
{
    /// Adds an error to the report when the well of the source term is not in
    /// well_names (the wells with perforations given to the exporter)
    void check_source_term_well( const SourceTerm& source,
        absl::Span< const std::string > well_names,
        SimulationReport& report );

    /// Adds a warning for each heat source point set given to the exporter
    /// (names) that the export ignores: points named after no heat source,
    /// or after a heat source in a Block
    void check_heat_source_points( absl::Span< const HeatSource > heat_sources,
        absl::Span< const std::string > names,
        SimulationReport& report );
} // namespace geode::internal
