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

#include <geode/geosciences_io/model/internal/simulation_checks.hpp>

#include <absl/algorithm/container.h>
#include <absl/strings/str_cat.h>

#include <geode/geosciences/simulation/core/heat_source.hpp>
#include <geode/geosciences/simulation/core/physical_problem.hpp>
#include <geode/geosciences/simulation/core/source_term.hpp>

namespace geode::internal
{
    void check_source_term_well( const SourceTerm& source,
        absl::Span< const std::string > well_names,
        SimulationReport& report )
    {
        if( absl::c_find( well_names, source.well ) != well_names.end() )
        {
            return;
        }
        SimulationIssue issue{ SIMULATION_ISSUE_SEVERITY::error,
            SIMULATION_CHECK_STAGE::simulator,
            absl::StrCat( "Source term on well \"", source.well, "\"" ),
            "the well has no perforations given to the exporter" };
        issue.fix = "add the well perforations to the exporter";
        report.add_issue( std::move( issue ) );
    }

    void check_heat_source_points( const PhysicalProblem& problem,
        absl::Span< const std::string > names,
        SimulationReport& report )
    {
        const auto& heat_sources = problem.heat_sources();
        for( const auto& name : names )
        {
            const auto source = absl::c_find_if(
                heat_sources, [&name]( const auto& candidate ) {
                    return candidate.second.name == name;
                } );
            if( source == heat_sources.end() )
            {
                SimulationIssue issue{ SIMULATION_ISSUE_SEVERITY::warning,
                    SIMULATION_CHECK_STAGE::simulator,
                    absl::StrCat( "Heat source points \"", name, "\"" ),
                    "no heat source of the problem has this name: the points "
                    "are ignored" };
                issue.fix = "add a point heat source with this name";
                report.add_issue( std::move( issue ) );
            }
            else if( source->second.block )
            {
                SimulationIssue issue{ SIMULATION_ISSUE_SEVERITY::warning,
                    SIMULATION_CHECK_STAGE::simulator,
                    absl::StrCat( "Heat source \"", name, "\"" ),
                    "the heat source is in a Block: the points given to the "
                    "exporter under its name are ignored" };
                issue.fix = "add a separate point heat source for the points, "
                            "or remove its Block";
                report.add_issue( std::move( issue ) );
            }
        }
    }
} // namespace geode::internal
