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

#include <geode/geosciences_io/model/internal/source_term_schedule.hpp>

#include <algorithm>
#include <cmath>
#include <limits>

#include <absl/algorithm/container.h>

#include <geode/basic/range.hpp>

#include <geode/geosciences/simulation/core/physical_problem.hpp>
#include <geode/geosciences/simulation/core/schedule.hpp>
#include <geode/geosciences/simulation/core/source_term.hpp>

namespace
{
    // The time of a simulator is a sum of time steps, exact to a few of the
    // values a double can take
    constexpr double NB_ROUNDING_STEPS{ 4 };

    // Distance to the next value a double can take
    double spacing( double value )
    {
        const auto magnitude = std::fabs( value );
        return std::nextafter(
                   magnitude, std::numeric_limits< double >::infinity() )
               - magnitude;
    }
} // namespace

namespace geode::internal
{
    bool has_rate_schedule( const SourceTerm& source_term )
    {
        return source_term.rates.size() > 1;
    }

    std::vector< double > rate_change_shifts(
        absl::Span< const RateStep > rates, const Schedule& schedule )
    {
        std::vector< double > shifts( rates.size(), 0. );
        for( const auto change : Range{ 1, rates.size() } )
        {
            const auto time = rates[change].time;
            auto duration = time - rates[change - 1].time;
            if( change + 1 < rates.size() )
            {
                duration = std::min( duration, rates[change + 1].time - time );
            }
            for( const auto limit : { schedule.start_time, schedule.end_time } )
            {
                if( limit != time )
                {
                    duration = std::min( duration, std::fabs( limit - time ) );
                }
            }
            shifts[change] = std::max( GLOBAL_EPSILON * duration,
                NB_ROUNDING_STEPS * spacing( time ) );
        }
        return shifts;
    }

    std::vector< double > rate_change_times( const PhysicalProblem& problem,
        absl::Span< const std::string > well_names )
    {
        const auto& schedule = problem.schedule();
        std::vector< double > changes;
        for( const auto& [source_id, source] : problem.source_terms() )
        {
            if( !has_rate_schedule( source )
                || !absl::c_linear_search( well_names, source.well ) )
            {
                continue;
            }
            for( const auto change : Range{ 1, source.rates.size() } )
            {
                const auto time = source.rates[change].time;
                if( source.rates[change].rate != source.rates[change - 1].rate
                    && time > schedule.start_time && time < schedule.end_time )
                {
                    changes.push_back( time );
                }
            }
        }
        absl::c_sort( changes );
        changes.erase(
            std::unique( changes.begin(), changes.end() ), changes.end() );
        return changes;
    }
} // namespace geode::internal
