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

#include <absl/types/span.h>

#include <geode/geosciences/simulation/helpers/simulator.hpp>

#include <geode/geosciences_io/model/common.hpp>

namespace geode::internal
{
    /*!
     * Simulations the OGS project writer supports and the parameters it reads,
     * checked against the OGS simulation checker. check() does not know the
     * exporter wells and heat source points.
     */
    class opengeode_geosciencesio_model_api OgsSimulatorDescription final
        : public BRepSimulator
    {
    public:
        [[nodiscard]] absl::Span< const std::string_view >
            supported_simulations() const final;

        [[nodiscard]] std::vector< ParameterDescription > parameters(
            const SimulationDescription& simulation ) const final;

        [[nodiscard]] SimulationReport check(
            const BRep& model, const PhysicalProblem& problem ) const final;
    };
} // namespace geode::internal
