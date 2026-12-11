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

#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include <absl/types/span.h>

#include <geode/geosciences_io/model/common.hpp>
#include <geode/geosciences_io/model/internal/simulation_xml.hpp>

namespace geode
{
    class PhysicalProblem;
    struct SimulationDescription;
    struct SourceTerm;
} // namespace geode

namespace geode::internal
{
    struct ModelBoundaryConditions;
} // namespace geode::internal

// GEOS rules shared by the deck writer and GeosSimulationChecker
namespace geode::internal
{
    /// XPath of the generated nodes that "geos" solver options can modify
    [[nodiscard]] const SolverOptionRoles& geos_solver_option_roles();

    /// The "geos" solver options, as read by the writer and the checker
    [[nodiscard]] SimulatorSolverOptions geos_solver_options();

    /// Physics of a GEOS solver of the deck
    enum struct GEOS_SOLVER_PHYSICS
    {
        flow,
        mechanics,
        poromechanics
    };

    /*!
     * Attributes the deck writer gives to the NonlinearSolverParameters and
     * LinearSolverParameters of a solver, in writing order. Their role
     * selects them: nonlinear and linear for the flow and mechanics solvers,
     * poromechanicsNonlinear and poromechanicsLinear for the poromechanics
     * one. \p multiphase is ignored for mechanics.
     */
    [[nodiscard]] absl::Span< const SolverOptionDefault >
        geos_solver_parameters( GEOS_SOLVER_PHYSICS physics, bool multiphase );

    /*!
     * Child of a solver receiving the geos_solver_parameters of this role:
     * NonlinearSolverParameters or LinearSolverParameters, the element the
     * role XPath ends with. Throws an internal error for another role.
     */
    [[nodiscard]] std::string_view geos_solver_parameters_element(
        std::string_view role );

    /*!
     * Solver parameters the deck writer writes for the solver driving the
     * simulation: the flow or the mechanics solver alone, the poromechanics
     * solver when they are coupled (the parameters of its sub-solvers are
     * not listed)
     */
    [[nodiscard]] std::vector< SolverOptionDefault >
        geos_solver_option_defaults( const SimulationDescription& simulation );

    /*!
     * Temperature of an isothermal GEOS simulation: the one shared by every
     * initial condition, if any
     */
    [[nodiscard]] std::optional< double > geos_isothermal_temperature(
        const PhysicalProblem& problem );

    /*!
     * GEOS compositional solvers need a temperature on every boundary face
     * set. Returns the temperature to impose when the model has none.
     */
    [[nodiscard]] std::optional< double > geos_default_boundary_temperature(
        const PhysicalProblem& problem,
        const ModelBoundaryConditions& boundary_conditions );

    /// Name of the GEOS SourceFlux of a source term
    [[nodiscard]] std::string geos_source_term_name(
        const SourceTerm& source_term );
} // namespace geode::internal
