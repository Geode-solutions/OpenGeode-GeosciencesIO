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

#include <geode/geosciences_io/model/internal/geos_simulation_rules.hpp>

#include <array>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <absl/strings/str_cat.h>

#include <geode/basic/range.hpp>

#include <geode/geosciences/simulation/core/initial_condition.hpp>
#include <geode/geosciences/simulation/core/physical_problem.hpp>
#include <geode/geosciences/simulation/core/source_term.hpp>
#include <geode/geosciences/simulation/helpers/internal/simulation_checker_helpers.hpp>
#include <geode/geosciences/simulation/helpers/simulation_catalog.hpp>

#include <geode/geosciences_io/model/internal/simulation_boundary_values.hpp>

namespace
{
    using geode::internal::SolverOptionDefault;

    constexpr auto INTEGER = geode::PARAMETER_VALUE_TYPE::integer;
    constexpr auto NUMBER = geode::PARAMETER_VALUE_TYPE::number;
    constexpr auto STRING = geode::PARAMETER_VALUE_TYPE::string;

    constexpr std::array SINGLE_PHASE_FLOW_PARAMETERS{
        SolverOptionDefault{ "nonlinear", "newtonTol", "1e-6", NUMBER },
        SolverOptionDefault{ "nonlinear", "newtonMaxIter", "15", INTEGER },
        SolverOptionDefault{ "nonlinear", "maxTimeStepCuts", "10", INTEGER },
        SolverOptionDefault{ "linear", "solverType", "gmres", STRING },
        SolverOptionDefault{ "linear", "preconditionerType", "amg", STRING },
    };

    constexpr std::array MULTIPHASE_FLOW_PARAMETERS{
        SolverOptionDefault{ "nonlinear", "newtonTol", "1e-6", NUMBER },
        SolverOptionDefault{ "nonlinear", "newtonMaxIter", "15", INTEGER },
        SolverOptionDefault{ "nonlinear", "maxTimeStepCuts", "10", INTEGER },
        SolverOptionDefault{ "linear", "solverType", "fgmres", STRING },
        SolverOptionDefault{ "linear", "preconditionerType", "mgr", STRING },
        SolverOptionDefault{ "linear", "krylovTol", "1e-5", NUMBER },
    };

    constexpr std::array MECHANICS_PARAMETERS{
        SolverOptionDefault{ "nonlinear", "newtonTol", "1e-6", NUMBER },
        SolverOptionDefault{ "nonlinear", "newtonMaxIter", "15", INTEGER },
        SolverOptionDefault{ "linear", "solverType", "gmres", STRING },
        SolverOptionDefault{ "linear", "preconditionerType", "amg", STRING },
        SolverOptionDefault{ "linear", "krylovTol", "1e-8", NUMBER },
    };

    constexpr std::array SINGLE_PHASE_POROMECHANICS_PARAMETERS{
        SolverOptionDefault{
            "poromechanicsNonlinear", "newtonTol", "1e-6", NUMBER },
        SolverOptionDefault{
            "poromechanicsNonlinear", "newtonMaxIter", "15", INTEGER },
        SolverOptionDefault{
            "poromechanicsNonlinear", "maxTimeStepCuts", "10", INTEGER },
        SolverOptionDefault{
            "poromechanicsLinear", "solverType", "fgmres", STRING },
        SolverOptionDefault{
            "poromechanicsLinear", "preconditionerType", "mgr", STRING },
        SolverOptionDefault{
            "poromechanicsLinear", "krylovTol", "1e-8", NUMBER },
    };

    constexpr std::array MULTIPHASE_POROMECHANICS_PARAMETERS{
        SolverOptionDefault{
            "poromechanicsNonlinear", "newtonTol", "1e-6", NUMBER },
        SolverOptionDefault{
            "poromechanicsNonlinear", "newtonMaxIter", "15", INTEGER },
        SolverOptionDefault{
            "poromechanicsNonlinear", "maxTimeStepCuts", "10", INTEGER },
        SolverOptionDefault{
            "poromechanicsLinear", "solverType", "fgmres", STRING },
        SolverOptionDefault{
            "poromechanicsLinear", "preconditionerType", "mgr", STRING },
        SolverOptionDefault{
            "poromechanicsLinear", "krylovTol", "1e-5", NUMBER },
    };

    // Child of a solver written for each role of the tables above
    constexpr std::array< std::pair< std::string_view, std::string_view >, 4 >
        SOLVER_PARAMETERS_ELEMENTS{ {
            { "nonlinear", "NonlinearSolverParameters" },
            { "poromechanicsNonlinear", "NonlinearSolverParameters" },
            { "linear", "LinearSolverParameters" },
            { "poromechanicsLinear", "LinearSolverParameters" },
        } };
} // namespace

namespace geode::internal
{
    const SolverOptionRoles& geos_solver_option_roles()
    {
        static const SolverOptionRoles roles{
            { "solvers", "/Problem/Solvers" },
            { "flow", "/Problem/Solvers/*[@name='flow']" },
            { "mechanics", "/Problem/Solvers/*[@name='mechanics']" },
            { "poromechanics", "/Problem/Solvers/*[@name='poromechanics']" },
            { "poromechanicsNonlinear", "/Problem/Solvers/"
                                        "*[@name='poromechanics']/"
                                        "NonlinearSolverParameters" },
            { "poromechanicsLinear", "/Problem/Solvers/"
                                     "*[@name='poromechanics']/"
                                     "LinearSolverParameters" },
            { "nonlinear", "/Problem/Solvers/*/NonlinearSolverParameters" },
            { "linear", "/Problem/Solvers/*/LinearSolverParameters" },
            { "mesh", "/Problem/Mesh/VTKMesh" },
            { "tpfa", "/Problem/NumericalMethods/FiniteVolume/"
                      "TwoPointFluxApproximation" },
            { "fluid", "/Problem/Constitutive/*[@name='fluid']" },
            { "events", "/Problem/Events" },
            { "solverEvent",
                "/Problem/Events/PeriodicEvent[@name='solverApplications']" },
            { "vtk", "/Problem/Outputs/VTK" },
        };
        return roles;
    }

    SimulatorSolverOptions geos_solver_options()
    {
        return { "geos", "GEOS", "[GeosSimulator]",
            geos_solver_option_roles() };
    }

    absl::Span< const SolverOptionDefault > geos_solver_parameters(
        GEOS_SOLVER_PHYSICS physics, bool multiphase )
    {
        if( physics == GEOS_SOLVER_PHYSICS::mechanics )
        {
            return MECHANICS_PARAMETERS;
        }
        if( physics == GEOS_SOLVER_PHYSICS::poromechanics )
        {
            if( multiphase )
            {
                return MULTIPHASE_POROMECHANICS_PARAMETERS;
            }
            return SINGLE_PHASE_POROMECHANICS_PARAMETERS;
        }
        if( multiphase )
        {
            return MULTIPHASE_FLOW_PARAMETERS;
        }
        return SINGLE_PHASE_FLOW_PARAMETERS;
    }

    std::string_view geos_solver_parameters_element( std::string_view role )
    {
        for( const auto& [element_role, element] : SOLVER_PARAMETERS_ELEMENTS )
        {
            if( element_role == role )
            {
                return element;
            }
        }
        throw OpenGeodeGeosciencesIOModelException{ nullptr,
            OpenGeodeException::TYPE::internal,
            "[geos_solver_parameters_element] No solver parameters element "
            "for role ",
            role };
    }

    std::vector< SolverOptionDefault > geos_solver_option_defaults(
        const SimulationDescription& simulation )
    {
        if( simulation.flow == SIMULATION_FLOW::none && !simulation.mechanics )
        {
            return {};
        }
        const auto physics =
            simulation.flow == SIMULATION_FLOW::none
                ? GEOS_SOLVER_PHYSICS::mechanics
                : ( simulation.mechanics ? GEOS_SOLVER_PHYSICS::poromechanics
                                         : GEOS_SOLVER_PHYSICS::flow );
        const auto parameters = geos_solver_parameters(
            physics, simulation.flow == SIMULATION_FLOW::multiphase );
        return { parameters.begin(), parameters.end() };
    }

    std::optional< double > geos_isothermal_temperature(
        const PhysicalProblem& problem )
    {
        std::optional< double > temperature;
        for( const auto& [condition_id, initial_condition] :
            problem.initial_conditions() )
        {
            const auto* condition =
                dynamic_cast< const UniformInitialCondition* >(
                    initial_condition.get() );
            if( condition == nullptr || !condition->temperature()
                || ( temperature
                     && temperature.value()
                            != condition->temperature().value() ) )
            {
                return std::nullopt;
            }
            temperature = condition->temperature();
        }
        return temperature;
    }

    std::optional< double > geos_default_boundary_temperature(
        const PhysicalProblem& problem,
        const ModelBoundaryConditions& boundary_conditions )
    {
        if( !boundary_conditions.has_pressure
            || boundary_conditions.has_temperature || problem.thermal()
            || !is_multiphase( problem ) )
        {
            return std::nullopt;
        }
        return geos_isothermal_temperature( problem );
    }

    std::string geos_source_term_name( const SourceTerm& source_term )
    {
        return absl::StrCat(
            "sourceFlux_", source_term.well, "_", source_term.component );
    }
} // namespace geode::internal
