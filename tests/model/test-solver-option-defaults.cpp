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

#include <cstdint>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

#include <absl/algorithm/container.h>
#include <absl/container/flat_hash_set.h>
#include <absl/strings/str_cat.h>
#include <absl/strings/str_split.h>

#include <geode/basic/logger.hpp>
#include <geode/basic/range.hpp>

#include <geode/geosciences/simulation/helpers/simulation_catalog.hpp>
#include <geode/geosciences/simulation/helpers/simulator.hpp>

#include <geode/geosciences_io/model/common.hpp>
#include <geode/geosciences_io/model/helpers/geos_simulator.hpp>
#include <geode/geosciences_io/model/helpers/ogs_simulator.hpp>

namespace
{
    using geode::PARAMETER_VALUE_TYPE;
    using geode::ParameterValue;
    using Parameters = std::vector< geode::ParameterDescription >;
    using Integers = std::vector< std::int64_t >;
    using Numbers = std::vector< double >;

    void check( bool condition, std::string_view message )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            condition, "[Test] ", message );
    }

    const geode::BRepSimulator& simulator_of( std::string_view key )
    {
        static const geode::BRepGeosSimulator geos;
        static const geode::BRepOgsSimulator ogs;
        if( key == "geos" )
        {
            return geos;
        }
        check( key == "ogs", "Unknown simulator" );
        return ogs;
    }

    // The solver option parameters the catalogue lists for a pair, with the
    // defaults the writer of the simulator uses
    Parameters solver_parameters(
        std::string_view simulator, geode::SIMULATION simulation )
    {
        Parameters result;
        for( auto& parameter : simulator_of( simulator )
                 .parameters( geode::simulation_description( simulation ) ) )
        {
            if( parameter.group
                == geode::PARAMETER_GROUP::simulator_parameters )
            {
                result.push_back( std::move( parameter ) );
            }
        }
        return result;
    }

    const geode::ParameterDescription* find(
        const Parameters& parameters, std::string_view key )
    {
        const auto parameter = absl::c_find_if(
            parameters, [key]( const geode::ParameterDescription& candidate ) {
                return candidate.name == key;
            } );
        return parameter == parameters.end() ? nullptr : &*parameter;
    }

    void check_default( const Parameters& parameters,
        std::string_view pair,
        std::string_view key,
        const ParameterValue& expected )
    {
        const auto* parameter = find( parameters, key );
        check(
            parameter != nullptr, absl::StrCat( pair, " should list ", key ) );
        check( parameter->default_value == expected,
            absl::StrCat( pair, " ", key, " has the wrong default" ) );
    }

    void check_missing( const Parameters& parameters,
        std::string_view pair,
        std::string_view key )
    {
        check( find( parameters, key ) == nullptr,
            absl::StrCat( pair, " should not list ", key ) );
    }

    // The default of an option is a value of its type, a list for a list
    bool has_declared_type( const geode::ParameterDescription& parameter )
    {
        const auto& value = parameter.default_value.value();
        switch( parameter.value_type )
        {
            case PARAMETER_VALUE_TYPE::string:
                return !parameter.is_list
                       && std::holds_alternative< std::string >( value );
            case PARAMETER_VALUE_TYPE::integer:
                return parameter.is_list
                           ? std::holds_alternative< Integers >( value )
                           : std::holds_alternative< std::int64_t >( value );
            case PARAMETER_VALUE_TYPE::number:
                return parameter.is_list
                           ? std::holds_alternative< Numbers >( value )
                           : std::holds_alternative< double >( value );
            default:
                return false;
        }
    }

    // Each option is named "<role>/<name>", appears once, and has a default
    // of its type
    void check_options( const Parameters& parameters, std::string_view pair )
    {
        check( !parameters.empty(),
            absl::StrCat( pair, " should have solver option defaults" ) );
        absl::flat_hash_set< std::string > keys;
        for( const auto& parameter : parameters )
        {
            const auto subject = absl::StrCat( pair, " ", parameter.name );
            const std::vector< std::string_view > parts =
                absl::StrSplit( parameter.name, '/' );
            check( parts.size() == 2 && !parts[0].empty() && !parts[1].empty(),
                absl::StrCat( subject, " should be <role>/<name>" ) );
            check( keys.insert( parameter.name ).second,
                absl::StrCat( subject, " is listed twice" ) );
            check( parameter.default_value.has_value()
                       && has_declared_type( parameter ),
                absl::StrCat( subject, " should have a default of its type" ) );
        }
    }

    bool same_options( const Parameters& lhs, const Parameters& rhs )
    {
        if( lhs.size() != rhs.size() )
        {
            return false;
        }
        for( const auto index : geode::Indices{ lhs } )
        {
            if( lhs[index].name != rhs[index].name
                || lhs[index].value_type != rhs[index].value_type
                || lhs[index].is_list != rhs[index].is_list
                || lhs[index].default_value != rhs[index].default_value )
            {
                return false;
            }
        }
        return true;
    }

    void test_geos_defaults()
    {
        for( const auto& simulation : geode::simulations() )
        {
            check_options( solver_parameters( "geos", simulation.type ),
                absl::StrCat(
                    "geos ", geode::simulation_name( simulation.type ) ) );
        }
        const auto single_phase =
            solver_parameters( "geos", geode::SIMULATION::single_phase_flow );
        const std::string_view flow{ "geos single_phase_flow" };
        check_default( single_phase, flow, "nonlinear/newtonTol", 1e-6 );
        check_default(
            single_phase, flow, "nonlinear/newtonMaxIter", std::int64_t{ 15 } );
        check_default( single_phase, flow, "nonlinear/maxTimeStepCuts",
            std::int64_t{ 10 } );
        check_default(
            single_phase, flow, "linear/solverType", std::string{ "gmres" } );
        check_default( single_phase, flow, "linear/preconditionerType",
            std::string{ "amg" } );
        check_missing( single_phase, flow, "linear/krylovTol" );
        check( single_phase.size() == 5,
            "GEOS single_phase_flow should list 5 defaults" );
        check( same_options( solver_parameters( "geos",
                                 geode::SIMULATION::thermal_single_phase_flow ),
                   single_phase ),
            "GEOS thermal_single_phase_flow should have the defaults of "
            "single_phase_flow" );

        const auto multiphase =
            solver_parameters( "geos", geode::SIMULATION::multiphase_flow );
        const std::string_view two_phase{ "geos multiphase_flow" };
        check_default( multiphase, two_phase, "linear/solverType",
            std::string{ "fgmres" } );
        check_default( multiphase, two_phase, "linear/preconditionerType",
            std::string{ "mgr" } );
        check_default( multiphase, two_phase, "linear/krylovTol", 1e-5 );
        check_default( multiphase, two_phase, "nonlinear/maxTimeStepCuts",
            std::int64_t{ 10 } );

        const auto mechanics =
            solver_parameters( "geos", geode::SIMULATION::solid_mechanics );
        const std::string_view solid{ "geos solid_mechanics" };
        check_default( mechanics, solid, "nonlinear/newtonTol", 1e-6 );
        check_default(
            mechanics, solid, "nonlinear/newtonMaxIter", std::int64_t{ 15 } );
        check_missing( mechanics, solid, "nonlinear/maxTimeStepCuts" );
        check_default(
            mechanics, solid, "linear/solverType", std::string{ "gmres" } );
        check_default( mechanics, solid, "linear/preconditionerType",
            std::string{ "amg" } );
        check_default( mechanics, solid, "linear/krylovTol", 1e-8 );

        const auto poromechanics =
            solver_parameters( "geos", geode::SIMULATION::poromechanics );
        const std::string_view coupled{ "geos poromechanics" };
        check_default(
            poromechanics, coupled, "poromechanicsNonlinear/newtonTol", 1e-6 );
        check_default( poromechanics, coupled,
            "poromechanicsNonlinear/newtonMaxIter", std::int64_t{ 15 } );
        check_default( poromechanics, coupled,
            "poromechanicsNonlinear/maxTimeStepCuts", std::int64_t{ 10 } );
        check_default( poromechanics, coupled, "poromechanicsLinear/solverType",
            std::string{ "fgmres" } );
        check_default( poromechanics, coupled,
            "poromechanicsLinear/preconditionerType", std::string{ "mgr" } );
        check_default(
            poromechanics, coupled, "poromechanicsLinear/krylovTol", 1e-8 );
        check_missing( poromechanics, coupled, "nonlinear/newtonTol" );
        check_missing( poromechanics, coupled, "linear/solverType" );

        check_default(
            solver_parameters(
                "geos", geode::SIMULATION::thermal_multiphase_poromechanics ),
            "geos thermal_multiphase_poromechanics",
            "poromechanicsLinear/krylovTol", 1e-5 );
    }

    void test_ogs_defaults()
    {
        for( const auto simulation :
            simulator_of( "ogs" ).supported_simulations() )
        {
            check_options( solver_parameters( "ogs", simulation ),
                absl::StrCat( "ogs ", geode::simulation_name( simulation ) ) );
        }

        const auto liquid_flow =
            solver_parameters( "ogs", geode::SIMULATION::single_phase_flow );
        const std::string_view flow{ "ogs single_phase_flow" };
        check_default(
            liquid_flow, flow, "nonlinear/type", std::string{ "Picard" } );
        check_default(
            liquid_flow, flow, "nonlinear/max_iter", std::int64_t{ 20 } );
        check_default( liquid_flow, flow, "convergence/reltol", 1e-10 );
        check_missing( liquid_flow, flow, "convergence/reltols" );
        check_default( liquid_flow, flow, "linear/solver_type",
            std::string{ "SparseLU" } );
        check_default( liquid_flow, flow, "time_stepping/number_iterations",
            Integers{ 1, 4, 10 } );
        check_default( liquid_flow, flow, "time_stepping/multiplier",
            Numbers{ 2, 1, 0.5 } );
        check_missing( liquid_flow, flow, "time_stepping/type" );
        check_missing( liquid_flow, flow, "time_stepping/initial_dt" );

        const auto ht = solver_parameters(
            "ogs", geode::SIMULATION::thermal_single_phase_flow );
        const std::string_view thermal{ "ogs thermal_single_phase_flow" };
        check_default( ht, thermal, "nonlinear/type", std::string{ "Picard" } );
        check_default( ht, thermal, "nonlinear/max_iter", std::int64_t{ 50 } );
        check_default(
            ht, thermal, "convergence/reltols", Numbers{ 1e-10, 1e-10 } );
        check_missing( ht, thermal, "convergence/abstols" );

        const auto two_phase =
            solver_parameters( "ogs", geode::SIMULATION::multiphase_flow );
        const std::string_view multiphase{ "ogs multiphase_flow" };
        check_default(
            two_phase, multiphase, "nonlinear/type", std::string{ "Newton" } );
        check_default(
            two_phase, multiphase, "nonlinear/max_iter", std::int64_t{ 60 } );
        check_default( two_phase, multiphase, "convergence/abstols",
            Numbers{ 1e-5, 1e-5 } );
        check_default( two_phase, multiphase, "convergence/reltols",
            Numbers{ 1e-8, 1e-6 } );
        check_default( two_phase, multiphase, "time_stepping/number_iterations",
            Integers{ 1, 4, 10 } );

        const auto small_deformation =
            solver_parameters( "ogs", geode::SIMULATION::solid_mechanics );
        const std::string_view solid{ "ogs solid_mechanics" };
        check_default( small_deformation, solid, "nonlinear/type",
            std::string{ "Newton" } );
        check_default( small_deformation, solid, "nonlinear/max_iter",
            std::int64_t{ 50 } );
        check_default( small_deformation, solid, "convergence/abstols",
            Numbers( 3, 1e-15 ) );
        check_default( small_deformation, solid, "convergence/reltols",
            Numbers( 3, 1e-10 ) );
        check_default( small_deformation, solid,
            "time_stepping/number_iterations", Integers{ 5, 8, 15 } );
        check_default( small_deformation, solid, "time_stepping/multiplier",
            Numbers{ 2, 1, 0.5 } );

        const auto hm =
            solver_parameters( "ogs", geode::SIMULATION::poromechanics );
        const std::string_view coupled{ "ogs poromechanics" };
        check_default( hm, coupled, "nonlinear/max_iter", std::int64_t{ 50 } );
        check_default(
            hm, coupled, "convergence/abstols", Numbers( 4, 1e-15 ) );
        check_default(
            hm, coupled, "convergence/reltols", Numbers( 4, 1e-10 ) );
        check_default( hm, coupled, "time_stepping/number_iterations",
            Integers{ 5, 8, 15 } );
        check_default(
            hm, coupled, "time_stepping/multiplier", Numbers{ 2, 1, 0.5 } );
        check_default(
            hm, coupled, "linear/solver_type", std::string{ "SparseLU" } );

        const auto thm = solver_parameters(
            "ogs", geode::SIMULATION::thermal_poromechanics );
        const std::string_view thermal_coupled{ "ogs thermal_poromechanics" };
        check_default(
            thm, thermal_coupled, "convergence/abstols", Numbers( 5, 1e-15 ) );
        check_default(
            thm, thermal_coupled, "convergence/reltols", Numbers( 5, 1e-10 ) );
        check_default( thm, thermal_coupled, "linear/solver_type",
            std::string{ "SparseLU" } );
    }
} // namespace

int main()
{
    try
    {
        geode::OpenGeodeGeosciencesIOModelLibrary::initialize();
        test_geos_defaults();
        test_ogs_defaults();
        geode::Logger::info( "TEST SUCCESS" );
        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
