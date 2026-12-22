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

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <variant>
#include <vector>

#include <absl/algorithm/container.h>
#include <absl/container/flat_hash_set.h>
#include <absl/strings/match.h>
#include <absl/strings/str_cat.h>
#include <absl/strings/str_join.h>
#include <absl/strings/str_split.h>

#include <geode/basic/attribute_manager.hpp>
#include <geode/basic/constant_attribute.hpp>
#include <geode/basic/logger.hpp>
#include <geode/basic/range.hpp>
#include <geode/tests_config.hpp>

#include <geode/mesh/core/solid_mesh.hpp>
#include <geode/mesh/core/surface_mesh.hpp>

#include <geode/model/mixin/core/block.hpp>
#include <geode/model/mixin/core/physical_properties.hpp>
#include <geode/model/mixin/core/surface.hpp>
#include <geode/model/representation/builder/brep_builder.hpp>
#include <geode/model/representation/core/brep.hpp>
#include <geode/model/representation/io/brep_input.hpp>

#include <geode/geosciences/simulation/builder/physical_problem_builder.hpp>
#include <geode/geosciences/simulation/core/flow_model.hpp>
#include <geode/geosciences/simulation/core/fluid.hpp>
#include <geode/geosciences/simulation/core/initial_condition.hpp>
#include <geode/geosciences/simulation/core/material.hpp>
#include <geode/geosciences/simulation/core/physical_problem.hpp>
#include <geode/geosciences/simulation/core/saturation_functions.hpp>
#include <geode/geosciences/simulation/core/schedule.hpp>
#include <geode/geosciences/simulation/core/solid_mechanics.hpp>
#include <geode/geosciences/simulation/core/thermal_parameters.hpp>
#include <geode/geosciences/simulation/helpers/simulation_catalog.hpp>
#include <geode/geosciences/simulation/helpers/simulation_checker.hpp>
#include <geode/geosciences/simulation/helpers/simulator.hpp>

#include <geode/geosciences_io/model/common.hpp>
#include <geode/geosciences_io/model/helpers/geos_simulator.hpp>
#include <geode/geosciences_io/model/helpers/ogs_simulator.hpp>

namespace
{
    using Parameters = std::vector< geode::ParameterDescription >;

    constexpr std::string_view GEOS{ "geos" };
    constexpr std::string_view OGS{ "ogs" };

    void check( bool condition, std::string_view message )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            condition, "[Test] ", message );
    }

    std::string pair_name(
        std::string_view simulator, std::string_view simulation )
    {
        return absl::StrCat( simulator, " ", simulation );
    }

    // Calls visitor on every parameter of the tree, nested ones included
    template < typename Visitor >
    void visit( const Parameters& parameters, const Visitor& visitor )
    {
        for( const auto& parameter : parameters )
        {
            visitor( parameter );
            for( const auto& option : parameter.options )
            {
                visit( option.parameters, visitor );
            }
        }
    }

    const geode::ParameterDescription* find(
        const Parameters& parameters, std::string_view name )
    {
        const geode::ParameterDescription* found{ nullptr };
        visit( parameters, [&found, name]( const auto& parameter ) {
            if( parameter.name == name )
            {
                found = &parameter;
            }
        } );
        return found;
    }

    bool has( const Parameters& parameters, std::string_view name )
    {
        return find( parameters, name ) != nullptr;
    }

    const geode::ParameterDescription& get(
        const Parameters& parameters, std::string_view name )
    {
        const auto* parameter = find( parameters, name );
        check( parameter != nullptr, absl::StrCat( "No parameter ", name ) );
        return *parameter;
    }

    bool is_mandatory( const Parameters& parameters, std::string_view name )
    {
        const auto* parameter = find( parameters, name );
        return parameter != nullptr && parameter->mandatory;
    }

    std::vector< std::string > options(
        const Parameters& parameters, std::string_view name )
    {
        std::vector< std::string > result;
        for( const auto& option : get( parameters, name ).options )
        {
            result.push_back( std::get< std::string >( option.value ) );
        }
        return result;
    }

    std::string first_option(
        const Parameters& parameters, std::string_view name )
    {
        const auto values = options( parameters, name );
        check( !values.empty(), absl::StrCat( name, " has no option" ) );
        return values.front();
    }

    bool has_option( const Parameters& parameters,
        std::string_view name,
        std::string_view value )
    {
        return absl::c_linear_search( options( parameters, name ), value );
    }

    // --- Review checks over every supported pair ---

    bool has_value_type(
        const geode::ParameterValue& value, geode::PARAMETER_VALUE_TYPE type )
    {
        switch( type )
        {
            case geode::PARAMETER_VALUE_TYPE::boolean:
                return std::holds_alternative< bool >( value );
            case geode::PARAMETER_VALUE_TYPE::integer:
                return std::holds_alternative< std::int64_t >( value );
            case geode::PARAMETER_VALUE_TYPE::number:
                return std::holds_alternative< double >( value );
            case geode::PARAMETER_VALUE_TYPE::string:
                return std::holds_alternative< std::string >( value );
            case geode::PARAMETER_VALUE_TYPE::vector3:
                return std::holds_alternative< std::array< double, 3 > >(
                    value );
            case geode::PARAMETER_VALUE_TYPE::scalar_or_vector3:
                return std::holds_alternative< double >( value )
                       || std::holds_alternative< std::array< double, 3 > >(
                           value );
        }
        return false;
    }

    bool is_within( const geode::ParameterDescription& parameter, double value )
    {
        if( const auto& minimum = parameter.minimum )
        {
            if( value < minimum->value
                || ( !minimum->inclusive && value == minimum->value ) )
            {
                return false;
            }
        }
        if( const auto& maximum = parameter.maximum )
        {
            if( value > maximum->value
                || ( !maximum->inclusive && value == maximum->value ) )
            {
                return false;
            }
        }
        return true;
    }

    bool is_default_within( const geode::ParameterDescription& parameter )
    {
        const auto& value = parameter.default_value.value();
        if( const auto* number = std::get_if< double >( &value ) )
        {
            return is_within( parameter, *number );
        }
        if( const auto* integer = std::get_if< std::int64_t >( &value ) )
        {
            return is_within( parameter, static_cast< double >( *integer ) );
        }
        if( const auto* vector =
                std::get_if< std::array< double, 3 > >( &value ) )
        {
            return absl::c_all_of( *vector, [&parameter]( double component ) {
                return is_within( parameter, component );
            } );
        }
        if( const auto* list = std::get_if< std::vector< double > >( &value ) )
        {
            return absl::c_all_of( *list, [&parameter]( double number ) {
                return is_within( parameter, number );
            } );
        }
        if( const auto* integers =
                std::get_if< std::vector< std::int64_t > >( &value ) )
        {
            return absl::c_all_of( *integers, [&parameter](
                                                  std::int64_t integer ) {
                return is_within( parameter, static_cast< double >( integer ) );
            } );
        }
        return true;
    }

    // The default of a list parameter is a list of numbers or of integers
    bool has_default_type( const geode::ParameterDescription& parameter )
    {
        const auto& value = parameter.default_value.value();
        if( !parameter.is_list )
        {
            return has_value_type( value, parameter.value_type );
        }
        if( parameter.value_type == geode::PARAMETER_VALUE_TYPE::number )
        {
            return std::holds_alternative< std::vector< double > >( value );
        }
        if( parameter.value_type == geode::PARAMETER_VALUE_TYPE::integer )
        {
            return std::holds_alternative< std::vector< std::int64_t > >(
                value );
        }
        return false;
    }

    void check_parameter(
        const geode::ParameterDescription& parameter, std::string_view pair )
    {
        const auto subject = absl::StrCat( pair, " ", parameter.name );
        check( !parameter.description.empty(),
            absl::StrCat( subject, " has no description" ) );
        if( !parameter.options.empty() && !parameter.is_list
            && parameter.default_value )
        {
            check( absl::c_any_of( parameter.options,
                       [&parameter]( const geode::ParameterOption& option ) {
                           return option.value
                                  == parameter.default_value.value();
                       } ),
                absl::StrCat( subject, " default is not one of its options" ) );
        }
        for( const auto& option : parameter.options )
        {
            check( has_value_type( option.value, parameter.value_type ),
                absl::StrCat( subject, " has an option of the wrong type" ) );
        }
        if( !parameter.default_value )
        {
            return;
        }
        check( has_default_type( parameter ),
            absl::StrCat( subject, " default does not match its value type" ) );
        check( is_default_within( parameter ),
            absl::StrCat( subject, " default is out of its bounds" ) );
    }

    // Unique names, valid defaults, and every parameter with options in the
    // default list keeps an option
    void check_parameters( const Parameters& parameters,
        const Parameters& defaults,
        std::string_view pair )
    {
        check( !parameters.empty(), absl::StrCat( pair, " has no parameter" ) );
        absl::flat_hash_set< std::string > names;
        visit( parameters, [&names, &defaults, pair]( const auto& parameter ) {
            check( names.insert( parameter.name ).second,
                absl::StrCat( pair, " lists ", parameter.name, " twice" ) );
            check_parameter( parameter, pair );
            const auto* original = find( defaults, parameter.name );
            check( original == nullptr || original->options.empty()
                       || !parameter.options.empty(),
                absl::StrCat( pair, " ", parameter.name, " has no option" ) );
        } );
    }

    bool is_solver_option( const geode::ParameterDescription& parameter )
    {
        return parameter.group == geode::PARAMETER_GROUP::simulator_parameters;
    }

    // The solver options come last: optional problem parameters named
    // "<role>/<name>" with a default (of their type, see check_parameter)
    void check_solver_options(
        const Parameters& parameters, std::string_view pair )
    {
        const auto first = absl::c_find_if( parameters, is_solver_option );
        check( first != parameters.end(),
            absl::StrCat( pair, " should have solver options" ) );
        check( std::all_of( first, parameters.end(), is_solver_option ),
            absl::StrCat( pair, " solver options should come last" ) );
        for( auto parameter = first; parameter != parameters.end();
            ++parameter )
        {
            const auto subject = absl::StrCat( pair, " ", parameter->name );
            const std::vector< std::string_view > parts =
                absl::StrSplit( parameter->name, '/' );
            check( parts.size() == 2 && !parts[0].empty() && !parts[1].empty(),
                absl::StrCat( subject, " should be named <role>/<name>" ) );
            check( parameter->target == geode::PARAMETER_TARGET::problem
                       && !parameter->mandatory
                       && parameter->default_value.has_value(),
                absl::StrCat( subject,
                    " should be an optional problem parameter with "
                    "a default" ) );
        }
    }

    // A default as the text of a solver option
    std::string option_text( const geode::ParameterValue& value )
    {
        if( const auto* text = std::get_if< std::string >( &value ) )
        {
            return *text;
        }
        if( const auto* integer = std::get_if< std::int64_t >( &value ) )
        {
            return absl::StrCat( *integer );
        }
        if( const auto* number = std::get_if< double >( &value ) )
        {
            return absl::StrCat( *number );
        }
        if( const auto* integers =
                std::get_if< std::vector< std::int64_t > >( &value ) )
        {
            return absl::StrJoin( *integers, " " );
        }
        if( const auto* numbers =
                std::get_if< std::vector< double > >( &value ) )
        {
            return absl::StrJoin( *numbers, " " );
        }
        check( false, "Solver option default of an unexpected type" );
        return {};
    }

    // Every solver option of the catalogue, set to its default
    void set_solver_options( geode::PhysicalProblem& problem,
        std::string_view simulator,
        const Parameters& parameters )
    {
        geode::PhysicalProblemBuilder builder{ problem };
        for( const auto& parameter : parameters )
        {
            if( is_solver_option( parameter ) )
            {
                builder.set_solver_option( simulator, parameter.name,
                    option_text( parameter.default_value.value() ) );
            }
        }
    }

    // --- Minimal problem built from the parameters of a pair ---

    geode::PHASE phase( std::string_view name )
    {
        for( const auto candidate :
            { geode::PHASE::oil, geode::PHASE::gas, geode::PHASE::water } )
        {
            if( geode::phase_name( candidate ) == name )
            {
                return candidate;
            }
        }
        check( false, absl::StrCat( "Unknown phase ", name ) );
        return geode::PHASE::water;
    }

    // DeadOilFluid: the first non-water phase option and water
    std::shared_ptr< geode::DeadOilFluid > dead_oil(
        const Parameters& parameters )
    {
        std::vector< geode::PHASE > phases;
        for( const auto& name : options( parameters, "fluid_phases" ) )
        {
            if( name != "water" )
            {
                phases.push_back( phase( name ) );
                break;
            }
        }
        phases.push_back( geode::PHASE::water );
        std::vector< geode::FluidComponent > components;
        std::vector< geode::HydrocarbonPvtTable > tables;
        for( const auto fluid_phase : phases )
        {
            components.push_back(
                { std::string{ geode::phase_name( fluid_phase ) }, 0.1 } );
            if( fluid_phase == geode::PHASE::water )
            {
                continue;
            }
            geode::HydrocarbonPvtTable table;
            table.phase = fluid_phase;
            table.pressures = { 1e5, 1e8 };
            table.formation_volume_factors = { 1., 1. };
            table.viscosities = { 1e-3, 1e-3 };
            tables.push_back( std::move( table ) );
        }
        return std::make_shared< geode::DeadOilFluid >( phases,
            std::move( components ), std::vector< double >{ 800., 1000. },
            std::move( tables ), geode::WaterPvt{ 1e5, 1., 0., 1e-3 } );
    }

    std::shared_ptr< geode::FluidModel > fluid(
        const Parameters& parameters, bool thermal )
    {
        const auto type = first_option( parameters, "fluid_type" );
        if( type == geode::SinglePhaseFluid::type_name_static() )
        {
            std::optional< geode::FluidThermalProperties > fluid_thermal;
            if( thermal )
            {
                fluid_thermal = geode::FluidThermalProperties{ 4180., 0., 0. };
            }
            return std::make_shared< geode::SinglePhaseFluid >(
                std::vector< geode::PHASE >{ geode::PHASE::water },
                std::vector< geode::FluidComponent >{ { "water", 0.018 } },
                1000., 1e-3, 0., 0., 1e5, fluid_thermal );
        }
        if( type == geode::DeadOilFluid::type_name_static() )
        {
            return dead_oil( parameters );
        }
        check( type == geode::Co2BrineFluid::type_name_static(),
            absl::StrCat( "No minimal fluid of type ", type ) );
        return std::make_shared< geode::Co2BrineFluid >(
            std::vector< geode::PHASE >{
                geode::PHASE::gas, geode::PHASE::water },
            std::vector< geode::FluidComponent >{
                { "co2", 0.044 }, { "water", 0.018 } },
            geode::CO2_BRINE_CORRELATION::phillips, 0.,
            geode::ValidityRange{ 1e5, 7.5e7, 1e5 },
            geode::ValidityRange{ 285., 395., 5. } );
    }

    std::shared_ptr< geode::RelativePermeability > relative_permeability(
        const Parameters& parameters, absl::Span< const geode::PHASE > phases )
    {
        const auto type =
            first_option( parameters, "relative_permeability_type" );
        check(
            type == geode::BrooksCoreyRelativePermeability::type_name_static(),
            absl::StrCat( "No minimal relative permeability of type ", type ) );
        return std::make_shared< geode::BrooksCoreyRelativePermeability >(
            std::vector< geode::PHASE >{ phases.begin(), phases.end() },
            std::vector< double >( phases.size(), 0.1 ),
            std::vector< double >( phases.size(), 2. ),
            std::vector< double >( phases.size(), 1. ) );
    }

    // Positive entry pressures: OGS needs a positive water entry pressure
    std::shared_ptr< geode::CapillaryPressure > capillary_pressure(
        const Parameters& parameters, absl::Span< const geode::PHASE > phases )
    {
        const auto type = first_option( parameters, "capillary_pressure_type" );
        check( type == geode::BrooksCoreyCapillaryPressure::type_name_static(),
            absl::StrCat( "No minimal capillary pressure of type ", type ) );
        return std::make_shared< geode::BrooksCoreyCapillaryPressure >(
            std::vector< geode::PHASE >{ phases.begin(), phases.end() },
            std::vector< double >( phases.size(), 0.1 ),
            std::vector< double >( phases.size(), 5000. ),
            std::vector< double >( phases.size(), 2. ) );
    }

    geode::Material material( const Parameters& parameters,
        const geode::SimulationDescription& simulation,
        absl::Span< const geode::PHASE > phases )
    {
        geode::Material rock;
        rock.name = "rock";
        rock.porosity = 0.2;
        rock.permeability = std::array< double, 3 >{ 1e-13, 1e-13, 1e-13 };
        if( !simulation.mechanics )
        {
            rock.pore_compressibility = 1e-9;
            rock.reference_pressure = 1e7;
        }
        if( simulation.flow == geode::SIMULATION_FLOW::multiphase )
        {
            rock.relative_permeability =
                relative_permeability( parameters, phases );
            if( is_mandatory( parameters, "capillary_pressure_type" ) )
            {
                rock.capillary_pressure =
                    capillary_pressure( parameters, phases );
            }
        }
        if( simulation.thermal )
        {
            rock.thermal = geode::RockThermalProperties{ 2e6, { 2., 2., 2. } };
        }
        return rock;
    }

    void add_flow( geode::PhysicalProblem& problem,
        const Parameters& parameters,
        const geode::SimulationDescription& simulation )
    {
        geode::PhysicalProblemBuilder builder{ problem };
        const auto multiphase =
            simulation.flow == geode::SIMULATION_FLOW::multiphase;
        std::shared_ptr< geode::FlowModel > flow;
        if( multiphase )
        {
            flow = std::make_shared< geode::MultiphaseFlow >();
        }
        else
        {
            flow = std::make_shared< geode::SinglePhaseFlow >();
        }
        flow->set_fluid( fluid( parameters, simulation.thermal ) );
        builder.set_flow( flow );
        const auto phases = problem.fluid().phases();
        builder.add_material( material( parameters, simulation, phases ) );
        std::optional< double > temperature;
        if( is_mandatory( parameters, "initial_temperature" ) )
        {
            temperature = 300.;
        }
        std::vector< double > composition;
        if( multiphase )
        {
            composition = { 0.1, 0.9 };
        }
        builder.add_initial_condition(
            std::make_shared< geode::UniformInitialCondition >(
                std::vector< geode::uuid >{}, 1e7, temperature,
                std::move( composition ) ) );
    }

    geode::PhysicalProblem minimal_problem(
        const geode::SimulationDescription& simulation,
        const Parameters& parameters,
        const geode::BRep& model )
    {
        geode::PhysicalProblem problem;
        geode::PhysicalProblemBuilder builder{ problem };
        builder.set_name( "catalog" );
        builder.set_model_id( model.id() );
        if( has( parameters, "fluid_type" ) )
        {
            add_flow( problem, parameters, simulation );
        }
        if( has( parameters, "reference_temperature" ) )
        {
            builder.set_thermal( geode::ThermalParameters{ 300. } );
        }
        if( has( parameters, "solid_mechanics_law" ) )
        {
            builder.set_solid_mechanics( geode::SolidMechanics{} );
        }
        builder.set_schedule( { 0., 1e5, 1e3, std::nullopt } );
        return problem;
    }

    // --- Model properties read by the pair, set uniformly ---

    // Valid value of each property the minimal model carries
    std::optional< double > property_value( std::string_view name )
    {
        static const std::array< std::pair< std::string_view, double >, 6 >
            VALUES{ { { "bulk_modulus", 5e9 }, { "shear_modulus", 3e9 },
                { "biot_coefficient", 0.8 },
                { "thermal_expansion_coefficient", 1e-5 }, { "density", 2500. },
                { "grain_density", 2650. } } };
        for( const auto& [property, value] : VALUES )
        {
            if( property == name )
            {
                return value;
            }
        }
        return std::nullopt;
    }

    geode::PHYSICAL_PROPERTY_NAME property_name( std::string_view name )
    {
        for( const auto property :
            { geode::PHYSICAL_PROPERTY_NAME::bulk_modulus,
                geode::PHYSICAL_PROPERTY_NAME::shear_modulus,
                geode::PHYSICAL_PROPERTY_NAME::biot_coefficient,
                geode::PHYSICAL_PROPERTY_NAME::thermal_expansion_coefficient,
                geode::PHYSICAL_PROPERTY_NAME::density,
                geode::PHYSICAL_PROPERTY_NAME::grain_density } )
        {
            if( geode::physical_property_string( property ) == name )
            {
                return property;
            }
        }
        check( false, absl::StrCat( "Unknown physical property ", name ) );
        return geode::PHYSICAL_PROPERTY_NAME::porosity;
    }

    void add_block_property( geode::BRep& model,
        geode::PHYSICAL_PROPERTY_NAME property,
        double value )
    {
        const geode::uuid attribute_id;
        geode::AttributeValues< double > values;
        values.default_value = value;
        const auto name = geode::physical_property_string( property );
        for( const auto& block : model.blocks() )
        {
            block.mesh()
                .polyhedron_attribute_manager()
                .create_attribute< geode::ConstantAttribute, double >(
                    name, attribute_id, values, {} );
        }
        geode::BRepBuilder{ model }.set_physical_property(
            property, geode::Block3D::component_type_static(), attribute_id );
    }

    // Fixed displacement on the model boundary Surfaces
    void add_boundary_displacement( geode::BRep& model )
    {
        const geode::uuid attribute_id;
        geode::AttributeValues< std::array< double, 3 > > values;
        values.default_value = { 0., 0., 0. };
        const auto name = geode::physical_property_string(
            geode::PHYSICAL_PROPERTY_NAME::boundary_displacement );
        for( const auto& surface : model.surfaces() )
        {
            if( model.nb_incidences( surface.id() ) != 1 )
            {
                continue;
            }
            surface.mesh()
                .polygon_attribute_manager()
                .create_attribute< geode::ConstantAttribute,
                    std::array< double, 3 > >( name, attribute_id, values, {} );
        }
        geode::BRepBuilder{ model }.set_physical_property(
            geode::PHYSICAL_PROPERTY_NAME::boundary_displacement,
            geode::Surface3D::component_type_static(), attribute_id );
    }

    // The mandatory properties, and the densities read with the default
    // non-null gravity
    void add_properties( geode::BRep& model, const Parameters& parameters )
    {
        for( const auto& parameter : parameters )
        {
            const auto is_density = parameter.name == "density"
                                    || parameter.name == "grain_density";
            if( parameter.target == geode::PARAMETER_TARGET::problem
                || !( parameter.mandatory || is_density ) )
            {
                continue;
            }
            if( parameter.name == "boundary_displacement" )
            {
                add_boundary_displacement( model );
                continue;
            }
            check( parameter.target == geode::PARAMETER_TARGET::block_property,
                absl::StrCat(
                    "No minimal value of Surface property ", parameter.name ) );
            const auto value = property_value( parameter.name );
            check( value.has_value(), absl::StrCat( "No minimal value of "
                                                    "Block property ",
                                          parameter.name ) );
            add_block_property(
                model, property_name( parameter.name ), value.value() );
        }
    }

    geode::BRep load_picasso()
    {
        const auto filename =
            absl::StrCat( geode::DATA_PATH, "picasso.og_brep" );
        return geode::load_one( geode::load_brep( filename ), filename );
    }

    // --- Tests ---

    // Simulator keeping the default Simulator::parameters
    class DefaultSimulator : public geode::BRepSimulator
    {
    public:
        [[nodiscard]] absl::Span< const geode::SIMULATION >
            supported_simulations() const override
        {
            return {};
        }

        [[nodiscard]] geode::SimulationReport check(
            const geode::BRep& /*model*/,
            const geode::PhysicalProblem& /*problem*/ ) const override
        {
            return {};
        }
    };

    Parameters default_parameters(
        const geode::SimulationDescription& simulation )
    {
        return DefaultSimulator{}.parameters( simulation );
    }

    const geode::BRepSimulator& simulator_of( std::string_view key )
    {
        static const geode::BRepGeosSimulator geos;
        static const geode::BRepOgsSimulator ogs;
        if( key == GEOS )
        {
            return geos;
        }
        check( key == OGS, absl::StrCat( "Unknown simulator ", key ) );
        return ogs;
    }

    Parameters simulator_parameters(
        std::string_view simulator, geode::SIMULATION simulation )
    {
        return simulator_of( simulator )
            .parameters( geode::simulation_description( simulation ) );
    }

    bool supports( std::string_view simulator, geode::SIMULATION simulation )
    {
        return absl::c_linear_search(
            simulator_of( simulator ).supported_simulations(), simulation );
    }

    Parameters pair_parameters( std::string_view simulator,
        const geode::SimulationDescription& simulation )
    {
        if( supports( simulator, simulation.type ) )
        {
            return simulator_parameters( simulator, simulation.type );
        }
        return default_parameters( simulation );
    }

    void check_pair( std::string_view simulator,
        const geode::SimulationDescription& simulation )
    {
        const auto pair =
            pair_name( simulator, geode::simulation_name( simulation.type ) );
        const auto parameters = pair_parameters( simulator, simulation );
        auto model = load_picasso();
        add_properties( model, parameters );
        auto problem = minimal_problem( simulation, parameters, model );
        set_solver_options( problem, simulator, parameters );
        check( geode::simulation_of( problem ) == simulation.type,
            absl::StrCat( pair, " minimal problem is not a ",
                geode::simulation_name( simulation.type ), " problem" ) );
        const auto report = simulator_of( simulator ).check( model, problem );
        if( supports( simulator, simulation.type ) )
        {
            check( report.is_simulable(),
                absl::StrCat( pair, " minimal problem should be simulable:\n",
                    report.string() ) );
        }
        else
        {
            check( report.nb_errors() > 0,
                absl::StrCat( pair, " minimal problem should be refused" ) );
        }
        check( !absl::StrContains( report.string(), "with a known role" ),
            absl::StrCat( pair,
                " checker should know every solver option of "
                "the catalogue:\n",
                report.string() ) );
    }

    void check_simulator( std::string_view key )
    {
        for( const auto simulation :
            simulator_of( key ).supported_simulations() )
        {
            static_cast< void >( geode::simulation_description( simulation ) );
        }
    }

    void test_review_checks()
    {
        for( const std::string_view simulator : { GEOS, OGS } )
        {
            for( const auto& simulation : geode::simulations() )
            {
                if( !supports( simulator, simulation.type ) )
                {
                    continue;
                }
                const auto pair = pair_name(
                    simulator, geode::simulation_name( simulation.type ) );
                const auto parameters =
                    simulator_parameters( simulator, simulation.type );
                check_parameters(
                    parameters, default_parameters( simulation ), pair );
                check_solver_options( parameters, pair );
            }
        }
    }

    void test_simulators()
    {
        check_simulator( GEOS );
        check_simulator( OGS );
        for( const auto& simulation : geode::simulations() )
        {
            check( supports( GEOS, simulation.type ),
                absl::StrCat( "GEOS should support ",
                    geode::simulation_name( simulation.type ) ) );
        }
        for( const auto simulation : { geode::SIMULATION::single_phase_flow,
                 geode::SIMULATION::thermal_single_phase_flow,
                 geode::SIMULATION::multiphase_flow,
                 geode::SIMULATION::solid_mechanics,
                 geode::SIMULATION::poromechanics,
                 geode::SIMULATION::thermal_poromechanics } )
        {
            check( supports( OGS, simulation ),
                absl::StrCat( "OGS should support ",
                    geode::simulation_name( simulation ) ) );
        }
        for( const auto simulation :
            { geode::SIMULATION::thermal_multiphase_flow,
                geode::SIMULATION::multiphase_poromechanics,
                geode::SIMULATION::thermal_multiphase_poromechanics } )
        {
            check( !supports( OGS, simulation ),
                absl::StrCat( "OGS should not support ",
                    geode::simulation_name( simulation ) ) );
        }
    }

    void test_geos_adjustments()
    {
        const auto thermal_multiphase = simulator_parameters(
            "geos", geode::SIMULATION::thermal_multiphase_flow );
        check( options( thermal_multiphase, "fluid_type" )
                   == std::vector< std::string >{ "Co2BrineFluid" },
            "GEOS thermal multiphase fluid should be Co2BrineFluid only" );
        check( !has( thermal_multiphase, "heat_source_powers" ),
            "GEOS should have no heat source" );
        check( !has( thermal_multiphase, "source_times" )
                   && !has( thermal_multiphase, "source_rates" ),
            "GEOS thermal simulations should have no source term" );
        check(
            absl::StrContains(
                get( thermal_multiphase, "boundary_temperature" ).description,
                "boundary pressure" ),
            "GEOS thermal boundary temperature should mention the boundary "
            "pressure" );
        const auto multiphase =
            simulator_parameters( "geos", geode::SIMULATION::multiphase_flow );
        check( has_option( multiphase, "fluid_type", "DeadOilFluid" ),
            "GEOS isothermal multiphase should keep DeadOilFluid" );
        check( has( multiphase, "source_times" )
                   && has( multiphase, "source_rates" ),
            "GEOS isothermal flows should keep source terms" );
        const auto& temperature = get( multiphase, "initial_temperature" );
        check( temperature.mandatory
                   && absl::StrContains( temperature.description, "same" ),
            "GEOS isothermal multiphase needs the same initial temperature "
            "everywhere" );
        check( !has( simulator_parameters(
                         "geos", geode::SIMULATION::thermal_single_phase_flow ),
                   "heat_source_name" ),
            "GEOS thermal single phase should have no heat source" );
        check( has_option( simulator_parameters( "geos",
                               geode::SIMULATION::multiphase_poromechanics ),
                   "fluid_type", "DeadOilFluid" ),
            "GEOS multiphase poromechanics should keep DeadOilFluid" );
    }

    void test_ogs_adjustments()
    {
        const auto multiphase =
            simulator_parameters( "ogs", geode::SIMULATION::multiphase_flow );
        check( options( multiphase, "fluid_type" )
                   == std::vector< std::string >{ "DeadOilFluid" },
            "OGS multiphase fluid should be DeadOilFluid only" );
        check( options( multiphase, "fluid_phases" )
                   == std::vector< std::string >{ "oil", "water" },
            "OGS multiphase phases should be oil and water" );
        check( get( multiphase, "capillary_pressure_type" ).mandatory,
            "OGS multiphase should need a capillary pressure" );
        check( absl::StrContains(
                   get( multiphase, "material_permeability" ).description,
                   "isotropic" ),
            "OGS multiphase permeability should be isotropic" );
        check( !has( multiphase, "source_well" ),
            "OGS multiphase should have no source term" );
        check( get( multiphase, "capillary_pressure_phases" ).mandatory,
            "OGS multiphase should need the capillary pressure phases" );
        check( options( multiphase, "relative_permeability_phases" )
                   == std::vector< std::string >{ "oil", "water" },
            "OGS relative permeability phases should be oil and water" );
        check( !has( multiphase, "boundary_gas_fraction" )
                   && !has( multiphase, "boundary_oil_fraction" )
                   && has( multiphase, "boundary_water_fraction" ),
            "OGS multiphase should only have a boundary water fraction" );
        check( !has( multiphase, "boundary_temperature" )
                   && !has( multiphase, "output_restart" ),
            "OGS should have no boundary temperature without temperature, "
            "nor restart" );
        const auto thm = simulator_parameters(
            "ogs", geode::SIMULATION::thermal_poromechanics );
        const auto& grain_density = get( thm, "grain_density" );
        check( grain_density.mandatory && grain_density.minimum
                   && !grain_density.minimum->inclusive,
            "OGS THM should need a positive grain density" );
        check( has( thm, "heat_source_powers" )
                   && has( thm, "boundary_temperature" ),
            "OGS thermal simulations should keep heat sources and boundary "
            "temperatures" );
        check( absl::StrContains( get( thm, "convergence/reltols" ).description,
                   "PerComponentDeltaX" ),
            "OGS THM reltols should name its convergence criterion" );
        check( !get( simulator_parameters(
                         "ogs", geode::SIMULATION::poromechanics ),
                   "grain_density" )
                   .mandatory,
            "OGS HM should not need a grain density" );
        const auto single_phase =
            simulator_parameters( "ogs", geode::SIMULATION::single_phase_flow );
        check( has( single_phase, "source_times" )
                   && has( single_phase, "source_rates" ),
            "OGS single phase flow should keep source terms" );
        check(
            absl::StrContains( get( single_phase, "source_times" ).description,
                "also written at each rate change" ),
            "OGS should tell that the rate changes add results" );
        const auto& reltol = get( single_phase, "convergence/reltol" );
        check( absl::StrContains( reltol.description, "DeltaX" )
                   && !absl::StrContains(
                       reltol.description, "PerComponentDeltaX" ),
            "OGS LIQUID_FLOW reltol should name its convergence criterion" );
        check( absl::StrContains(
                   get( single_phase, "time_stepping/multiplier" ).description,
                   "max_time_step" ),
            "OGS time stepping options should depend on the max time step" );
    }

    void test_consistency()
    {
        for( const std::string_view simulator : { GEOS, OGS } )
        {
            for( const auto& simulation : geode::simulations() )
            {
                check_pair( simulator, simulation );
            }
        }
    }
} // namespace

// parameters() does not check that the simulation is supported: it must not
// throw for any simulation of the catalogue
void test_parameters_of_every_simulation()
{
    const geode::BRepGeosSimulator geos;
    const geode::BRepOgsSimulator ogs;
    for( const auto& simulation : geode::simulations() )
    {
        for( const auto* simulator :
            { static_cast< const geode::BRepSimulator* >( &geos ),
                static_cast< const geode::BRepSimulator* >( &ogs ) } )
        {
            try
            {
                static_cast< void >( simulator->parameters( simulation ) );
            }
            catch( const geode::OpenGeodeException& exception )
            {
                check( false, absl::StrCat( "parameters of ",
                                  geode::simulation_name( simulation.type ),
                                  " should not throw: ", exception.what() ) );
            }
        }
    }
}

int main()
{
    try
    {
        geode::OpenGeodeGeosciencesIOModelLibrary::initialize();
        test_simulators();
        test_parameters_of_every_simulation();
        test_review_checks();
        test_geos_adjustments();
        test_ogs_adjustments();
        test_consistency();
        geode::Logger::info( "TEST SUCCESS" );
        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
