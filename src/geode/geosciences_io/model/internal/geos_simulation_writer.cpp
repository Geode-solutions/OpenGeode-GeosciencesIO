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

#include <geode/geosciences_io/model/internal/geos_simulation_writer.hpp>

#include <array>
#include <functional>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include <pugixml.hpp>

#include <absl/algorithm/container.h>
#include <absl/strings/str_cat.h>

#include <geode/basic/logger.hpp>
#include <geode/basic/pimpl_impl.hpp>
#include <geode/basic/range.hpp>

#include <geode/geometry/vector.hpp>

#include <geode/geosciences/simulation/core/flow_model.hpp>
#include <geode/geosciences/simulation/core/fluid.hpp>
#include <geode/geosciences/simulation/core/initial_condition.hpp>
#include <geode/geosciences/simulation/core/material.hpp>
#include <geode/geosciences/simulation/core/physical_problem.hpp>
#include <geode/geosciences/simulation/core/saturation_functions.hpp>
#include <geode/geosciences/simulation/core/schedule.hpp>
#include <geode/geosciences/simulation/core/solver_options.hpp>
#include <geode/geosciences/simulation/core/source_term.hpp>

#include <geode/geosciences_io/model/internal/geos_deck_context.hpp>
#include <geode/geosciences_io/model/internal/geos_simulation_rules.hpp>
#include <geode/geosciences_io/model/internal/geos_xml.hpp>
#include <geode/geosciences_io/model/internal/simulation_regions.hpp>
#include <geode/geosciences_io/model/internal/simulation_xml.hpp>
#include <geode/geosciences_io/model/internal/source_term_schedule.hpp>

namespace
{
    constexpr auto FLUID_MODEL_NAME = "fluid";
    constexpr auto FLOW_SOLVER_NAME = "flow";
    constexpr auto MECHANICS_SOLVER_NAME = "mechanics";
    constexpr auto POROMECHANICS_SOLVER_NAME = "poromechanics";
    constexpr auto TPFA_NAME = "tpfa";
    constexpr auto FINITE_ELEMENT_NAME = "FE1";
    constexpr auto NULL_SOLID_NAME = "nullSolid";
    constexpr auto ELASTIC_SOLID_NAME = "solid";
    constexpr auto VTK_OUTPUT_NAME = "vtkOutput";
    constexpr auto RESTART_OUTPUT_NAME = "restartOutput";

    std::vector< std::string > geos_phase_names(
        absl::Span< const geode::PHASE > phases )
    {
        std::vector< std::string > names;
        names.reserve( phases.size() );
        for( const auto phase : phases )
        {
            names.emplace_back( geode::phase_name( phase ) );
        }
        return names;
    }

    // Per-phase values given in the law phase order, reordered in the fluid
    // phase order expected by GEOS
    std::vector< double > in_fluid_phase_order(
        absl::Span< const geode::PHASE > law_phases,
        absl::Span< const double > values,
        absl::Span< const geode::PHASE > fluid_phases )
    {
        std::vector< double > ordered;
        ordered.reserve( fluid_phases.size() );
        for( const auto phase : fluid_phases )
        {
            const auto* const law_phase = absl::c_find( law_phases, phase );
            ordered.push_back( values[static_cast< size_t >(
                law_phase - law_phases.begin() )] );
        }
        return ordered;
    }

    std::vector< std::string > component_names( const geode::FluidModel& fluid )
    {
        std::vector< std::string > names;
        for( const auto& component : fluid.components() )
        {
            names.push_back( component.name );
        }
        return names;
    }

    std::vector< double > component_molar_weights(
        const geode::FluidModel& fluid )
    {
        std::vector< double > weights;
        for( const auto& component : fluid.components() )
        {
            weights.push_back( component.molar_weight );
        }
        return weights;
    }

    std::string source_rate_table_name( const geode::SourceTerm& source )
    {
        return absl::StrCat(
            "sourceRate_", source.well, "_", source.component );
    }

    std::string pvt_table_name( geode::PHASE phase, std::string_view quantity )
    {
        return absl::StrCat(
            "pvt_", geode::phase_name( phase ), "_", quantity );
    }

    pugi::xml_node add_named_child( pugi::xml_node& parent,
        std::string_view element,
        std::string_view name )
    {
        auto node = parent.append_child( std::string{ element }.c_str() );
        geode::internal::set_attribute( node, "name", name );
        return node;
    }

    pugi::xml_node add_field_specification( pugi::xml_node& parent,
        std::string_view name,
        std::string_view region_name,
        std::string_view field_name )
    {
        auto node = add_named_child( parent, "FieldSpecification", name );
        geode::internal::set_attribute( node, "initialCondition", "1" );
        geode::internal::set_attribute( node, "setNames", "{ all }" );
        geode::internal::set_attribute( node, "objectPath",
            absl::StrCat( "ElementRegions/", region_name ) );
        geode::internal::set_attribute( node, "fieldName", field_name );
        return node;
    }
} // namespace

namespace geode::internal
{
    struct GeosTableFunction
    {
        std::string name;
        std::vector< double > coordinates;
        std::vector< double > values;
    };

    struct GeosPorosityGroup
    {
        double compressibility{ 0 };
        double reference_pressure{ 0 };
        double default_porosity{ 0 };
    };

    class GeosSimulationWriter::Impl
    {
    public:
        Impl( const PhysicalProblem& problem,
            const GeosDeckContext& context,
            const RegionAssignment& materials,
            const RegionAssignment& initial_conditions )
            : problem_( problem ),
              context_( context ),
              materials_( ordered_materials( problem ) ),
              conditions_( ordered_initial_conditions( problem ) ),
              material_of_region_( assigned_items( materials ) ),
              condition_of_region_( assigned_items( initial_conditions ) )
        {
            if( !problem_.has_flow() )
            {
                build_mechanics_imported_fields();
                return;
            }
            build_porosity_groups();
            build_permeability_groups();
            build_imported_fields();
            build_tables();
            if( is_poromechanics() )
            {
                build_mechanics_imported_fields();
                build_poromechanics_imported_fields();
            }
        }

        [[nodiscard]] absl::Span< const GeosImportedField >
            imported_fields() const
        {
            return imported_fields_;
        }

        void write_physics( pugi::xml_node& problem_node ) const
        {
            auto solvers = problem_node.append_child( "Solvers" );
            const auto& gravity = problem_.gravity();
            set_attribute( solvers, "gravityVector",
                geos_array( { gravity.value( 0 ), gravity.value( 1 ),
                    gravity.value( 2 ) } ) );
            if( !problem_.has_flow() )
            {
                write_mechanics_solver( solvers );
                auto numerical_methods =
                    problem_node.append_child( "NumericalMethods" );
                write_finite_elements( numerical_methods );
                write_mechanics_element_regions( problem_node );
                write_mechanics_constitutive( problem_node );
                return;
            }
            if( is_poromechanics() )
            {
                write_poromechanics_solver( solvers );
                write_mechanics_solver( solvers );
            }
            write_flow_solver( solvers );
            auto numerical_methods =
                problem_node.append_child( "NumericalMethods" );
            if( is_poromechanics() )
            {
                write_finite_elements( numerical_methods );
            }
            auto finite_volume =
                numerical_methods.append_child( "FiniteVolume" );
            add_named_child(
                finite_volume, "TwoPointFluxApproximation", TPFA_NAME );
            write_element_regions( problem_node );
            write_constitutive( problem_node );
        }

        void write_initial_conditions(
            pugi::xml_node& field_specifications ) const
        {
            if( !problem_.has_flow() )
            {
                return;
            }
            for( const auto& region : context_.regions.solid_regions )
            {
                const auto* condition =
                    dynamic_cast< const UniformInitialCondition* >(
                        &conditions_[condition_of_region_[region.id]].get() );
                write_uniform_condition(
                    field_specifications, *condition, region.name );
            }
        }

        void write_source_terms( pugi::xml_node& field_specifications ) const
        {
            for( const auto& [source_id, source] : problem_.source_terms() )
            {
                if( !has_perforated_cells( source ) )
                {
                    Logger::warning( "[GeosSimulator] Source term of well ",
                        source.well,
                        " is not exported: the well perforates no model "
                        "cell." );
                    continue;
                }
                auto node = add_named_child( field_specifications, "SourceFlux",
                    geos_source_term_name( source ) );
                set_attribute( node, "objectPath", "ElementRegions" );
                set_attribute(
                    node, "setNames", absl::StrCat( "{ ", source.well, " }" ) );
                if( is_multiphase() )
                {
                    set_attribute( node, "component",
                        absl::StrCat( component_index( source.component ) ) );
                }
                // GEOS source fluxes are positive when producing
                if( !has_rate_schedule( source ) )
                {
                    set_real_attribute(
                        node, "scale", -source.rates.front().rate );
                    continue;
                }
                set_real_attribute( node, "scale", -1. );
                set_attribute(
                    node, "functionName", source_rate_table_name( source ) );
            }
        }

        [[nodiscard]] bool has_functions() const
        {
            return !tables_.empty()
                   || absl::c_any_of(
                       problem_.source_terms(), [this]( const auto& source ) {
                           return has_rate_table( source.second );
                       } );
        }

        void write_functions( pugi::xml_node& functions ) const
        {
            for( const auto& table : tables_ )
            {
                auto node =
                    add_named_child( functions, "TableFunction", table.name );
                set_attribute(
                    node, "coordinates", geos_array( table.coordinates ) );
                set_attribute( node, "values", geos_array( table.values ) );
            }
            write_source_rate_tables( functions );
        }

        void write_events_and_outputs( pugi::xml_node& problem_node ) const
        {
            const auto& schedule = problem_.schedule();
            auto events = problem_node.append_child( "Events" );
            set_real_attribute( events, "minTime", schedule.start_time );
            set_real_attribute( events, "maxTime", schedule.end_time );
            // GEOS runs the events of a cycle in order: outputs must come
            // before the solver to write the state at their own time
            write_output_events( events );
            write_rate_change_events( events );
            auto solver_event = add_named_child(
                events, "PeriodicEvent", "solverApplications" );
            set_attribute( solver_event, "target",
                absl::StrCat( "/Solvers/", solver_name() ) );
            if( schedule.max_time_step )
            {
                set_real_attribute( solver_event, "maxEventDt",
                    schedule.max_time_step.value() );
            }
            write_outputs( problem_node );
        }

        void apply_solver_options( pugi::xml_node& problem_node ) const
        {
            geode::internal::apply_solver_options( problem_node, problem_,
                geos_solver_options(),
                []( pugi::xml_node& node, std::string_view name,
                    std::string_view value ) {
                    set_attribute( node, name, value );
                } );
        }

    private:
        [[nodiscard]] const FluidModel& fluid() const
        {
            return problem_.fluid();
        }

        [[nodiscard]] index_t component_index(
            std::string_view component_name ) const
        {
            const auto& components = fluid().components();
            return static_cast< index_t >( std::distance( components.begin(),
                absl::c_find_if( components,
                    [component_name]( const FluidComponent& component ) {
                        return component.name == component_name;
                    } ) ) );
        }

        [[nodiscard]] bool is_multiphase() const
        {
            return dynamic_cast< const MultiphaseFlow* >( &problem_.flow() )
                   != nullptr;
        }

        [[nodiscard]] bool is_thermal() const
        {
            return problem_.thermal().has_value();
        }

        [[nodiscard]] bool is_poromechanics() const
        {
            return problem_.has_flow() && problem_.solid_mechanics();
        }

        // Solver run by the events
        [[nodiscard]] std::string_view solver_name() const
        {
            if( is_poromechanics() )
            {
                return POROMECHANICS_SOLVER_NAME;
            }
            return problem_.has_flow() ? FLOW_SOLVER_NAME
                                       : MECHANICS_SOLVER_NAME;
        }

        [[nodiscard]] static std::vector< index_t > assigned_items(
            const RegionAssignment& assignment )
        {
            std::vector< index_t > items;
            items.reserve( assignment.region_items.size() );
            for( const auto& item : assignment.region_items )
            {
                items.push_back( item.value() );
            }
            return items;
        }

        void build_porosity_groups()
        {
            for( const Material& material : materials_ )
            {
                const GeosPorosityGroup group{ material.pore_compressibility,
                    material.reference_pressure,
                    material.porosity.value_or(
                        context_.mean_porosity.value_or( 0 ) ) };
                material_porosity_group_.push_back( porosity_group( group ) );
            }
        }

        index_t porosity_group( const GeosPorosityGroup& group )
        {
            const auto imported = context_.porosity_array.has_value();
            for( const auto group_id : Indices{ porosity_groups_ } )
            {
                const auto& existing = porosity_groups_[group_id];
                if( existing.compressibility == group.compressibility
                    && existing.reference_pressure == group.reference_pressure
                    && ( imported
                         || existing.default_porosity
                                == group.default_porosity ) )
                {
                    return group_id;
                }
            }
            porosity_groups_.push_back( group );
            return static_cast< index_t >( porosity_groups_.size() - 1 );
        }

        void build_permeability_groups()
        {
            for( const Material& material : materials_ )
            {
                const auto components =
                    context_.permeability_array
                        ? material.permeability.value_or(
                              context_.mean_permeability.value_or(
                                  std::array< double, 3 >{ 0, 0, 0 } ) )
                        : material.permeability.value();
                material_permeability_group_.push_back(
                    permeability_group( components ) );
            }
        }

        index_t permeability_group( const std::array< double, 3 >& components )
        {
            if( context_.permeability_array && !permeability_groups_.empty() )
            {
                return 0;
            }
            for( const auto group_id : Indices{ permeability_groups_ } )
            {
                if( permeability_groups_[group_id] == components )
                {
                    return group_id;
                }
            }
            permeability_groups_.push_back( components );
            return static_cast< index_t >( permeability_groups_.size() - 1 );
        }

        void build_imported_fields()
        {
            if( context_.permeability_array )
            {
                const auto& permeability = context_.permeability_array.value();
                imported_fields_.push_back( { permeability, permeability.name,
                    "permeability_0_permeability" } );
            }
            if( !context_.porosity_array )
            {
                return;
            }
            // Each porosity model imports its own copy of the porosity array
            const auto& porosity = context_.porosity_array.value();
            for( const auto group_id : Indices{ porosity_groups_ } )
            {
                imported_fields_.push_back( { porosity,
                    porosity_groups_.size() == 1
                        ? porosity.name
                        : absl::StrCat( porosity.name, "_", group_id ),
                    absl::StrCat(
                        "porosity_", group_id, "_referencePorosity" ) } );
            }
        }

        void build_mechanics_imported_fields()
        {
            for( const auto& [property, geos_field] :
                { std::pair{ &context_.bulk_modulus, "bulkModulus" },
                    std::pair{ &context_.shear_modulus, "shearModulus" },
                    std::pair{ &context_.density, "density" },
                    std::pair{ &context_.thermal_expansion,
                        "thermalExpansionCoefficient" } } )
            {
                if( !property->has_value() )
                {
                    continue;
                }
                import_field( property->value().array,
                    absl::StrCat( ELASTIC_SOLID_NAME, "_", geos_field ) );
            }
            if( context_.initial_stress )
            {
                import_field( context_.initial_stress.value(),
                    absl::StrCat( ELASTIC_SOLID_NAME, "_stress" ) );
            }
        }

        // Each Biot porosity model imports its own grain bulk modulus and
        // thermal expansion
        void build_poromechanics_imported_fields()
        {
            for( const auto group_id : Indices{ porosity_groups_ } )
            {
                import_field( context_.grain_bulk_modulus->array,
                    absl::StrCat(
                        "porosity_", group_id, "_grainBulkModulus" ) );
                if( context_.thermal_expansion )
                {
                    import_field( context_.thermal_expansion->array,
                        absl::StrCat( "porosity_", group_id,
                            "_thermalExpansionCoefficient" ) );
                }
            }
        }

        // GEOS imports a VTU array once: arrays imported several times are
        // copied under another name
        void import_field( const GeosCellArray& array, std::string geos_name )
        {
            const auto is_imported = absl::c_any_of(
                imported_fields_, [&array]( const GeosImportedField& field ) {
                    return field.vtu_name == array.name;
                } );
            auto vtu_name = is_imported
                                ? absl::StrCat( array.name, "_", geos_name )
                                : array.name;
            imported_fields_.push_back(
                { array, std::move( vtu_name ), std::move( geos_name ) } );
        }

        void build_tables()
        {
            if( const auto* dead_oil =
                    dynamic_cast< const DeadOilFluid* >( &fluid() ) )
            {
                build_dead_oil_tables( *dead_oil );
            }
            if( !is_multiphase() )
            {
                return;
            }
            for( const Material& material : materials_ )
            {
                build_saturation_tables( material );
            }
        }

        void build_dead_oil_tables( const DeadOilFluid& fluid_model )
        {
            for( const auto phase : fluid_model.phases() )
            {
                for( const auto& table : fluid_model.hydrocarbon_pvt() )
                {
                    if( table.phase != phase )
                    {
                        continue;
                    }
                    tables_.push_back( { pvt_table_name( phase, "fvf" ),
                        table.pressures, table.formation_volume_factors } );
                    tables_.push_back( { pvt_table_name( phase, "visc" ),
                        table.pressures, table.viscosities } );
                }
            }
        }

        void build_saturation_tables( const Material& material )
        {
            if( const auto* relperm =
                    dynamic_cast< const TableRelativePermeability* >(
                        material.relative_permeability.get() ) )
            {
                const auto tables = relperm->tables();
                const auto& table = tables.front();
                tables_.push_back( { absl::StrCat( "relperm_", material.name,
                                         "_wetting" ),
                    table.wetting_kr.saturations, table.wetting_kr.values } );
                tables_.push_back(
                    { absl::StrCat( "relperm_", material.name, "_non_wetting" ),
                        table.non_wetting_kr.saturations,
                        table.non_wetting_kr.values } );
            }
            if( !material.capillary_pressure )
            {
                return;
            }
            if( const auto* capillary =
                    dynamic_cast< const TableCapillaryPressure* >(
                        material.capillary_pressure.get() ) )
            {
                const auto tables = capillary->tables();
                const auto& table = tables.front();
                tables_.push_back(
                    { absl::StrCat( "cappres_", material.name, "_pc" ),
                        table.pressure.saturations, table.pressure.values } );
            }
        }

        [[nodiscard]] std::vector< std::string > region_names() const
        {
            std::vector< std::string > names;
            for( const auto& region : context_.regions.solid_regions )
            {
                names.push_back( region.name );
            }
            return names;
        }

        void write_flow_solver( pugi::xml_node& solvers ) const
        {
            auto solver = add_named_child( solvers,
                is_multiphase() ? "CompositionalMultiphaseFVM"
                                : "SinglePhaseFVM",
                FLOW_SOLVER_NAME );
            set_attribute( solver, "logLevel", "1" );
            set_attribute( solver, "discretization", TPFA_NAME );
            set_attribute(
                solver, "targetRegions", geos_names( region_names() ) );
            const auto temperature =
                is_thermal() ? problem_.thermal()->reference_temperature
                             : geos_isothermal_temperature( problem_ );
            if( temperature )
            {
                set_real_attribute(
                    solver, "temperature", temperature.value() );
            }
            if( const auto* multiphase =
                    dynamic_cast< const MultiphaseFlow* >( &problem_.flow() ) )
            {
                set_attribute( solver, "useMass",
                    multiphase->basis() == COMPOSITION_BASIS::mass ? "1"
                                                                   : "0" );
            }
            if( is_thermal() )
            {
                set_attribute( solver, "isThermal", "1" );
            }
            set_real_attribute(
                solver, "initialDt", problem_.schedule().initial_time_step );
            write_solver_parameters( solver, GEOS_SOLVER_PHYSICS::flow );
        }

        void write_mechanics_solver( pugi::xml_node& solvers ) const
        {
            auto solver = add_named_child(
                solvers, "SolidMechanicsLagrangianFEM", MECHANICS_SOLVER_NAME );
            set_attribute( solver, "logLevel", "1" );
            set_attribute( solver, "timeIntegrationOption", "QuasiStatic" );
            set_attribute( solver, "discretization", FINITE_ELEMENT_NAME );
            set_attribute(
                solver, "targetRegions", geos_names( region_names() ) );
            set_real_attribute(
                solver, "initialDt", problem_.schedule().initial_time_step );
            write_solver_parameters( solver, GEOS_SOLVER_PHYSICS::mechanics );
        }

        // Fully implicit: GEOS uses the initial time step and the solver
        // parameters of the coupled solver, not those of its sub-solvers
        void write_poromechanics_solver( pugi::xml_node& solvers ) const
        {
            auto solver = add_named_child( solvers,
                is_multiphase() ? "MultiphasePoromechanics"
                                : "SinglePhasePoromechanics",
                POROMECHANICS_SOLVER_NAME );
            set_attribute( solver, "logLevel", "1" );
            set_attribute( solver, "solidSolverName", MECHANICS_SOLVER_NAME );
            set_attribute( solver, "flowSolverName", FLOW_SOLVER_NAME );
            set_attribute(
                solver, "targetRegions", geos_names( region_names() ) );
            if( is_thermal() )
            {
                set_attribute( solver, "isThermal", "1" );
            }
            set_real_attribute(
                solver, "initialDt", problem_.schedule().initial_time_step );
            write_solver_parameters(
                solver, GEOS_SOLVER_PHYSICS::poromechanics );
        }

        // Each parameter goes to the solver child of its role
        void write_solver_parameters(
            pugi::xml_node& solver, GEOS_SOLVER_PHYSICS physics ) const
        {
            const auto multiphase =
                physics != GEOS_SOLVER_PHYSICS::mechanics && is_multiphase();
            for( const auto& parameter :
                geos_solver_parameters( physics, multiphase ) )
            {
                const std::string element{ geos_solver_parameters_element(
                    parameter.role ) };
                auto node = solver.child( element.c_str() );
                if( !node )
                {
                    node = solver.append_child( element.c_str() );
                }
                set_attribute( node, parameter.name, parameter.text );
            }
        }

        void write_finite_elements( pugi::xml_node& numerical_methods ) const
        {
            auto finite_elements =
                numerical_methods.append_child( "FiniteElements" );
            auto space = add_named_child(
                finite_elements, "FiniteElementSpace", FINITE_ELEMENT_NAME );
            set_attribute( space, "order", "1" );
        }

        [[nodiscard]] std::vector< std::string > material_list(
            const Material& material ) const
        {
            std::vector< std::string > materials{ FLUID_MODEL_NAME,
                absl::StrCat( "rock_", material.name ) };
            if( is_multiphase() )
            {
                materials.push_back(
                    absl::StrCat( "relperm_", material.name ) );
                if( material.capillary_pressure )
                {
                    materials.push_back(
                        absl::StrCat( "cappres_", material.name ) );
                }
            }
            if( is_thermal() )
            {
                materials.push_back(
                    absl::StrCat( "thermalCond_", material.name ) );
            }
            return materials;
        }

        void write_element_regions( pugi::xml_node& problem_node ) const
        {
            auto regions = problem_node.append_child( "ElementRegions" );
            for( const auto& region : context_.regions.solid_regions )
            {
                add_comment( regions,
                    absl::StrCat( region.name, ": ", region.component_name,
                        " (", region.component_id.string(), ")" ) );
                auto node = add_named_child(
                    regions, "CellElementRegion", region.name );
                set_attribute(
                    node, "cellBlocks", absl::StrCat( "{ ", region.id, " }" ) );
                const Material& material =
                    materials_[material_of_region_[region.id]];
                set_attribute( node, "materialList",
                    geos_names( material_list( material ) ) );
            }
        }

        void write_mechanics_element_regions(
            pugi::xml_node& problem_node ) const
        {
            auto regions = problem_node.append_child( "ElementRegions" );
            for( const auto& region : context_.regions.solid_regions )
            {
                add_comment( regions,
                    absl::StrCat( region.name, ": ", region.component_name,
                        " (", region.component_id.string(), ")" ) );
                auto node = add_named_child(
                    regions, "CellElementRegion", region.name );
                set_attribute(
                    node, "cellBlocks", absl::StrCat( "{ ", region.id, " }" ) );
                set_attribute( node, "materialList",
                    absl::StrCat( "{ ", ELASTIC_SOLID_NAME, " }" ) );
            }
        }

        void write_mechanics_constitutive( pugi::xml_node& problem_node ) const
        {
            auto constitutive = problem_node.append_child( "Constitutive" );
            write_elastic_solid( constitutive );
        }

        // Imported cell properties override the defaults, set to their means
        void write_elastic_solid( pugi::xml_node& constitutive ) const
        {
            auto solid = add_named_child(
                constitutive, "ElasticIsotropic", ELASTIC_SOLID_NAME );
            set_real_attribute( solid, "defaultDensity",
                context_.density ? context_.density->mean : 0. );
            set_real_attribute(
                solid, "defaultBulkModulus", context_.bulk_modulus->mean );
            set_real_attribute(
                solid, "defaultShearModulus", context_.shear_modulus->mean );
            if( context_.thermal_expansion )
            {
                set_real_attribute( solid, "defaultDrainedLinearTEC",
                    context_.thermal_expansion->mean );
            }
        }

        void write_constitutive( pugi::xml_node& problem_node ) const
        {
            auto constitutive = problem_node.append_child( "Constitutive" );
            write_fluid( constitutive );
            if( is_poromechanics() )
            {
                write_elastic_solid( constitutive );
            }
            else
            {
                add_named_child( constitutive, "NullModel", NULL_SOLID_NAME );
            }
            write_porosity_models( constitutive );
            write_permeability_models( constitutive );
            for( const auto material_id : Indices{ materials_ } )
            {
                write_material( constitutive, material_id );
            }
        }

        void write_fluid( pugi::xml_node& constitutive ) const
        {
            if( const auto* single_phase =
                    dynamic_cast< const SinglePhaseFluid* >( &fluid() ) )
            {
                write_single_phase_fluid( constitutive, *single_phase );
            }
            else if( const auto* dead_oil =
                         dynamic_cast< const DeadOilFluid* >( &fluid() ) )
            {
                write_dead_oil_fluid( constitutive, *dead_oil );
            }
            else if( const auto* co2_brine =
                         dynamic_cast< const Co2BrineFluid* >( &fluid() ) )
            {
                write_co2_brine_fluid( constitutive, *co2_brine );
            }
        }

        void write_single_phase_fluid( pugi::xml_node& constitutive,
            const SinglePhaseFluid& fluid_model ) const
        {
            auto node = add_named_child( constitutive,
                is_thermal() ? "ThermalCompressibleSinglePhaseFluid"
                             : "CompressibleSinglePhaseFluid",
                FLUID_MODEL_NAME );
            set_real_attribute(
                node, "defaultDensity", fluid_model.reference_density() );
            set_real_attribute(
                node, "defaultViscosity", fluid_model.reference_viscosity() );
            set_real_attribute(
                node, "referenceDensity", fluid_model.reference_density() );
            set_real_attribute(
                node, "referenceViscosity", fluid_model.reference_viscosity() );
            set_real_attribute(
                node, "referencePressure", fluid_model.reference_pressure() );
            set_real_attribute(
                node, "compressibility", fluid_model.compressibility() );
            set_real_attribute(
                node, "viscosibility", fluid_model.viscosibility() );
            if( is_thermal() && fluid_model.thermal() )
            {
                const auto& thermal = fluid_model.thermal().value();
                set_real_attribute( node, "referenceTemperature",
                    problem_.thermal()->reference_temperature );
                set_real_attribute( node, "specificHeatCapacity",
                    thermal.specific_heat_capacity );
                set_real_attribute(
                    node, "thermalExpansionCoeff", thermal.thermal_expansion );
                set_real_attribute( node, "temperatureViscosityCoefficient",
                    thermal.viscosity_temperature_coefficient );
            }
        }

        void write_dead_oil_fluid( pugi::xml_node& constitutive,
            const DeadOilFluid& fluid_model ) const
        {
            auto node = add_named_child(
                constitutive, "DeadOilFluid", FLUID_MODEL_NAME );
            set_attribute( node, "phaseNames",
                geos_names( geos_phase_names( fluid_model.phases() ) ) );
            set_attribute( node, "componentNames",
                geos_names( component_names( fluid_model ) ) );
            set_attribute( node, "componentMolarWeight",
                geos_array( component_molar_weights( fluid_model ) ) );
            set_attribute( node, "surfaceDensities",
                geos_array( fluid_model.surface_densities() ) );
            std::vector< std::string > fvf_tables;
            std::vector< std::string > viscosity_tables;
            for( const auto phase : fluid_model.phases() )
            {
                if( phase == PHASE::water )
                {
                    continue;
                }
                fvf_tables.push_back( pvt_table_name( phase, "fvf" ) );
                viscosity_tables.push_back( pvt_table_name( phase, "visc" ) );
            }
            set_attribute( node, "hydrocarbonFormationVolFactorTableNames",
                geos_names( fvf_tables ) );
            set_attribute( node, "hydrocarbonViscosityTableNames",
                geos_names( viscosity_tables ) );
            if( fluid_model.water_pvt() )
            {
                write_water_pvt( node, fluid_model.water_pvt().value() );
            }
        }

        static void write_water_pvt(
            pugi::xml_node& node, const WaterPvt& water )
        {
            set_real_attribute(
                node, "waterReferencePressure", water.reference_pressure );
            set_real_attribute( node, "waterFormationVolumeFactor",
                water.formation_volume_factor );
            set_real_attribute(
                node, "waterCompressibility", water.compressibility );
            set_real_attribute( node, "waterViscosity", water.viscosity );
        }

        void write_co2_brine_fluid( pugi::xml_node& constitutive,
            const Co2BrineFluid& fluid_model ) const
        {
            const auto is_ezrokhi =
                fluid_model.correlation() == CO2_BRINE_CORRELATION::ezrokhi;
            auto node = add_named_child( constitutive,
                absl::StrCat( "CO2Brine", is_ezrokhi ? "Ezrokhi" : "Phillips",
                    is_thermal() ? "Thermal" : "", "Fluid" ),
                FLUID_MODEL_NAME );
            set_attribute( node, "phaseNames",
                geos_names( geos_phase_names( fluid_model.phases() ) ) );
            set_attribute( node, "componentNames",
                geos_names( component_names( fluid_model ) ) );
            set_attribute( node, "componentMolarWeight",
                geos_array( component_molar_weights( fluid_model ) ) );
            const auto& pressure = fluid_model.pressure_range();
            set_attribute( node, "pressureCoordinates",
                geos_array( { pressure.min, pressure.max } ) );
            set_real_attribute( node, "pressureInterval", pressure.step );
            const auto& temperature = fluid_model.temperature_range();
            set_attribute( node, "temperatureCoordinates",
                geos_array( { temperature.min, temperature.max } ) );
            set_real_attribute( node, "temperatureInterval", temperature.step );
            set_real_attribute( node, "salinity", fluid_model.salinity() );
            if( is_ezrokhi
                && !fluid_model.ezrokhi_density_coefficients().empty() )
            {
                set_attribute( node, "ezrokhiDensityCoefficients",
                    geos_array( fluid_model.ezrokhi_density_coefficients() ) );
            }
            if( is_ezrokhi
                && !fluid_model.ezrokhi_viscosity_coefficients().empty() )
            {
                set_attribute( node, "ezrokhiViscosityCoefficients",
                    geos_array(
                        fluid_model.ezrokhi_viscosity_coefficients() ) );
            }
        }

        void write_porosity_models( pugi::xml_node& constitutive ) const
        {
            for( const auto group_id : Indices{ porosity_groups_ } )
            {
                const auto& group = porosity_groups_[group_id];
                const auto name = absl::StrCat( "porosity_", group_id );
                if( is_poromechanics() )
                {
                    write_biot_porosity( constitutive, name, group );
                    continue;
                }
                auto node =
                    add_named_child( constitutive, "PressurePorosity", name );
                set_real_attribute(
                    node, "defaultReferencePorosity", group.default_porosity );
                set_real_attribute(
                    node, "referencePressure", group.reference_pressure );
                set_real_attribute(
                    node, "compressibility", group.compressibility );
            }
        }

        // The porosity follows the pressure and the strain of the solid
        void write_biot_porosity( pugi::xml_node& constitutive,
            std::string_view name,
            const GeosPorosityGroup& group ) const
        {
            auto node = add_named_child( constitutive, "BiotPorosity", name );
            set_real_attribute(
                node, "defaultReferencePorosity", group.default_porosity );
            set_real_attribute( node, "defaultGrainBulkModulus",
                context_.grain_bulk_modulus->mean );
            if( context_.thermal_expansion )
            {
                set_real_attribute( node, "defaultPorosityTEC",
                    context_.thermal_expansion->mean );
            }
        }

        void write_permeability_models( pugi::xml_node& constitutive ) const
        {
            for( const auto group_id : Indices{ permeability_groups_ } )
            {
                auto node =
                    add_named_child( constitutive, "ConstantPermeability",
                        absl::StrCat( "permeability_", group_id ) );
                set_attribute( node, "permeabilityComponents",
                    geos_array( permeability_groups_[group_id] ) );
            }
        }

        void write_material(
            pugi::xml_node& constitutive, index_t material_id ) const
        {
            const Material& material = materials_[material_id];
            auto rock = add_named_child( constitutive,
                is_poromechanics() ? "PorousElasticIsotropic"
                                   : "CompressibleSolidConstantPermeability",
                absl::StrCat( "rock_", material.name ) );
            set_attribute( rock, "solidModelName",
                is_poromechanics() ? ELASTIC_SOLID_NAME : NULL_SOLID_NAME );
            set_attribute( rock, "porosityModelName",
                absl::StrCat(
                    "porosity_", material_porosity_group_[material_id] ) );
            set_attribute( rock, "permeabilityModelName",
                absl::StrCat( "permeability_",
                    material_permeability_group_[material_id] ) );
            if( is_thermal() )
            {
                set_attribute( rock, "solidInternalEnergyModelName",
                    absl::StrCat( "rockEnergy_", material.name ) );
                write_rock_thermal( constitutive, material );
            }
            if( is_multiphase() )
            {
                write_relative_permeability( constitutive, material );
                write_capillary_pressure( constitutive, material );
            }
        }

        void write_rock_thermal(
            pugi::xml_node& constitutive, const Material& material ) const
        {
            const auto& thermal = material.thermal.value();
            auto energy = add_named_child( constitutive, "SolidInternalEnergy",
                absl::StrCat( "rockEnergy_", material.name ) );
            set_real_attribute( energy, "referenceVolumetricHeatCapacity",
                thermal.volumetric_heat_capacity );
            set_real_attribute( energy, "referenceTemperature",
                problem_.thermal()->reference_temperature );
            set_attribute( energy, "referenceInternalEnergy", "0" );
            const auto conductivity_name =
                absl::StrCat( "thermalCond_", material.name );
            if( is_multiphase() )
            {
                auto conductivity = add_named_child( constitutive,
                    "MultiPhaseConstantThermalConductivity",
                    conductivity_name );
                set_attribute( conductivity, "phaseNames",
                    geos_names( geos_phase_names( fluid().phases() ) ) );
                set_attribute( conductivity, "thermalConductivityComponents",
                    geos_array( thermal.thermal_conductivity ) );
                return;
            }
            auto conductivity = add_named_child( constitutive,
                "SinglePhaseThermalConductivity", conductivity_name );
            set_attribute( conductivity, "defaultThermalConductivityComponents",
                geos_array( thermal.thermal_conductivity ) );
        }

        void write_relative_permeability(
            pugi::xml_node& constitutive, const Material& material ) const
        {
            const auto name = absl::StrCat( "relperm_", material.name );
            const auto& fluid_phases = fluid().phases();
            if( const auto* brooks_corey =
                    dynamic_cast< const BrooksCoreyRelativePermeability* >(
                        material.relative_permeability.get() ) )
            {
                const auto& phases = brooks_corey->phases();
                auto node = add_named_child(
                    constitutive, "BrooksCoreyRelativePermeability", name );
                set_attribute( node, "phaseNames",
                    geos_names( geos_phase_names( fluid_phases ) ) );
                set_attribute( node, "phaseMinVolumeFraction",
                    geos_array( in_fluid_phase_order( phases,
                        brooks_corey->residual_saturations(),
                        fluid_phases ) ) );
                set_attribute( node, "phaseRelPermExponent",
                    geos_array( in_fluid_phase_order(
                        phases, brooks_corey->exponents(), fluid_phases ) ) );
                set_attribute( node, "phaseRelPermMaxValue",
                    geos_array( in_fluid_phase_order(
                        phases, brooks_corey->max_values(), fluid_phases ) ) );
                return;
            }
            auto node = add_named_child(
                constitutive, "TableRelativePermeability", name );
            set_attribute( node, "phaseNames",
                geos_names( geos_phase_names( fluid_phases ) ) );
            set_attribute( node, "wettingNonWettingRelPermTableNames",
                geos_names( { absl::StrCat( name, "_wetting" ),
                    absl::StrCat( name, "_non_wetting" ) } ) );
        }

        void write_capillary_pressure(
            pugi::xml_node& constitutive, const Material& material ) const
        {
            if( !material.capillary_pressure )
            {
                return;
            }
            const auto name = absl::StrCat( "cappres_", material.name );
            const auto& fluid_phases = fluid().phases();
            if( const auto* brooks_corey =
                    dynamic_cast< const BrooksCoreyCapillaryPressure* >(
                        material.capillary_pressure.get() ) )
            {
                const auto& phases = brooks_corey->phases();
                auto node = add_named_child(
                    constitutive, "BrooksCoreyCapillaryPressure", name );
                set_attribute( node, "phaseNames",
                    geos_names( geos_phase_names( fluid_phases ) ) );
                set_attribute( node, "phaseMinVolumeFraction",
                    geos_array( in_fluid_phase_order( phases,
                        brooks_corey->residual_saturations(),
                        fluid_phases ) ) );
                set_attribute( node, "phaseEntryPressure",
                    geos_array( in_fluid_phase_order( phases,
                        brooks_corey->entry_pressures(), fluid_phases ) ) );
                set_attribute( node, "phaseCapPressureExponentInv",
                    geos_array( in_fluid_phase_order( phases,
                        brooks_corey->pore_size_distribution_indices(),
                        fluid_phases ) ) );
                return;
            }
            auto node =
                add_named_child( constitutive, "TableCapillaryPressure", name );
            set_attribute( node, "phaseNames",
                geos_names( geos_phase_names( fluid_phases ) ) );
            set_attribute( node, "wettingNonWettingCapPressureTableName",
                absl::StrCat( name, "_pc" ) );
        }

        void write_uniform_condition( pugi::xml_node& field_specifications,
            const UniformInitialCondition& condition,
            std::string_view region_name ) const
        {
            auto pressure = add_field_specification( field_specifications,
                absl::StrCat( "initialPressure_", region_name ), region_name,
                "pressure" );
            set_real_attribute( pressure, "scale", condition.pressure() );
            if( condition.temperature() )
            {
                auto temperature =
                    add_field_specification( field_specifications,
                        absl::StrCat( "initialTemperature_", region_name ),
                        region_name, "temperature" );
                set_real_attribute(
                    temperature, "scale", condition.temperature().value() );
            }
            if( !is_multiphase() )
            {
                return;
            }
            for( const auto component_id : Indices{ condition.composition() } )
            {
                auto composition =
                    add_field_specification( field_specifications,
                        absl::StrCat( "initialComposition_",
                            fluid().components()[component_id].name, "_",
                            region_name ),
                        region_name, "globalCompFraction" );
                set_attribute(
                    composition, "component", absl::StrCat( component_id ) );
                set_real_attribute( composition, "scale",
                    condition.composition()[component_id] );
            }
        }

        [[nodiscard]] bool has_perforated_cells(
            const SourceTerm& source ) const
        {
            return absl::c_linear_search( context_.well_names, source.well );
        }

        [[nodiscard]] bool has_rate_table( const SourceTerm& source ) const
        {
            return has_rate_schedule( source )
                   && has_perforated_cells( source );
        }

        // Lower interpolation: each rate is held until the next time
        void write_source_rate_tables( pugi::xml_node& functions ) const
        {
            for( const auto& [source_id, source] : problem_.source_terms() )
            {
                if( !has_rate_table( source ) )
                {
                    continue;
                }
                const auto shifts =
                    rate_change_shifts( source.rates, problem_.schedule() );
                std::vector< double > times;
                std::vector< double > rates;
                times.reserve( source.rates.size() );
                rates.reserve( source.rates.size() );
                for( const auto step_id : Indices{ source.rates } )
                {
                    const auto& step = source.rates[step_id];
                    times.push_back( step.time + shifts[step_id] );
                    rates.push_back( step.rate );
                }
                auto node = add_named_child( functions, "TableFunction",
                    source_rate_table_name( source ) );
                set_attribute( node, "inputVarNames", "{ time }" );
                set_attribute( node, "interpolation", "lower" );
                set_attribute( node, "coordinates", geos_array( times ) );
                set_attribute( node, "values", geos_array( rates ) );
            }
        }

        // Events without target: they only end a time step at each rate
        // change, as GEOS applies a single rate to a whole step
        void write_rate_change_events( pugi::xml_node& events ) const
        {
            const auto times =
                rate_change_times( problem_, context_.well_names );
            for( const auto time_id : Indices{ times } )
            {
                auto event = add_named_child( events, "SoloEvent",
                    absl::StrCat( "rateChange_", time_id ) );
                set_real_attribute( event, "targetTime", times[time_id] );
            }
        }

        void write_output_events( pugi::xml_node& events ) const
        {
            const auto& output = problem_.output();
            const auto vtk_target =
                absl::StrCat( "/Outputs/", VTK_OUTPUT_NAME );
            if( output.frequency )
            {
                auto event =
                    add_named_child( events, "PeriodicEvent", "vtkOutputs" );
                set_real_attribute(
                    event, "timeFrequency", output.frequency.value() );
                set_attribute( event, "target", vtk_target );
            }
            for( const auto time_id : Indices{ output.times } )
            {
                auto event = add_named_child( events, "SoloEvent",
                    absl::StrCat( "vtkOutput_", time_id ) );
                set_real_attribute(
                    event, "targetTime", output.times[time_id] );
                set_attribute( event, "target", vtk_target );
            }
            const auto restart_target =
                absl::StrCat( "/Outputs/", RESTART_OUTPUT_NAME );
            if( output.restart_frequency )
            {
                auto event =
                    add_named_child( events, "PeriodicEvent", "restarts" );
                set_real_attribute(
                    event, "timeFrequency", output.restart_frequency.value() );
                // Restarts must not shorten the time steps of the run
                set_attribute( event, "targetExactTimestep", "0" );
                set_attribute( event, "target", restart_target );
            }
            if( output.restart )
            {
                auto event = add_named_child( events, "SoloEvent", "restart" );
                set_real_attribute(
                    event, "targetTime", problem_.schedule().end_time );
                set_attribute( event, "target", restart_target );
            }
        }

        void write_outputs( pugi::xml_node& problem_node ) const
        {
            const auto& output = problem_.output();
            const auto has_vtk = output.frequency || !output.times.empty();
            const auto has_restart =
                output.restart || output.restart_frequency.has_value();
            if( !has_vtk && !has_restart )
            {
                return;
            }
            auto outputs = problem_node.append_child( "Outputs" );
            if( has_vtk )
            {
                auto vtk = add_named_child( outputs, "VTK", VTK_OUTPUT_NAME );
                set_attribute(
                    vtk, "format", output.binary ? "binary" : "ascii" );
            }
            if( has_restart )
            {
                add_named_child( outputs, "Restart", RESTART_OUTPUT_NAME );
            }
        }

    private:
        const PhysicalProblem& problem_;
        const GeosDeckContext& context_;
        std::vector< std::reference_wrapper< const Material > > materials_;
        std::vector< std::reference_wrapper< const InitialCondition > >
            conditions_;
        std::vector< index_t > material_of_region_;
        std::vector< index_t > condition_of_region_;
        std::vector< GeosPorosityGroup > porosity_groups_;
        std::vector< index_t > material_porosity_group_;
        std::vector< std::array< double, 3 > > permeability_groups_;
        std::vector< index_t > material_permeability_group_;
        std::vector< GeosImportedField > imported_fields_;
        std::vector< GeosTableFunction > tables_;
    };

    GeosSimulationWriter::GeosSimulationWriter( const PhysicalProblem& problem,
        const GeosDeckContext& context,
        const RegionAssignment& materials,
        const RegionAssignment& initial_conditions )
        : impl_( problem, context, materials, initial_conditions )
    {
    }

    GeosSimulationWriter::~GeosSimulationWriter() = default;

    absl::Span< const GeosImportedField >
        GeosSimulationWriter::imported_fields() const
    {
        return impl_->imported_fields();
    }

    void GeosSimulationWriter::write_physics(
        pugi::xml_node& problem_node ) const
    {
        impl_->write_physics( problem_node );
    }

    void GeosSimulationWriter::write_initial_conditions(
        pugi::xml_node& field_specifications ) const
    {
        impl_->write_initial_conditions( field_specifications );
    }

    void GeosSimulationWriter::write_source_terms(
        pugi::xml_node& field_specifications ) const
    {
        impl_->write_source_terms( field_specifications );
    }

    bool GeosSimulationWriter::has_functions() const
    {
        return impl_->has_functions();
    }

    void GeosSimulationWriter::write_functions(
        pugi::xml_node& functions ) const
    {
        impl_->write_functions( functions );
    }

    void GeosSimulationWriter::write_events_and_outputs(
        pugi::xml_node& problem_node ) const
    {
        impl_->write_events_and_outputs( problem_node );
    }

    void GeosSimulationWriter::apply_solver_options(
        pugi::xml_node& problem_node ) const
    {
        impl_->apply_solver_options( problem_node );
    }
} // namespace geode::internal
