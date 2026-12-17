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

#include <geode/geosciences_io/model/helpers/ogs_simulator.hpp>

#include <array>
#include <string>
#include <vector>

#include <absl/strings/str_cat.h>

#include <geode/basic/logger.hpp>
#include <geode/basic/pimpl_impl.hpp>

#include <geode/model/representation/core/brep.hpp>

#include <geode/geosciences/explicit/representation/core/structural_model.hpp>
#include <geode/geosciences/simulation/core/fluid.hpp>
#include <geode/geosciences/simulation/core/physical_problem.hpp>

#include <geode/geosciences_io/model/internal/ogs_export.hpp>
#include <geode/geosciences_io/model/internal/ogs_simulation_checker.hpp>
#include <geode/geosciences_io/model/internal/ogs_simulation_rules.hpp>
#include <geode/geosciences_io/model/internal/simulation_checks.hpp>
#include <geode/geosciences_io/model/internal/simulation_export.hpp>
#include <geode/geosciences_io/model/internal/simulation_parameters.hpp>
#include <geode/geosciences_io/model/internal/simulation_xml.hpp>

// Every adjustment cites where it comes from: functions of
// ogs_simulation_checker.cpp (checker), functions of ogs_simulation_rules.cpp
// (rules) whose errors the checker reports, or of the writers
namespace
{
    namespace ogs_catalogue
    {
        using Parameters = std::vector< geode::ParameterDescription >;

        // rules is_valid_ogs_name
        constexpr std::string_view OGS_NAME_NOTE{
            "OGS: letters, digits, '_' and '-' only"
        };

        // checker report_unsupported_fluid and rules is_water_oil, a fluid of
        // oil and water: no gas anywhere
        void remove_gas( Parameters& parameters )
        {
            for( const auto* name :
                { "fluid_phases", "pvt_phase", "relative_permeability_phases",
                    "relative_permeability_wetting_phase",
                    "relative_permeability_non_wetting_phase",
                    "capillary_pressure_phases",
                    "capillary_pressure_wetting_phase",
                    "capillary_pressure_non_wetting_phase" } )
            {
                geode::remove_option(
                    geode::find_parameter( parameters, name ), "gas" );
            }
        }

        // OGS TWOPHASE_FLOW_PP
        void adjust_two_phase( Parameters& parameters )
        {
            // checker report_unsupported_fluid
            geode::remove_option(
                geode::find_parameter( parameters, "fluid_type" ),
                geode::Co2BrineFluid::type_name_static() );
            remove_gas( parameters );
            geode::internal::add_parameter_note( parameters, "fluid_phases",
                "OGS two-phase flow: water and oil only" );
            // checker check_two_phase
            geode::internal::add_parameter_note( parameters,
                "material_permeability",
                "OGS two-phase flow needs an isotropic permeability" );
            // ogs_export.cpp transfer_cell_properties
            geode::internal::add_parameter_note( parameters, "permeability",
                "OGS two-phase flow needs an isotropic permeability" );
            // checker check_two_phase
            auto& capillary_pressure =
                geode::find_parameter( parameters, "capillary_pressure_type" );
            capillary_pressure.mandatory = true;
            capillary_pressure.description =
                "Capillary pressure law of the material: OGS two-phase flow "
                "needs one, the capillary pressure is an unknown of OGS";
            geode::find_parameter( parameters, "capillary_pressure_phases" )
                .mandatory = true;
            // checker check_law, rules table_saturation and
            // table_relperm
            for( const auto* name :
                { "relative_permeability_type", "capillary_pressure_type" } )
            {
                geode::internal::add_parameter_note(
                    parameters, name, "OGS: a table law has one table" );
            }
            // checker check_law, rules brooks_corey_saturation
            geode::internal::add_parameter_note( parameters,
                "capillary_entry_pressures",
                "OGS: the water entry pressure must be positive" );
            // checker check_law, rules table_saturation
            geode::internal::add_parameter_note( parameters,
                "capillary_pressure_values",
                "OGS: strictly decreasing with the water saturation" );
            // checker check_two_phase
            geode::internal::remove_parameters( parameters,
                std::array< std::string_view, 4 >{ "source_well",
                    "source_component", "source_times", "source_rates" } );
            // checker check_boundary_conditions refuses the gas fraction,
            // check_properties ignores the
            // oil one
            geode::internal::remove_parameters( parameters,
                std::array< std::string_view, 2 >{
                    "boundary_gas_fraction", "boundary_oil_fraction" } );
        }

        void adjust_flow( const geode::SimulationDescription& simulation,
            Parameters& parameters )
        {
            // checker check_material_names
            geode::internal::add_parameter_note(
                parameters, "material_name", OGS_NAME_NOTE );
            if( simulation.flow == geode::SIMULATION_FLOW::multiphase )
            {
                adjust_two_phase( parameters );
            }
            else
            {
                // checker check_source_terms
                geode::internal::add_parameter_note(
                    parameters, "source_well", OGS_NAME_NOTE );
                // ogs_project_writer.cpp output_times
                geode::internal::add_parameter_note( parameters, "source_times",
                    "OGS: the results are also written at each rate change" );
                if( simulation.thermal )
                {
                    // checker check_source_terms
                    geode::internal::add_parameter_note( parameters,
                        "source_rates",
                        "OGS injects the fluid at the local temperature" );
                }
            }
            if( !simulation.thermal )
            {
                // checker check_boundary_temperature, only HT and
                // THERMO_HYDRO_MECHANICS read it
                geode::remove_parameter( parameters, "boundary_temperature" );
                return;
            }
            // checker check_heat_sources
            geode::internal::add_parameter_note(
                parameters, "heat_source_name", OGS_NAME_NOTE );
        }

        void adjust_mechanics( const geode::SimulationDescription& simulation,
            Parameters& parameters )
        {
            // checker check_internal_tractions
            for( const auto* name :
                { "boundary_traction", "boundary_normal_traction" } )
            {
                geode::internal::add_parameter_note( parameters, name,
                    "OGS: on model boundary Surfaces only, not between two "
                    "Blocks" );
            }
            if( !simulation.thermal )
            {
                return;
            }
            // checker check_heat_capacity_density, THERMO_HYDRO_MECHANICS
            auto& grain_density =
                geode::find_parameter( parameters, "grain_density" );
            grain_density.mandatory = true;
            grain_density.minimum = geode::ParameterBound{ 0, false };
            grain_density.description =
                "Density of the grains of the polyhedra: OGS needs a positive "
                "grain density to carry the rock heat capacity, whatever the "
                "gravity";
        }

        std::string solver_option_description(
            const geode::internal::SolverOptionDefault& option,
            const geode::internal::SolverOptionRoles& roles )
        {
            auto description = absl::StrCat( "OGS element ", option.name,
                " of ", roles.at( option.role ),
                ", written by the project writer" );
            if( option.role == "time_stepping" )
            {
                // write_time_stepping of ogs_project_writer.cpp
                absl::StrAppend( &description,
                    ": only applies when max_time_step is set "
                    "(IterationNumberBasedTimeStepping)" );
            }
            else if( option.role == "convergence" )
            {
                // write_convergence of ogs_project_writer.cpp: DeltaX reads
                // reltol and abstol, PerComponentDeltaX reltols and abstols
                absl::StrAppend( &description,
                    option.is_list
                        ? ": the writer uses the PerComponentDeltaX "
                          "convergence "
                          "criterion, one tolerance per component of the "
                          "primary "
                          "variables"
                        : ": the writer uses the DeltaX convergence criterion, "
                          "one tolerance for the whole solution" );
            }
            return description;
        }

        void add_solver_options( const geode::SimulationDescription& simulation,
            Parameters& parameters )
        {
            const auto& roles = geode::internal::ogs_solver_options().roles;
            for( const auto& option :
                geode::internal::ogs_solver_option_defaults( simulation ) )
            {
                parameters.push_back( geode::internal::solver_option_parameter(
                    option, solver_option_description( option, roles ) ) );
            }
        }
    } // namespace ogs_catalogue
} // namespace

namespace
{
    void check_ogs_name( std::string_view name, std::string_view context )
    {
        geode::OpenGeodeGeosciencesIOModelException::check_exception(
            !name.empty(), nullptr, geode::OpenGeodeException::TYPE::data,
            context, " name must not be empty." );
        geode::OpenGeodeGeosciencesIOModelException::check_exception(
            geode::internal::is_alphanumeric_name( name ), nullptr,
            geode::OpenGeodeException::TYPE::data, context, " name \"", name,
            "\" must only contain letters, digits, '_' and '-': it is part "
            "of an OGS file name." );
    }
} // namespace

namespace geode
{
    template < typename Model >
    class OgsSimulator< Model >::Impl
    {
        static constexpr std::string_view WELL_CONTEXT{
            "[OgsSimulator] Well perforations"
        };
        static constexpr std::string_view HEAT_CONTEXT{
            "[OgsSimulator] Heat source points"
        };

    public:
        void add_well_perforations(
            const PointSet3D& well_perforations, std::string_view name )
        {
            check_ogs_name( name, WELL_CONTEXT );
            internal::check_not_already_added(
                name, export_data_.well_names, WELL_CONTEXT );
            export_data_.well_names.emplace_back( to_string( name ) );
            export_data_.well_perforations.push_back( &well_perforations );
        }

        void add_heat_source_points(
            const PointSet3D& points, std::string_view name )
        {
            check_ogs_name( name, HEAT_CONTEXT );
            internal::check_not_already_added(
                name, export_data_.heat_source_names, HEAT_CONTEXT );
            export_data_.heat_source_names.emplace_back( to_string( name ) );
            export_data_.heat_source_points.push_back( &points );
        }

        [[nodiscard]] SimulationReport check(
            const Model& model, const PhysicalProblem& problem ) const
        {
            return internal::OgsSimulationChecker{ problem, model,
                export_data_ }
                .check();
        }

        void write_inputs( const Model& model,
            const PhysicalProblem& problem,
            std::string_view directory ) const
        {
            const auto report = check( model, problem );
            OpenGeodeGeosciencesIOModelException::check_exception(
                report.is_simulable(), nullptr, OpenGeodeException::TYPE::data,
                "[OgsSimulator] Cannot write the OGS project.\n",
                report.string() );
            for( const auto& issue : report.issues() )
            {
                Logger::warning( "[OgsSimulator] ", issue.string() );
            }
            internal::OgsExporterImpl< Model >{ directory, model, problem,
                export_data_ }
                .run();
        }

    private:
        internal::OgsExportData export_data_;
    };

    template < typename Model >
    OgsSimulator< Model >::OgsSimulator() = default;

    template < typename Model >
    OgsSimulator< Model >::OgsSimulator( OgsSimulator&& ) noexcept = default;

    template < typename Model >
    OgsSimulator< Model >& OgsSimulator< Model >::operator=(
        OgsSimulator&& ) noexcept = default;

    template < typename Model >
    OgsSimulator< Model >::~OgsSimulator() = default;

    // The simulations of ogs_simulation_process
    template < typename Model >
    absl::Span< const std::string_view >
        OgsSimulator< Model >::supported_simulations() const
    {
        static const auto supported = [] {
            std::vector< std::string_view > names;
            for( const auto& simulation : simulations() )
            {
                if( internal::ogs_simulation_process( simulation ) )
                {
                    names.push_back( simulation.name );
                }
            }
            return names;
        }();
        return supported;
    }

    template < typename Model >
    std::vector< ParameterDescription > OgsSimulator< Model >::parameters(
        const SimulationDescription& simulation ) const
    {
        auto parameters = Simulator< Model >::parameters( simulation );
        if( simulation.flow != SIMULATION_FLOW::none )
        {
            ogs_catalogue::adjust_flow( simulation, parameters );
        }
        if( simulation.mechanics )
        {
            ogs_catalogue::adjust_mechanics( simulation, parameters );
        }
        // checker check_restart, restart files are not written
        internal::remove_parameters(
            parameters, std::array< std::string_view, 2 >{
                            "output_restart", "output_restart_frequency" } );
        ogs_catalogue::add_solver_options( simulation, parameters );
        return parameters;
    }

    template < typename Model >
    void OgsSimulator< Model >::add_well_perforations(
        const PointSet3D& well_perforations, std::string_view name )
    {
        impl_->add_well_perforations( well_perforations, name );
    }

    template < typename Model >
    void OgsSimulator< Model >::add_heat_source_points(
        const PointSet3D& points, std::string_view name )
    {
        impl_->add_heat_source_points( points, name );
    }

    template < typename Model >
    SimulationReport OgsSimulator< Model >::check(
        const Model& model, const PhysicalProblem& problem ) const
    {
        return impl_->check( model, problem );
    }

    template < typename Model >
    void OgsSimulator< Model >::write_inputs( const Model& model,
        const PhysicalProblem& problem,
        std::string_view directory ) const
    {
        impl_->write_inputs( model, problem, directory );
    }

    template class opengeode_geosciencesio_model_api OgsSimulator< BRep >;
    template class opengeode_geosciencesio_model_api
        OgsSimulator< StructuralModel >;
} // namespace geode
