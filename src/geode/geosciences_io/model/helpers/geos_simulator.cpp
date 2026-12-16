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

#include <geode/geosciences_io/model/helpers/geos_simulator.hpp>

#include <array>
#include <string>
#include <vector>

#include <absl/strings/str_cat.h>

#include <geode/basic/pimpl_impl.hpp>

#include <geode/model/representation/core/brep.hpp>

#include <geode/geosciences/explicit/representation/core/structural_model.hpp>
#include <geode/geosciences/simulation/core/fluid.hpp>
#include <geode/geosciences/simulation/core/physical_problem.hpp>

#include <geode/geosciences_io/model/helpers/brep_geos_export.hpp>
#include <geode/geosciences_io/model/helpers/structural_model_geos_export.hpp>
#include <geode/geosciences_io/model/internal/geos_export.hpp>
#include <geode/geosciences_io/model/internal/geos_simulation_checker.hpp>
#include <geode/geosciences_io/model/internal/geos_simulation_rules.hpp>
#include <geode/geosciences_io/model/internal/geos_xml.hpp>
#include <geode/geosciences_io/model/internal/named_point_sets.hpp>
#include <geode/geosciences_io/model/internal/simulation_xml.hpp>

// Every adjustment cites the line of geos_simulation_checker.cpp (the
// checker) it comes from
namespace
{
    using Parameters = std::vector< geode::ParameterDescription >;

    constexpr std::string_view GEOS_NAME_RULE{
        "GEOS: letters, digits, '_' and '-' only"
    };

    void add_note(
        Parameters& parameters, std::string_view name, std::string_view note )
    {
        auto& parameter = geode::find_parameter( parameters, name );
        parameter.description =
            absl::StrCat( parameter.description, ". ", note );
    }

    void adjust_multiphase(
        const geode::SimulationDescription& simulation, Parameters& parameters )
    {
        // checker:259-269 and :282-291, only two-phase tables
        for( const auto* name :
            { "relative_permeability_type", "capillary_pressure_type" } )
        {
            add_note( parameters, name,
                "GEOS: a table law has one table, so two phases only" );
        }
        // checker:148-157, fractions and temperatures need a pressure, then
        // :383-435, each component needs the fraction of its phase
        for( const auto* name : { "boundary_oil_fraction",
                 "boundary_gas_fraction", "boundary_water_fraction" } )
        {
            add_note( parameters, name,
                "GEOS: needs a boundary pressure, and with a boundary "
                "pressure every fluid component needs the boundary fraction "
                "of its phase" );
        }
        add_note( parameters, "boundary_temperature",
            "GEOS multiphase: needs a boundary pressure" );
        if( simulation.thermal )
        {
            // checker:315-325
            geode::remove_option(
                geode::find_parameter( parameters, "fluid_type" ),
                geode::DeadOilFluid::type_name_static() );
            return;
        }
        // checker:327-333
        auto& temperature =
            geode::find_parameter( parameters, "initial_temperature" );
        temperature.mandatory = true;
        temperature.description =
            "Initial temperature: GEOS isothermal multiphase simulations need "
            "the same temperature in every initial condition";
    }

    void remove_parameters(
        Parameters& parameters, absl::Span< const std::string_view > names )
    {
        for( const auto name : names )
        {
            geode::remove_parameter( parameters, name );
        }
    }

    void adjust_thermal( Parameters& parameters )
    {
        // checker:159-164 (multiphase) and :172-178 (single phase)
        add_note( parameters, "boundary_temperature",
            "GEOS thermal simulations: a boundary pressure needs a boundary "
            "temperature" );
        // checker:336-344
        remove_parameters(
            parameters, std::array< std::string_view, 4 >{ "heat_source_name",
                            "heat_source_block", "heat_source_times",
                            "heat_source_powers" } );
        // checker:366-371
        remove_parameters(
            parameters, std::array< std::string_view, 3 >{ "source_well",
                            "source_component", "source_rate" } );
    }

    void adjust_flow(
        const geode::SimulationDescription& simulation, Parameters& parameters )
    {
        // checker:237-241
        add_note( parameters, "material_name", GEOS_NAME_RULE );
        if( simulation.flow == geode::SIMULATION_FLOW::multiphase )
        {
            adjust_multiphase( simulation, parameters );
        }
        if( simulation.thermal )
        {
            adjust_thermal( parameters );
            return;
        }
        // checker:358-364
        add_note( parameters, "source_well", GEOS_NAME_RULE );
        add_note( parameters, "source_component", GEOS_NAME_RULE );
    }

    void add_solver_options(
        const geode::SimulationDescription& simulation, Parameters& parameters )
    {
        const auto& roles = geode::internal::geos_solver_option_roles();
        for( const auto& option :
            geode::internal::geos_solver_option_defaults( simulation ) )
        {
            parameters.push_back( geode::internal::solver_option_parameter(
                option, absl::StrCat( "GEOS attribute ", option.name, " of ",
                            roles.at( option.role ),
                            ", written by the deck writer" ) ) );
        }
    }
} // namespace

namespace
{
    template < typename Model >
    struct GeosExporterOf;

    template <>
    struct GeosExporterOf< geode::BRep >
    {
        using type = geode::BRepGeosExporter;
    };

    template <>
    struct GeosExporterOf< geode::StructuralModel >
    {
        using type = geode::StructuralModelGeosExporter;
    };
} // namespace

namespace geode
{
    template < typename Model >
    class GeosSimulator< Model >::Impl
    {
    public:
        void add_well_perforations(
            const PointSet3D& well_perforations, std::string_view name )
        {
            // Same rule as the exporter: write_inputs cannot refuse the name
            OpenGeodeGeosciencesIOModelException::check_exception(
                name.empty() || internal::is_valid_geos_list_item( name ),
                nullptr, OpenGeodeException::TYPE::data,
                "[GeosSimulator] Well perforations name \"", name,
                "\" must contain no whitespace, comma nor brace." );
            wells_.add(
                well_perforations, name, "[GeosSimulator] Well perforations" );
        }

        [[nodiscard]] SimulationReport check(
            const Model& model, const PhysicalProblem& problem ) const
        {
            // Same data as the check of the exporter, which has no heat source
            // points: write_inputs gives it none
            return internal::GeosSimulationChecker{
                problem, model,
                internal::GeosExportData{
                    internal::geos_simulator_regions( model ), well_names(),
                    {} }
            }.check();
        }

        void write_inputs( const Model& model,
            const PhysicalProblem& problem,
            std::string_view directory ) const
        {
            // Checked before the exporter creates the directory
            const auto report = check( model, problem );
            OpenGeodeGeosciencesIOModelException::check_exception(
                report.is_simulable(), nullptr, OpenGeodeException::TYPE::data,
                "[GeosSimulator] Cannot write the GEOS simulation deck.\n",
                report.string() );
            typename GeosExporterOf< Model >::type exporter{ model, directory };
            for( const auto& [name, points] : wells_.items() )
            {
                exporter.add_well_perforations( *points, name );
            }
            exporter.set_physical_problem( problem );
            exporter.run();
        }

    private:
        [[nodiscard]] std::vector< std::string > well_names() const
        {
            std::vector< std::string > names;
            names.reserve( wells_.items().size() );
            for( const auto& item : wells_.items() )
            {
                names.push_back( item.first );
            }
            return names;
        }

    private:
        internal::NamedPointSets wells_;
    };

    template < typename Model >
    GeosSimulator< Model >::GeosSimulator() = default;

    template < typename Model >
    GeosSimulator< Model >::GeosSimulator( GeosSimulator&& ) noexcept = default;

    template < typename Model >
    GeosSimulator< Model >& GeosSimulator< Model >::operator=(
        GeosSimulator&& ) noexcept = default;

    template < typename Model >
    GeosSimulator< Model >::~GeosSimulator() = default;

    template < typename Model >
    absl::Span< const std::string_view >
        GeosSimulator< Model >::supported_simulations() const
    {
        static const auto supported = [] {
            std::vector< std::string_view > names;
            for( const auto& simulation : simulations() )
            {
                names.push_back( simulation.name );
            }
            return names;
        }();
        return supported;
    }

    template < typename Model >
    std::vector< ParameterDescription > GeosSimulator< Model >::parameters(
        const SimulationDescription& simulation ) const
    {
        auto parameters = Simulator< Model >::parameters( simulation );
        if( simulation.flow != SIMULATION_FLOW::none )
        {
            adjust_flow( simulation, parameters );
        }
        add_solver_options( simulation, parameters );
        return parameters;
    }

    template < typename Model >
    void GeosSimulator< Model >::add_well_perforations(
        const PointSet3D& well_perforations, std::string_view name )
    {
        impl_->add_well_perforations( well_perforations, name );
    }

    template < typename Model >
    SimulationReport GeosSimulator< Model >::check(
        const Model& model, const PhysicalProblem& problem ) const
    {
        return impl_->check( model, problem );
    }

    template < typename Model >
    void GeosSimulator< Model >::write_inputs( const Model& model,
        const PhysicalProblem& problem,
        std::string_view directory ) const
    {
        impl_->write_inputs( model, problem, directory );
    }

    template class opengeode_geosciencesio_model_api GeosSimulator< BRep >;
    template class opengeode_geosciencesio_model_api
        GeosSimulator< StructuralModel >;
} // namespace geode
