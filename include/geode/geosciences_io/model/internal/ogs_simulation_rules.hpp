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

#include <array>
#include <optional>
#include <string_view>
#include <vector>

#include <absl/types/span.h>

#include <geode/basic/types.hpp>

#include <geode/geosciences/simulation/core/flow_model.hpp>

#include <geode/geosciences_io/model/common.hpp>
#include <geode/geosciences_io/model/internal/simulation_cell_properties.hpp>
#include <geode/geosciences_io/model/internal/simulation_xml.hpp>

namespace geode
{
    FORWARD_DECLARATION_DIMENSION_CLASS( SolidMesh );
    ALIAS_3D( SolidMesh );
    class CapillaryPressure;
    class DeadOilFluid;
    class PhysicalProblem;
    class RelativePermeability;
    struct OutputSettings;
    struct SimulationDescription;
    struct Schedule;
} // namespace geode

namespace geode::internal
{
    inline constexpr std::string_view OGS_SIMULATOR_KEY{ "ogs" };

    /// Number of samples of a curve written from an analytical law
    inline constexpr index_t CURVE_SAMPLES{ 1001 };

    /// Vertices of the polyhedra OGS reads
    inline constexpr local_index_t NB_TETRAHEDRON_VERTICES{ 4 };
    inline constexpr local_index_t NB_PYRAMID_VERTICES{ 5 };
    inline constexpr local_index_t NB_PRISM_VERTICES{ 6 };
    inline constexpr local_index_t NB_HEXAHEDRON_VERTICES{ 8 };

    /// Tetrahedron, pyramid, prism or hexahedron, the only cells OGS reads
    [[nodiscard]] bool opengeode_geosciencesio_model_api is_ogs_polyhedron(
        const SolidMesh3D& mesh, index_t polyhedron );

    /*!
     * Volume of a tetrahedron, pyramid, prism or hexahedron (VTK vertex
     * order) as OGS integrates it: the volume of its isoparametric map
     * (trilinear hexahedron, pyramid as a collapsed hexahedron), exact for
     * non-planar faces
     */
    [[nodiscard]] double opengeode_geosciencesio_model_api ogs_cell_volume(
        const SolidMesh3D& mesh, index_t polyhedron );

    /*!
     * "ogs" solver options: "<role>/<path>" sets the text of the element
     * <path> (created if missing) below each node of the role. Roles:
     * process, nonlinear, linear, time_stepping, convergence, output.
     */
    [[nodiscard]] SimulatorSolverOptions opengeode_geosciencesio_model_api
        ogs_solver_options();

    /// OGS names (materials, wells, fields): non-empty, [A-Za-z0-9_-] only
    [[nodiscard]] opengeode_geosciencesio_model_api const SimulationNaming&
        ogs_naming();

    enum struct OGS_PROCESS
    {
        liquid_flow,
        two_phase_flow_pp,
        ht,
        small_deformation,
        hydro_mechanics,
        thermo_hydro_mechanics
    };

    /*!
     * Process solving a simulation, from its physics. Without solid
     * mechanics: LIQUID_FLOW for an isothermal single phase flow, HT for a
     * thermal one, TWOPHASE_FLOW_PP for an isothermal multiphase flow.
     * With solid mechanics: SMALL_DEFORMATION without flow,
     * HYDRO_MECHANICS for an isothermal single phase flow,
     * THERMO_HYDRO_MECHANICS for a thermal one. Nothing otherwise (thermal
     * multiphase flow, multiphase flow with mechanics).
     */
    [[nodiscard]] std::optional< OGS_PROCESS > ogs_simulation_process(
        const SimulationDescription& simulation );

    /*!
     * ogs_simulation_process of the simulation of the problem
     * (simulation_of), if OGS supports its fluid: a SinglePhaseFlow of a
     * SinglePhaseFluid, or for TWOPHASE_FLOW_PP a MultiphaseFlow of a
     * water-oil DeadOilFluid. SMALL_DEFORMATION for solid mechanics without
     * flow, even with thermal parameters (an error of the checker).
     */
    [[nodiscard]] std::optional< OGS_PROCESS > opengeode_geosciencesio_model_api
        ogs_process( const PhysicalProblem& problem );

    /// HT and THERMO_HYDRO_MECHANICS solve the temperature
    [[nodiscard]] bool opengeode_geosciencesio_model_api has_temperature(
        OGS_PROCESS process );

    /// SMALL_DEFORMATION, HYDRO_MECHANICS and THERMO_HYDRO_MECHANICS solve
    /// the displacement
    [[nodiscard]] bool opengeode_geosciencesio_model_api has_displacement(
        OGS_PROCESS process );

    /*!
     * Solver option defaults the project writer writes for a process,
     * whatever the problem: a role of ogs_solver_options() and a path under
     * it per row (the writer writes each role in table order). The values
     * computed from the schedule (time step type, sizes) are not listed.
     * "time_stepping/number_iterations" and "time_stepping/multiplier" are
     * only written with a schedule max_time_step
     * (IterationNumberBasedTimeStepping).
     */
    [[nodiscard]] absl::Span< const SolverOptionDefault > ogs_solver_parameters(
        OGS_PROCESS process );

    /// ogs_solver_parameters of the process solving the simulation, empty
    /// if OGS cannot solve it
    [[nodiscard]] std::vector< SolverOptionDefault > ogs_solver_option_defaults(
        const SimulationDescription& simulation );

    /// Bulk and shear moduli, Pa
    struct OgsModuli
    {
        double bulk{ 0 };
        double shear{ 0 };
    };

    /// LinearElasticIsotropic parameters: Young's modulus (Pa), Poisson's
    /// ratio
    struct OgsElasticity
    {
        double youngs_modulus{ 0 };
        double poissons_ratio{ 0 };
    };

    /// E = 9KG / (3K + G), nu = (3K - 2G) / (2 (3K + G))
    [[nodiscard]] OgsElasticity opengeode_geosciencesio_model_api
        ogs_elasticity( const OgsModuli& moduli );

    /// OGS symmetric tensor: xx, yy, zz, xy, yz, xz
    using OgsStressTensor = std::array< double, 6 >;

    /*!
     * OGS symmetric tensor (xx, yy, zz, xy, yz, xz) of a model stress
     * tensor (xx, yy, zz, yz, xz, xy), times the factor converting it to
     * the OGS convention (tension positive)
     */
    [[nodiscard]] OgsStressTensor opengeode_geosciencesio_model_api
        ogs_stress_tensor( const StressTensor& tensor, double factor );

    /*!
     * The ThermalParameters reference temperature (K) of a thermal problem.
     * Otherwise the temperature shared by every initial condition giving
     * one, else 293.15 K: OGS needs it as LIQUID_FLOW reference_temperature
     * and as TWOPHASE_FLOW_PP temperature, both unused by isothermal flow.
     */
    [[nodiscard]] double opengeode_geosciencesio_model_api
        ogs_reference_temperature( const PhysicalProblem& problem );

    /*!
     * reference_value * exp( pressure_factor * ( p - reference_pressure )
     * + temperature_factor * ( T - reference_temperature ) ), as the GEOS
     * ThermalCompressibleSinglePhaseFluid. Pressures in Pa, temperatures in
     * K, factors in 1/Pa and 1/K.
     */
    struct OgsExponentialLaw
    {
        double reference_value{ 0 };
        double pressure_factor{ 0 };
        double reference_pressure{ 0 };
        double temperature_factor{ 0 };
        double reference_temperature{ 0 };
    };

    /// Pressure (Pa) and temperature (K) at which a law is evaluated
    struct OgsFluidState
    {
        double pressure{ 0 };
        double temperature{ 0 };
    };

    /*!
     * Density (kg/m3) law of the SinglePhaseFluid of the problem: its
     * compressibility, and minus its thermal expansion when the problem is
     * thermal (0 otherwise). The reference temperature is
     * ogs_reference_temperature. Throws if the fluid is not a
     * SinglePhaseFluid, or has no thermal properties in a thermal problem.
     */
    [[nodiscard]] OgsExponentialLaw opengeode_geosciencesio_model_api
        ogs_density_law( const PhysicalProblem& problem );

    /*!
     * Viscosity (Pa.s) law of the SinglePhaseFluid of the problem: its
     * viscosibility, and minus its viscosity temperature coefficient when the
     * problem is thermal (0 otherwise). Same references and exceptions as
     * ogs_density_law.
     */
    [[nodiscard]] OgsExponentialLaw opengeode_geosciencesio_model_api
        ogs_viscosity_law( const PhysicalProblem& problem );

    /// Value of the law at a fluid state
    [[nodiscard]] double opengeode_geosciencesio_model_api ogs_law_value(
        const OgsExponentialLaw& law, const OgsFluidState& state );

    /// Same permeability along x, y and z: TWOPHASE_FLOW_PP reads a scalar
    [[nodiscard]] bool opengeode_geosciencesio_model_api is_isotropic(
        const std::array< double, 3 >& permeability );

    /// OGS storage (1/Pa) of a porosity with a relative pore compressibility
    [[nodiscard]] double opengeode_geosciencesio_model_api ogs_storage(
        double porosity, double pore_compressibility );

    /*!
     * Sorted output times: the explicit times, and start + k * frequency up
     * to the end time (the end time included). The end time alone when
     * neither is given.
     */
    [[nodiscard]] std::vector< double >
        opengeode_geosciencesio_model_api ogs_output_times(
            const Schedule& schedule, const OutputSettings& output );

    /*!
     * Water saturation of a water-oil composition (global fractions in the
     * fluid component order) at a pressure, with the water density of its
     * PVT reference and the oil density surface density / Bo(pressure)
     */
    [[nodiscard]] double opengeode_geosciencesio_model_api water_saturation(
        const DeadOilFluid& fluid,
        COMPOSITION_BASIS basis,
        absl::Span< const double > composition,
        double pressure );

    /// OGS curve: values linearly interpolated between strictly increasing
    /// coords
    struct OgsCurve
    {
        std::vector< double > coords;
        std::vector< double > values;
    };

    /// Oil density (kg/m3) and viscosity (Pa.s) versus oil pressure, at the
    /// PVT table pressures
    [[nodiscard]] std::array< OgsCurve, 2 > opengeode_geosciencesio_model_api
        oil_curves( const DeadOilFluid& fluid );

    /// Interpolates linearly, constant outside the coords
    [[nodiscard]] double opengeode_geosciencesio_model_api curve_value(
        const OgsCurve& curve, double coord );

    /*!
     * Water saturation versus capillary pressure (Pa), from pc = 0. Throws if
     * a table capillary pressure is not strictly decreasing with the water
     * saturation.
     */
    [[nodiscard]] OgsCurve opengeode_geosciencesio_model_api saturation_curve(
        const CapillaryPressure& capillary_pressure );

    /// Capillary pressure (Pa) of a water saturation, through the law: the
    /// entry pressure (end of the curve plateau) at the maximum saturation
    [[nodiscard]] double opengeode_geosciencesio_model_api capillary_pressure(
        const CapillaryPressure& capillary_pressure, double water_saturation );

    /// Water then oil relative permeability versus the water saturation
    [[nodiscard]] std::array< OgsCurve, 2 >
        opengeode_geosciencesio_model_api relative_permeability_curves(
            const RelativePermeability& relative_permeability );
} // namespace geode::internal
