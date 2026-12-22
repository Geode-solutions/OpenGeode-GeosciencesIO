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

#include <geode/basic/pimpl.hpp>

#include <geode/geosciences/simulation/helpers/simulator.hpp>

#include <geode/geosciences_io/model/common.hpp>

namespace geode
{
    FORWARD_DECLARATION_DIMENSION_CLASS( PointSet );
    ALIAS_3D( PointSet );
    class BRep;
    class PhysicalProblem;
    class StructuralModel;
} // namespace geode

namespace geode
{
    /*!
     * GEOS simulator: checks PhysicalProblems on the model and writes their
     * GEOS input files (deck, mesh, well perforation boxes, tables); it does
     * not run GEOS. After write_inputs( model, problem, directory ), run GEOS
     * in the directory with
     * @verbatim
         geosx -i <prefix>_simulation.xml
       @endverbatim
     * where \<prefix\> is the stem of the directory: its last path element
     * without extension, once the path is lexically normalized ('.' and '..'
     * resolved) and its trailing separator removed. GEOS writes the results
     * in the same directory, in vtkOutput.pvd. GEOS has no energy source
     * term: it takes no heat source points. supported_simulations, parameters
     * and check give the GEOS ones.
     *
     * A StructuralModel is exported with one GEOS region per
     * StratigraphicUnit: a material or an initial condition must be given on
     * the StratigraphicUnit, not on its Blocks.
     */
    template < typename Model >
    class opengeode_geosciencesio_model_api GeosSimulator final
        : public Simulator< Model >
    {
        OPENGEODE_DISABLE_COPY( GeosSimulator );

    public:
        /// Build a simulator without well perforations
        GeosSimulator();
        GeosSimulator( GeosSimulator&& other ) noexcept;
        GeosSimulator& operator=( GeosSimulator&& other ) noexcept;
        ~GeosSimulator() final;

        /// Every simulation of the catalogue
        [[nodiscard]] absl::Span< const std::string_view >
            supported_simulations() const final;

        /*!
         * Parameters of the simulation, adjusted to what the GEOS deck writer
         * supports, followed by its solver options. Whether the simulation is
         * supported is not checked.
         */
        [[nodiscard]] std::vector< ParameterDescription > parameters(
            const SimulationDescription& simulation ) const final;

        /*!
         * Add the perforations of the well with this name, used by the
         * SourceTerms on this well (perforations outside the model are
         * ignored with a warning). The points are not copied: the simulator
         * reads them in write_inputs, so the changes made to them until then
         * are seen, and they must outlive the simulator.
         * @exception OpenGeodeException if the name is empty, already added,
         * or contains whitespace, a comma or a brace, the GEOS list
         * separators (data error)
         */
        void add_well_perforations(
            const PointSet3D& well_perforations, std::string_view name );

        /*!
         * Reports every reason known without meshing the model why the GEOS
         * input files of the problem on the model cannot be written, with the
         * GEOS regions of the model and the wells added to the simulator.
         * write_inputs may still refuse geometry issues found while meshing.
         */
        [[nodiscard]] SimulationReport check(
            const Model& model, const PhysicalProblem& problem ) const final;

        /*!
         * Write the GEOS input files of the problem on the model in the
         * directory (created if needed), prefixed by the directory stem (see
         * the class documentation), with the wells added to the simulator.
         * The warnings of the report of check( model, problem ) are logged.
         * @exception OpenGeodeException if the problem cannot be simulated,
         * with the report of check( model, problem ): the directory is then
         * not created (data error)
         * @exception OpenGeodeException on geometry issues found while
         * meshing, which check does not see: no directory is created either
         * (data error)
         */
        void write_inputs( const Model& model,
            const PhysicalProblem& problem,
            std::string_view directory ) const;

    private:
        IMPLEMENTATION_MEMBER( impl_ );
    };

    using BRepGeosSimulator = GeosSimulator< BRep >;
    using StructuralModelGeosSimulator = GeosSimulator< StructuralModel >;
} // namespace geode
