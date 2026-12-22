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
     * OpenGeoSys 6 (OGS) simulator: checks PhysicalProblems on the model and
     * writes their OGS input files (project file, bulk mesh, boundary, well
     * and heat source meshes); it does not run OGS. After write_inputs(
     * model, problem, directory ), run OGS in the directory with
     * @verbatim
         ogs -o . <prefix>.prj
       @endverbatim
     * where \<prefix\> is the stem of the directory: its last path element
     * without extension, once the path is lexically normalized ('.' and '..'
     * resolved) and its trailing separator removed. OGS writes the results
     * in the same directory, in \<prefix\>.pvd. supported_simulations,
     * parameters and check give the OGS ones.
     */
    template < typename Model >
    class opengeode_geosciencesio_model_api OgsSimulator final
        : public Simulator< Model >
    {
        OPENGEODE_DISABLE_COPY( OgsSimulator );

    public:
        /// Build a simulator without well perforations nor heat source points
        OgsSimulator();
        OgsSimulator( OgsSimulator&& other ) noexcept;
        OgsSimulator& operator=( OgsSimulator&& other ) noexcept;
        ~OgsSimulator() final;

        /// The simulations of the catalogue OGS has a process for
        [[nodiscard]] absl::Span< const std::string_view >
            supported_simulations() const final;

        /*!
         * Parameters of the simulation, adjusted to what the OGS project
         * writer supports, followed by its solver options. Whether the
         * simulation is supported is not checked.
         */
        [[nodiscard]] std::vector< ParameterDescription > parameters(
            const SimulationDescription& simulation ) const final;

        /*!
         * Add the perforations of the well with this name, used by the
         * SourceTerms on this well: each point gives the vertex nearest to it
         * of the cell containing it (points outside the model are ignored
         * with a warning), and a source term rate on the well is split evenly
         * over these vertices. The points are not copied: the simulator reads
         * them in write_inputs, so the changes made to them until then are
         * seen, and they must outlive the simulator.
         * @exception OpenGeodeException if the name is empty, already added,
         * or contains another character than letters, digits, '_' and '-',
         * the name being part of an OGS file name (data error)
         */
        void add_well_perforations(
            const PointSet3D& well_perforations, std::string_view name );

        /*!
         * Add the points of the HeatSource with this name and no Block: each
         * point heats the vertex of its containing cell nearest to it, the
         * power being shared equally among these vertices (points outside the
         * model are ignored with a warning, and write_inputs throws if none
         * is inside). The points are not copied: the simulator reads them in
         * write_inputs, so the changes made to them until then are seen, and
         * they must outlive the simulator.
         * @exception OpenGeodeException if the name is empty, already added,
         * or contains another character than letters, digits, '_' and '-',
         * the name being part of an OGS file name (data error)
         */
        void add_heat_source_points(
            const PointSet3D& points, std::string_view name );

        /*!
         * Reports every reason known without meshing the model why the OGS
         * input files of the problem on the model cannot be written, with the
         * wells and heat source points added to the simulator.
         * write_inputs may still refuse geometry issues found while meshing,
         * e.g. a point heat source whose points are all outside the model.
         */
        [[nodiscard]] SimulationReport check(
            const Model& model, const PhysicalProblem& problem ) const final;

        /*!
         * Write the OGS input files of the problem on the model in the
         * directory (created if needed), prefixed by the directory stem (see
         * the class documentation), with the wells and heat source points
         * added to the simulator. The warnings of the report of check( model,
         * problem ) are logged.
         * @exception OpenGeodeException if the problem cannot be simulated,
         * with the report of check( model, problem ): the directory is then
         * not created (data error)
         * @exception OpenGeodeException on geometry issues found while
         * meshing, which check does not see (e.g. a point heat source whose
         * points are all outside the model): no directory is created either
         * (data error)
         */
        void write_inputs( const Model& model,
            const PhysicalProblem& problem,
            std::string_view directory ) const;

    private:
        IMPLEMENTATION_MEMBER( impl_ );
    };

    using BRepOgsSimulator = OgsSimulator< BRep >;
    using StructuralModelOgsSimulator = OgsSimulator< StructuralModel >;
} // namespace geode
