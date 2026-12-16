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

#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <geode/bindings/python/common.hpp>

#include <geode/mesh/core/point_set.hpp>

#include <geode/geosciences/explicit/representation/core/structural_model.hpp>
#include <geode/geosciences/explicit/representation/core/well.hpp>
#include <geode/geosciences/simulation/core/physical_problem.hpp>

#include <geode/geosciences_io/model/helpers/geos_simulator.hpp>
#include <geode/geosciences_io/model/helpers/ogs_simulator.hpp>
#include <geode/geosciences_io/model/helpers/petrel_well_tops.hpp>

#include <pybind11/pybind11.h>

namespace
{
    // Docstrings of the simulators, shared by their BRep and StructuralModel
    // classes
    constexpr auto GEOS_SIMULATOR_DOC =
        "GEOS simulator: checks PhysicalProblems on the model and writes their "
        "GEOS input files (deck, mesh, well perforation boxes, tables); it "
        "does not run GEOS. After write_inputs(model, problem, directory), "
        "run GEOS in the directory with\n\n"
        "    geosx -i <prefix>_simulation.xml\n\n"
        "where <prefix> is the stem of the directory: its last path element "
        "without extension, once the path is lexically normalized ('.' and "
        "'..' resolved) and its trailing separator removed. GEOS writes the "
        "results in the same directory, in vtkOutput.pvd (load them with "
        "opengeode.load_brep_time_series). GEOS has no energy source term: "
        "it takes no heat source points. supported_simulations, parameters "
        "and check, bound on the base class, give the GEOS ones.";

    constexpr auto STRUCTURAL_MODEL_GEOS_DOC =
        " A StructuralModel is exported with one GEOS region per "
        "StratigraphicUnit: a material or an initial condition must be given "
        "on the StratigraphicUnit, not on its Blocks.";

    constexpr auto OGS_SIMULATOR_DOC =
        "OpenGeoSys 6 (OGS) simulator: checks PhysicalProblems on the model "
        "and writes their OGS input files (project file, bulk mesh, boundary, "
        "well and heat source meshes); it does not run OGS. After "
        "write_inputs(model, problem, directory), run OGS in the directory "
        "with\n\n"
        "    ogs -o . <prefix>.prj\n\n"
        "where <prefix> is the stem of the directory: its last path element "
        "without extension, once the path is lexically normalized ('.' and "
        "'..' resolved) and its trailing separator removed. OGS writes the "
        "results in the same directory, in <prefix>.pvd (load them with "
        "opengeode.load_brep_time_series). supported_simulations, parameters "
        "and check, bound on the base class, give the OGS ones.";

    constexpr auto GEOS_WELL_DOC =
        "Add the perforations of the well with this name, used by the "
        "SourceTerms on this well (perforations outside the model are "
        "ignored with a warning). The simulator keeps the points alive and "
        "reads them in write_inputs (they are not copied: changes made to "
        "them later are seen). Raise OpenGeodeDataError if the name "
        "is empty, already added, or contains whitespace, a comma or a brace "
        "(GEOS list separators).";

    constexpr auto OGS_WELL_DOC =
        "Add the perforations of the well with this name, used by the "
        "SourceTerms on this well: each point gives the vertex nearest to it "
        "of the cell containing it (points outside the model are ignored "
        "with a warning), and a source term rate on the well is split evenly "
        "over these vertices. The simulator keeps the points "
        "alive and reads them in write_inputs (they are not copied: changes "
        "made to them later are seen). Raise OpenGeodeDataError if "
        "the name is empty, already added, or contains another character "
        "than letters, digits, '_' and '-' (it is part of an OGS file name).";

    constexpr auto OGS_HEAT_DOC =
        "Add the points of the HeatSource with this name and no Block: each "
        "point heats the vertex of its containing cell nearest to it, the "
        "power being shared equally among these vertices (points outside the "
        "model are ignored with a warning, and write_inputs raises "
        "OpenGeodeDataError if none is inside). The simulator "
        "keeps the points alive and reads them in write_inputs (they are not "
        "copied: changes made to them later are seen). Raise "
        "OpenGeodeDataError if the name is empty, already added, or contains "
        "another character than letters, digits, '_' and '-' (it is part of "
        "an OGS file name).";

    constexpr auto GEOS_WRITE_DOC =
        "Write the GEOS input files of the problem on the model in the "
        "directory (created if needed), prefixed by the directory stem (see "
        "the class documentation), with the wells added to the simulator. "
        "Raise OpenGeodeDataError, with the report of check(model, problem), "
        "if the problem cannot be simulated: the directory is then not "
        "created. It may still raise OpenGeodeDataError on geometry issues "
        "found while meshing, which check does not see: no directory is "
        "created either. The warnings of the report are logged. "
        "The GIL is released during the call.";

    constexpr auto OGS_WRITE_DOC =
        "Write the OGS input files of the problem on the model in the "
        "directory (created if needed), prefixed by the directory stem (see "
        "the class documentation), with the wells and heat source points "
        "added to the simulator. Raise OpenGeodeDataError, with the report of "
        "check(model, problem), if the problem cannot be simulated: the "
        "directory is then not created. It may still raise OpenGeodeDataError "
        "on geometry issues found while meshing, which check does not see "
        "(e.g. a point heat source whose points are all outside the model): "
        "no directory is created either. The warnings of the "
        "report are logged. The GIL is released during the call.";

    // A simulator class on its Geosciences base class (bound by
    // opengeode_geosciences): supported_simulations, parameters and check
    // are inherited from it
    template < typename Simulator, typename Model >
    pybind11::class_< Simulator, geode::Simulator< Model > > define_simulator(
        pybind11::module_& module,
        const char* name,
        const std::string& doc,
        const char* init_doc,
        const char* well_doc,
        const char* write_doc )
    {
        pybind11::class_< Simulator, geode::Simulator< Model > > simulator(
            module, name, doc.c_str() );
        simulator.def( pybind11::init<>(), init_doc )
            .def( "add_well_perforations", &Simulator::add_well_perforations,
                pybind11::arg( "well_perforations" ), pybind11::arg( "name" ),
                pybind11::keep_alive< 1, 2 >(), well_doc )
            .def( "write_inputs", &Simulator::write_inputs,
                pybind11::arg( "model" ), pybind11::arg( "problem" ),
                pybind11::arg( "directory" ),
                pybind11::call_guard< pybind11::gil_scoped_release >(),
                write_doc );
        return simulator;
    }

    template < typename Model >
    void define_geos_simulator(
        pybind11::module_& module, const char* name, const std::string& doc )
    {
        define_simulator< geode::GeosSimulator< Model >, Model >( module, name,
            doc, "Build a simulator without well perforations", GEOS_WELL_DOC,
            GEOS_WRITE_DOC );
    }

    template < typename Model >
    void define_ogs_simulator( pybind11::module_& module, const char* name )
    {
        using Simulator = geode::OgsSimulator< Model >;
        define_simulator< Simulator, Model >( module, name, OGS_SIMULATOR_DOC,
            "Build a simulator without well perforations nor heat source "
            "points",
            OGS_WELL_DOC, OGS_WRITE_DOC )
            .def( "add_heat_source_points", &Simulator::add_heat_source_points,
                pybind11::arg( "points" ), pybind11::arg( "name" ),
                pybind11::keep_alive< 1, 2 >(), OGS_HEAT_DOC );
    }
} // namespace

PYBIND11_MODULE( opengeode_geosciencesio_py_model, module )
{
    module.doc() =
        "OpenGeode-GeosciencesIO model formats: registers in the OpenGeode "
        "factories the readers and writers of StructuralModel (Gocad ML and "
        "LSO), the Shapefile reader of Section, the Gocad ML and FEM writers "
        "of BRep, the Skua reader of HorizonsStack and the Well readers, and "
        "binds apply_petrel_well_tops, the GEOS and OGS (OpenGeoSys) "
        "simulators of BRep and StructuralModel (BRepGeosSimulator..., "
        "deriving from the BRepSimulator and StructuralModelSimulator of "
        "opengeode_geosciences)";
    geode::import_binding_dependency( module, "opengeode" );
    geode::import_binding_dependency( module, "opengeode_io" );
    geode::import_binding_dependency( module, "opengeode_geosciences" );
    // The base classes of the simulators
    geode::import_binding_dependency(
        module, "opengeode_geosciences.opengeode_geosciences_py_simulation" );
    pybind11::class_< geode::OpenGeodeGeosciencesIOModelLibrary >( module,
        "OpenGeodeGeosciencesIOModelLibrary",
        "Initialization of the OpenGeode-GeosciencesIO model library" )
        .def_static( "initialize",
            &geode::OpenGeodeGeosciencesIOModelLibrary::initialize,
            "Register the model readers and writers (Well readers included) "
            "in the OpenGeode factories; also "
            "initializes the OpenGeode-Geosciences explicit, implicit and "
            "simulation libraries and the OpenGeode-GeosciencesIO and "
            "OpenGeode-IO mesh libraries; calling it again has no effect" );
    define_geos_simulator< geode::BRep >(
        module, "BRepGeosSimulator", GEOS_SIMULATOR_DOC );
    define_geos_simulator< geode::StructuralModel >( module,
        "StructuralModelGeosSimulator",
        std::string{ GEOS_SIMULATOR_DOC } + STRUCTURAL_MODEL_GEOS_DOC );
    define_ogs_simulator< geode::BRep >( module, "BRepOgsSimulator" );
    define_ogs_simulator< geode::StructuralModel >(
        module, "StructuralModelOgsSimulator" );
    module.def(
        "apply_petrel_well_tops",
        []( const pybind11::list& wells, std::string_view filename ) {
            // Well is move-only: clone the Wells of the list (with the GIL
            // held), so that the caller's Wells are never modified
            std::vector< geode::Well > clones;
            clones.reserve( wells.size() );
            for( const auto& well : wells )
            {
                clones.push_back( well.cast< const geode::Well& >().clone() );
            }
            std::vector< geode::Well > result;
            {
                const pybind11::gil_scoped_release release;
                result = geode::apply_petrel_well_tops(
                    std::move( clones ), filename );
            }
            pybind11::list output;
            for( auto& well : result )
            {
                output.append( pybind11::cast( std::move( well ) ) );
            }
            return output;
        },
        pybind11::arg( "wells" ), pybind11::arg( "filename" ),
        "Apply a Petrel well tops file (BEGIN HEADER ... END HEADER with at "
        "least the columns Well, Surface and MD) to the Wells: each top is "
        "matched by name with the Well of its Well column and becomes a "
        "Corner at its measured depth in a Horizon named after the Surface "
        "(created if needed). Tops of unknown Wells, without a valid "
        "measured depth or outside the abscissa range of their Well are "
        "skipped with a warning. The Wells with tops are rebuilt (name, "
        "logs, geographic CRS, Horizons and StratigraphicUnits are kept). "
        "The given Wells are not modified: the call works on clones and "
        "returns a new list, with the Wells in the input order. Raise an "
        "error if the file cannot be read." );
    geode::document_missing_constructors( module );
}
