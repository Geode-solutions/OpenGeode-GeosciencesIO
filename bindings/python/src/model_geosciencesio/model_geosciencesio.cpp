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

#include <geode/geosciences_io/model/helpers/brep_geos_export.hpp>
#include <geode/geosciences_io/model/helpers/brep_ogs_export.hpp>
#include <geode/geosciences_io/model/helpers/geos_simulator.hpp>
#include <geode/geosciences_io/model/helpers/petrel_well_tops.hpp>
#include <geode/geosciences_io/model/helpers/structural_model_geos_export.hpp>
#include <geode/geosciences_io/model/helpers/structural_model_ogs_export.hpp>

#include <pybind11/pybind11.h>

namespace
{
    // Docstrings of the parts of an exporter that depend on its simulator
    struct SimulationExporterDocs
    {
        const char* class_doc;
        const char* well_name_rule;
        const char* heat_source_doc;
        const char* problem_doc;
        const char* run_doc;
    };

    template < typename Exporter, typename Model >
    void define_simulation_exporter( pybind11::module_& module,
        const char* name,
        const SimulationExporterDocs& docs )
    {
        pybind11::class_< Exporter >( module, name, docs.class_doc )
            .def( pybind11::init< const Model&, std::string_view >(),
                pybind11::arg( "model" ), pybind11::arg( "files_directory" ),
                pybind11::keep_alive< 1, 2 >(),
                "Prepare the export of the model in the directory "
                "files_directory, which is created if needed. The directory "
                "name (without its parent) is the prefix of the written files "
                "and must not be empty (OpenGeodeDataError otherwise). The "
                "exporter keeps the model alive." )
            .def( "add_well_perforations", &Exporter::add_well_perforations,
                pybind11::arg( "well_perforations" ), pybind11::arg( "name" ),
                docs.well_name_rule )
            .def( "add_heat_source_points", &Exporter::add_heat_source_points,
                pybind11::arg( "points" ), pybind11::arg( "name" ),
                docs.heat_source_doc )
            .def( "set_physical_problem", &Exporter::set_physical_problem,
                pybind11::arg( "problem" ), pybind11::keep_alive< 1, 2 >(),
                docs.problem_doc )
            .def( "run", &Exporter::run,
                pybind11::call_guard< pybind11::gil_scoped_release >(),
                docs.run_doc );
    }

    constexpr SimulationExporterDocs GEOS_DOCS{ nullptr,
        "Add the points of a well perforations (copied at once) under "
        "the given name, which must be non empty, contain no space, "
        "comma nor brace and be different from the previous ones "
        "(OpenGeodeDataError otherwise).",
        "Add the points (copied at once) of the point HeatSource of the "
        "problem with this name; raises OpenGeodeDataError if points of "
        "this name were already added. GEOS has no energy source term: "
        "run() refuses a problem with heat sources.",
        "Write a full simulation deck (solvers, fluid, rock, initial "
        "conditions, events) described by the PhysicalProblem; "
        "without it, only the mesh, wells and boundary conditions "
        "are written. The exporter keeps the problem alive.",
        "Write the GEOS files in the directory; raises "
        "OpenGeodeDataError if the model or the problem cannot be "
        "exported. The GIL is released during the export." };

    constexpr SimulationExporterDocs OGS_DOCS{ nullptr,
        "Add the points of a well perforations (copied at once) under "
        "the given name, which must be non empty, contain only letters, "
        "digits, '_' and '-' and be different from the previous ones "
        "(OpenGeodeDataError otherwise). Each point gives the vertex "
        "nearest to it of the cell containing it (points outside the "
        "model are ignored with a warning); a source term rate on the "
        "well is split evenly over these vertices.",
        "Add the points (copied at once) of the point HeatSource of the "
        "problem with this name; raises OpenGeodeDataError if points of "
        "this name were already added. Each point gives the vertex nearest "
        "to it of the cell containing it (points outside the model are "
        "ignored with a warning, and run() raises OpenGeodeDataError if "
        "none is inside); the heat source power is split evenly over these "
        "vertices.",
        "Write the OGS project file (process, media, parameters, initial "
        "and boundary conditions, time loop, solvers) described by the "
        "PhysicalProblem: LIQUID_FLOW for isothermal single-phase flow, HT "
        "for thermal single-phase flow (heat transport), TWOPHASE_FLOW_PP "
        "for isothermal water-oil DeadOilFluid flow, SMALL_DEFORMATION for "
        "solid mechanics without flow, HYDRO_MECHANICS and "
        "THERMO_HYDRO_MECHANICS for solid mechanics with isothermal and "
        "thermal single-phase flow. The heat sources of HT and "
        "THERMO_HYDRO_MECHANICS heat the vertices of their points (Nodal "
        "source terms) or the cells of their Block (Volumetric source "
        "terms). Without a problem, only the meshes are written. The "
        "exporter keeps the problem alive.",
        "Write the OGS files in the directory: <prefix>.vtu (bulk mesh "
        "with MaterialIDs), one mesh per boundary condition group, one "
        "point mesh per well and, with a problem, one mesh per heat source "
        "and <prefix>.prj; raises "
        "OpenGeodeDataError if the model or the problem cannot be "
        "exported. The GIL is released during the export." };

    SimulationExporterDocs with_class_doc(
        SimulationExporterDocs docs, const char* class_doc )
    {
        docs.class_doc = class_doc;
        return docs;
    }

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

    constexpr auto GEOS_WELL_DOC =
        "Add the perforations of the well with this name, used by the "
        "SourceTerms on this well (perforations outside the model are "
        "ignored with a warning). The simulator keeps the points alive and "
        "reads them in write_inputs (they are not copied: changes made to "
        "them later are seen). Raise OpenGeodeDataError if the name "
        "is empty, already added, or contains whitespace, a comma or a brace "
        "(GEOS list separators).";

    constexpr auto GEOS_WRITE_DOC =
        "Write the GEOS input files of the problem on the model in the "
        "directory (created if needed), prefixed by the directory stem (see "
        "the class documentation), with the wells added to the simulator. "
        "Raise OpenGeodeDataError, with the report of check(model, problem), "
        "if the problem cannot be simulated: the directory is then not "
        "created. It may still raise OpenGeodeDataError on geometry issues "
        "found while meshing, which check does not see. The warnings of the "
        "report are logged. "
        "The GIL is released during the call.";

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
} // namespace

PYBIND11_MODULE( opengeode_geosciencesio_py_model, module )
{
    module.doc() =
        "OpenGeode-GeosciencesIO model formats: registers in the OpenGeode "
        "factories the readers and writers of StructuralModel (Gocad ML and "
        "LSO), the Shapefile reader of Section, the Gocad ML and FEM writers "
        "of BRep, the Skua reader of HorizonsStack and the Well readers, "
        "and binds apply_petrel_well_tops, the GEOS simulators of BRep and "
        "StructuralModel (deriving from the BRepSimulator and "
        "StructuralModelSimulator of opengeode_geosciences) and the GEOS and "
        "OGS (OpenGeoSys) exporters of BRep and StructuralModel";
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
    define_simulation_exporter< geode::BRepGeosExporter, geode::BRep >( module,
        "BRepGeosExporter",
        with_class_doc( GEOS_DOCS,
            "Export of a BRep (its blocks) as a GEOS simulation input" ) );
    define_simulation_exporter< geode::StructuralModelGeosExporter,
        geode::StructuralModel >( module, "StructuralModelGeosExporter",
        with_class_doc( GEOS_DOCS,
            "Export of a StructuralModel (its blocks) as a GEOS simulation "
            "input" ) );
    define_simulation_exporter< geode::BRepOgsExporter, geode::BRep >( module,
        "BRepOgsExporter",
        with_class_doc( OGS_DOCS,
            "Export of a BRep (its blocks) as an OpenGeoSys 6 simulation "
            "input" ) );
    define_simulation_exporter< geode::StructuralModelOgsExporter,
        geode::StructuralModel >( module, "StructuralModelOgsExporter",
        with_class_doc( OGS_DOCS,
            "Export of a StructuralModel (its blocks) as an OpenGeoSys 6 "
            "simulation input" ) );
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
