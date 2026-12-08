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

#include <string_view>
#include <utility>
#include <vector>

#include <geode/bindings/python/common.hpp>

#include <geode/mesh/core/point_set.hpp>

#include <geode/geosciences/explicit/representation/core/structural_model.hpp>
#include <geode/geosciences/explicit/representation/core/well.hpp>
#include <geode/geosciences/simulation/core/physical_problem.hpp>

#include <geode/geosciences_io/model/helpers/brep_geos_export.hpp>
#include <geode/geosciences_io/model/helpers/petrel_well_tops.hpp>
#include <geode/geosciences_io/model/helpers/structural_model_geos_export.hpp>

#include <pybind11/pybind11.h>

namespace
{
    template < typename Exporter, typename Model >
    void define_geos_exporter(
        pybind11::module_& module, const char* name, const char* class_doc )
    {
        pybind11::class_< Exporter >( module, name, class_doc )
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
                "Add the points of a well perforations (copied at once) under "
                "the given name, which must be non empty, contain no space, "
                "comma nor brace and be different from the previous ones "
                "(OpenGeodeDataError otherwise)." )
            .def( "set_physical_problem", &Exporter::set_physical_problem,
                pybind11::arg( "problem" ), pybind11::keep_alive< 1, 2 >(),
                "Write a full simulation deck (solvers, fluid, rock, initial "
                "conditions, events) described by the PhysicalProblem; "
                "without it, only the mesh, wells and boundary conditions "
                "are written. The exporter keeps the problem alive." )
            .def( "run", &Exporter::run,
                pybind11::call_guard< pybind11::gil_scoped_release >(),
                "Write the GEOS files in the directory; raises "
                "OpenGeodeDataError if the model or the problem cannot be "
                "exported. The GIL is released during the export." );
    }
} // namespace

PYBIND11_MODULE( opengeode_geosciencesio_py_model, module )
{
    module.doc() =
        "OpenGeode-GeosciencesIO model formats: registers in the OpenGeode "
        "factories the readers and writers of StructuralModel (Gocad ML and "
        "LSO), the Shapefile reader of Section, the Gocad ML and FEM writers "
        "of BRep, the Skua reader of HorizonsStack, the Well readers and the "
        "GEOS simulation checker, and binds apply_petrel_well_tops and the "
        "GEOS exporters of BRep and StructuralModel";
    geode::import_binding_dependency( module, "opengeode" );
    geode::import_binding_dependency( module, "opengeode_io" );
    geode::import_binding_dependency( module, "opengeode_geosciences" );
    pybind11::class_< geode::OpenGeodeGeosciencesIOModelLibrary >( module,
        "OpenGeodeGeosciencesIOModelLibrary",
        "Initialization of the OpenGeode-GeosciencesIO model library" )
        .def_static( "initialize",
            &geode::OpenGeodeGeosciencesIOModelLibrary::initialize,
            "Register the model readers and writers (Well readers included), "
            "and the GEOS "
            "simulation checker, in the OpenGeode factories; also "
            "initializes the OpenGeode-Geosciences explicit, implicit and "
            "simulation libraries and the OpenGeode-GeosciencesIO and "
            "OpenGeode-IO mesh libraries; calling it again has no effect" );
    define_geos_exporter< geode::BRepGeosExporter, geode::BRep >( module,
        "BRepGeosExporter",
        "Export of a BRep (its blocks) as a GEOS simulation input" );
    define_geos_exporter< geode::StructuralModelGeosExporter,
        geode::StructuralModel >( module, "StructuralModelGeosExporter",
        "Export of a StructuralModel (its blocks) as a GEOS simulation "
        "input" );
    module.def(
        "apply_petrel_well_tops",
        []( const pybind11::list& wells, std::string_view filename ) {
            // Well is move-only: move the Wells out of the Python objects
            // with the GIL held, then release it for the file reading
            std::vector< geode::Well > moved;
            moved.reserve( wells.size() );
            for( const auto& well : wells )
            {
                moved.push_back( std::move( well.cast< geode::Well& >() ) );
            }
            std::vector< geode::Well > result;
            {
                const pybind11::gil_scoped_release release;
                result = geode::apply_petrel_well_tops(
                    std::move( moved ), filename );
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
        "The Wells of the list are consumed (moved from, so the Python "
        "objects of the argument must not be used afterwards): use the "
        "returned list, which has the Wells in the input order. Raise an "
        "error if the file cannot be read." );
    geode::document_missing_constructors( module );
}
