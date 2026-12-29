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
#include <geode/bindings/python/doc.hpp>

#include "../docstrings.hpp"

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
    // Python remarks of the simulator classes, after their header text
    constexpr auto SIMULATOR_PYTHON_DOC =
        "\n\nIn Python: load the results with "
        "opengeode.load_brep_time_series; supported_simulations, parameters "
        "and check are bound on the base class.";

    constexpr auto KEEP_ALIVE_DOC =
        "\n\nIn Python, the simulator keeps the points alive.";

    constexpr auto GIL_DOC = "\n\nThe GIL is released during the call.";

    // A simulator class on its Geosciences base class (bound by
    // opengeode_geosciences): supported_simulations, parameters and check
    // are inherited from it
    template < typename Simulator, typename Model >
    pybind11::class_< Simulator, geode::Simulator< Model > > define_simulator(
        pybind11::module_& module,
        const char* name,
        const char* doc,
        const char* init_doc,
        const char* well_doc,
        const char* write_doc )
    {
        pybind11::class_< Simulator, geode::Simulator< Model > > simulator(
            module, name,
            ( std::string{ doc } + SIMULATOR_PYTHON_DOC ).c_str() );
        simulator.def( pybind11::init<>(), init_doc )
            .def( "add_well_perforations", &Simulator::add_well_perforations,
                pybind11::arg( "well_perforations" ), pybind11::arg( "name" ),
                pybind11::keep_alive< 1, 2 >(),
                ( std::string{ well_doc } + KEEP_ALIVE_DOC ).c_str() )
            .def( "write_inputs", &Simulator::write_inputs,
                pybind11::arg( "model" ), pybind11::arg( "problem" ),
                pybind11::arg( "directory" ),
                pybind11::call_guard< pybind11::gil_scoped_release >(),
                ( std::string{ write_doc } + GIL_DOC ).c_str() );
        return simulator;
    }

    template < typename Model >
    void define_geos_simulator( pybind11::module_& module, const char* name )
    {
        define_simulator< geode::GeosSimulator< Model >, Model >( module, name,
            DOC( GeosSimulator ), DOC( GeosSimulator, GeosSimulator ),
            DOC( GeosSimulator, add_well_perforations ),
            DOC( GeosSimulator, write_inputs ) );
    }

    template < typename Model >
    void define_ogs_simulator( pybind11::module_& module, const char* name )
    {
        using Simulator = geode::OgsSimulator< Model >;
        define_simulator< Simulator, Model >( module, name, DOC( OgsSimulator ),
            DOC( OgsSimulator, OgsSimulator ),
            DOC( OgsSimulator, add_well_perforations ),
            DOC( OgsSimulator, write_inputs ) )
            .def( "add_heat_source_points", &Simulator::add_heat_source_points,
                pybind11::arg( "points" ), pybind11::arg( "name" ),
                pybind11::keep_alive< 1, 2 >(),
                ( std::string{ DOC( OgsSimulator, add_heat_source_points ) }
                    + KEEP_ALIVE_DOC )
                    .c_str() );
    }
} // namespace

PYBIND11_MODULE( opengeode_geosciencesio_py_model, module )
{
    module.doc() =
        "OpenGeode-GeosciencesIO model formats: registers in the OpenGeode "
        "factories the readers and writers of StructuralModel (Gocad ML and "
        "LSO, FEFLOW smh3d read only), the Shapefile reader of Section, the "
        "Gocad ML and FEM writers of BRep, the Skua reader of HorizonsStack "
        "and the Well readers, and binds apply_petrel_well_tops, the "
        "GEOS and OGS (OpenGeoSys) simulators of BRep and StructuralModel "
        "(BRepGeosSimulator..., deriving from the BRepSimulator and "
        "StructuralModelSimulator of opengeode_geosciences)";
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
    define_geos_simulator< geode::BRep >( module, "BRepGeosSimulator" );
    define_geos_simulator< geode::StructuralModel >(
        module, "StructuralModelGeosSimulator" );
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
        DOC(
            apply_petrel_well_tops ) "\n\nIn Python, the given Wells are not "
                                     "consumed: the binding works on clones." );
    geode::document_missing_constructors( module );
}
