# -*- coding: utf-8 -*-
# Copyright (c) 2019 - 2026 Geode-solutions
#
# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:
#
# The above copyright notice and this permission notice shall be included in
# all copies or substantial portions of the Software.
#
# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

"""The GEOS simulators of OpenGeode-GeosciencesIO: their Geosciences
base class, the catalogue, the check and write_inputs, the well perforations
they keep alive, the refused names and problems (no directory created) and the
release of the GIL."""

import gc
import os
import tempfile
import weakref

import geode_test_env

import opengeode
import opengeode_geosciences as geosciences
import opengeode_geosciencesio as geosciences_io

DATA = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../tests/data"))

# name: (model, simulator, command and results file of the docstring)
SIMULATORS = {
    "BRepGeosSimulator": ("BRep", "GEOS", ["geosx -i <prefix>_simulation.xml", "vtkOutput.pvd"]),
    "StructuralModelGeosSimulator": (
        "StructuralModel",
        "GEOS",
        ["geosx -i <prefix>_simulation.xml", "vtkOutput.pvd"],
    ),
}


def check(condition, message):
    if not condition:
        raise ValueError("[Test] " + message)


def expect_data_error(function, *args, **kwargs):
    try:
        function(*args, **kwargs)
    except opengeode.OpenGeodeDataError as error:
        return error
    raise ValueError("[Test] OpenGeodeDataError expected")


def load_picasso():
    """Picasso with a boundary pressure on its east side"""
    filename = os.path.join(DATA, "picasso.og_brep")
    model = opengeode.load(opengeode.BRep, filename)
    side = model.bounding_box().max().value(0)
    attribute_id = opengeode.uuid()
    values = opengeode.AttributeValuesDouble()
    values.default_value = 1e7
    for surface in model.surfaces():
        box = surface.mesh().bounding_box()
        if abs(box.min().value(0) - side) < 1e-3 and abs(box.max().value(0) - side) < 1e-3:
            surface.mesh().polygon_attribute_manager().create_attribute_constant_double(
                "boundary_pressure", attribute_id, values, opengeode.AttributeProperties()
            )
    opengeode.BRepBuilder(model).set_physical_property(
        opengeode.PhysicalPropertyName.boundary_pressure,
        opengeode.Surface3D.component_type_static(),
        attribute_id,
    )
    return model


def model_of(kind):
    model = load_picasso()
    return model if kind == "BRep" else geosciences.StructuralModel(model)


def rock():
    material = geosciences.Material()
    material.name = "rock"
    material.pore_compressibility = 1e-9
    material.reference_pressure = 1e7
    material.porosity = 0.2
    material.permeability = [1e-13, 1e-13, 1e-14]
    return material


def single_phase_problem():
    problem = geosciences.PhysicalProblem()
    builder = geosciences.PhysicalProblemBuilder(problem)
    builder.set_name("picasso")
    fluid = geosciences.SinglePhaseFluid(
        [geosciences.Phase.water],
        [geosciences.FluidComponent("water", 0.018)],
        reference_density=1000.0,
        reference_viscosity=1e-3,
        compressibility=4.5e-10,
        viscosibility=0.0,
        reference_pressure=1e5,
    )
    flow = geosciences.SinglePhaseFlow()
    flow.set_fluid(fluid)
    builder.set_flow(flow)
    builder.add_material(rock())
    builder.add_initial_condition(geosciences.UniformInitialCondition([], 1e7))
    builder.set_schedule(geosciences.Schedule(0.0, 1e5, 1e3, 1e4))
    output = geosciences.OutputSettings()
    output.frequency = 5e4
    builder.set_output(output)
    return problem


def with_well(problem, well):
    geosciences.PhysicalProblemBuilder(problem).add_source_term(
        geosciences.SourceTerm(well, "water", 1.0)
    )
    return problem


def model_points(model, vertices):
    """A new PointSet3D of vertices of the first Block mesh: inside the model"""
    mesh = next(iter(model.blocks())).mesh()
    points = opengeode.PointSet3D.create()
    builder = opengeode.PointSetBuilder3D.create(points)
    for vertex in vertices:
        builder.create_point(mesh.point(vertex))
    return points


def test_classes():
    for name, (model, simulator, documented) in SIMULATORS.items():
        cls = getattr(geosciences_io, name, None)
        check(cls is not None, f"{name} is bound")
        base = getattr(geosciences, model + "Simulator")
        check(issubclass(cls, base), f"{name} derives from {base.__name__}")
        other = "StructuralModel" if model == "BRep" else "BRep"
        check(
            not issubclass(cls, getattr(geosciences, other + "Simulator")),
            f"{name} is not a {other}Simulator",
        )
        check(isinstance(cls(), base), f"{name}() is a {base.__name__}")
        for text in documented + [simulator]:
            check(text in cls.__doc__, f"{name} docstring should give {text!r}")
        check(
            "Initialize self" not in cls.__init__.__doc__,
            f"{name}.__init__ has the generic docstring",
        )


def test_base_class():
    simulator = geosciences_io.BRepGeosSimulator()
    check(isinstance(simulator, geosciences.BRepSimulator), "GEOS BRepSimulator")


def test_point_sets_per_simulator():
    check(
        not hasattr(geosciences_io.BRepGeosSimulator(), "add_heat_source_points"),
        "GEOS refuses heat sources: no heat source points",
    )
    check(
        not hasattr(geosciences_io.StructuralModelGeosSimulator, "add_heat_source_points"),
        "GEOS StructuralModel: no heat source points",
    )
    for name in SIMULATORS:
        cls = getattr(geosciences_io, name)
        check(hasattr(cls, "add_well_perforations"), f"{name}.add_well_perforations")
        check(hasattr(cls, "write_inputs"), f"{name}.write_inputs")


def test_signatures():
    for name, (model, _, _) in SIMULATORS.items():
        cls = getattr(geosciences_io, name)
        methods = {
            "add_well_perforations": "(self, well_perforations, name)",
            "write_inputs": "(self, model, problem, directory)",
        }
        for method, arguments in methods.items():
            doc = vars(cls)[method].__doc__
            first = doc.splitlines()[0]
            for argument in arguments[1:-1].split(", ")[1:]:
                check(f"{argument}:" in first, f"{name}.{method} argument {argument}: {first}")
            check("arg0" not in doc, f"{name}.{method} has unnamed arguments")
            check(len(doc.splitlines()) > 2, f"{name}.{method} has a docstring")
        check(
            f"model: {'opengeode_py_model.BRep' if model == 'BRep' else 'opengeode_geosciences_py_explicit.StructuralModel'}"
            in vars(cls)["write_inputs"].__doc__,
            f"{name}.write_inputs model type",
        )


def test_geos_workflow(directory):
    simulator = geosciences_io.BRepGeosSimulator()
    supported = simulator.supported_simulations()
    check("single_phase_flow" in supported, f"GEOS supported simulations: {supported}")
    check("multiphase_poromechanics" in supported, "GEOS runs multiphase_poromechanics")
    parameters = simulator.parameters(
        simulation=geosciences.simulation_description("single_phase_flow")
    )
    check(
        any(item.group == geosciences.ParameterGroup.simulator_parameters for item in parameters),
        "GEOS parameters end with its solver options",
    )
    model = load_picasso()
    problem = single_phase_problem()
    report = simulator.check(model=model, problem=problem)
    check(report.is_simulable(), f"Picasso should be simulable by GEOS:\n{report.string()}")
    check(report.simulator() == "GEOS", "GEOS report")
    target = os.path.join(directory, "geos_out", ".", "picasso_geos") + os.sep
    check(
        simulator.write_inputs(model=model, problem=problem, directory=target) is None,
        "write_inputs returns nothing",
    )
    deck = os.path.join(directory, "geos_out", "picasso_geos", "picasso_geos_simulation.xml")
    check(os.path.isfile(deck), "The GEOS deck should be written")
    with open(deck) as file:
        check("<SinglePhaseFVM" in file.read(), "The deck should describe the problem")


def test_keeps_points(directory):
    model = load_picasso()
    geos = geosciences_io.BRepGeosSimulator()
    references = []

    def add_points():
        well = model_points(model, [50])
        references.append(weakref.ref(well))
        geos.add_well_perforations(well_perforations=well, name="W1")

    add_points()
    gc.collect()
    check(
        all(reference() is not None for reference in references),
        "The simulators keep their point sets alive",
    )
    geos_problem = with_well(single_phase_problem(), "W1")
    report = geos.check(model, geos_problem)
    check(report.is_simulable(), f"The kept well is used:\n{report.string()}")
    geos.write_inputs(model, geos_problem, os.path.join(directory, "kept_geos"))
    check(
        os.path.isfile(os.path.join(directory, "kept_geos", "kept_geos_well0.vtp")),
        "The kept well perforations are written",
    )
    del geos
    gc.collect()
    check(
        all(reference() is None for reference in references),
        "The point sets are released with their simulator",
    )


def test_structural_model(directory):
    brep = load_picasso()
    simulator = geosciences_io.StructuralModelGeosSimulator()
    report = simulator.check(
        geosciences.StructuralModel(brep), single_phase_problem()
    )
    check(report.is_simulable(), f"Picasso is simulable:\n{report.string()}")
    # A material on a Block of a StratigraphicUnit: GEOS exports the unit
    model = geosciences.StructuralModel(brep)
    builder = geosciences.StructuralModelBuilder(model)
    unit = model.stratigraphic_unit(builder.add_stratigraphic_unit())
    block = next(iter(model.blocks()))
    builder.add_block_in_stratigraphic_unit(block, unit)
    problem = single_phase_problem()
    material = rock()
    material.name = "unit"
    material.regions = [block.id()]
    geosciences.PhysicalProblemBuilder(problem).add_material(material)
    report = simulator.check(model, problem)
    check(
        not report.is_simulable() and "instead of its Blocks" in report.string(),
        f"A material on a merged Block is reported:\n{report.string()}",
    )
    folder = os.path.join(directory, "merged")
    error = expect_data_error(simulator.write_inputs, model, problem, folder)
    check("instead of its Blocks" in error.message, "write_inputs gives the report")
    check(not os.path.exists(folder), "A refused StructuralModel creates no directory")


def test_invalid_point_set_names():
    points = opengeode.PointSet3D.create()
    opengeode.PointSetBuilder3D.create(points).create_point(opengeode.Point3D([1.0, 1.0, 1.0]))
    for name in SIMULATORS:
        simulator = getattr(geosciences_io, name)()
        add = simulator.add_well_perforations
        add(points, "W_1-a")
        for bad in ["", "W 1", "W,1", "W{1}", "W_1-a"]:
            error = expect_data_error(add, points, bad)
            check(
                "[GeosSimulator]" in error.message,
                f"{name}.{add.__name__}({bad!r}): {error.message}",
            )
        add(points, "W2")


def test_refused(directory):
    model = load_picasso()
    problem = with_well(single_phase_problem(), "W1")
    for name, message in [
        ("BRepGeosSimulator", "[GeosSimulator] Cannot write the GEOS simulation deck."),
    ]:
        simulator = getattr(geosciences_io, name)()
        report = simulator.check(model, problem)
        check(
            not report.is_simulable() and 'Source term on well "W1"' in report.string(),
            f"{name}: a well never added is reported:\n{report.string()}",
        )
        folder = os.path.join(directory, "refused_" + name)
        error = expect_data_error(simulator.write_inputs, model, problem, os.path.join(folder, "case"))
        check(message in error.message and "W1" in error.message, f"{name}: {error.message}")
        check(not os.path.exists(folder), f"{name}: a refused problem creates no directory")


def test_gil_release(directory):
    model = load_picasso()
    problem = single_phase_problem()
    for name in ["BRepGeosSimulator"]:
        simulator = getattr(geosciences_io, name)()
        report = geode_test_env.assert_gil_released(
            lambda: simulator.check(model, problem), deadline=60.0, name=name + ".check"
        )
        check(report.is_simulable(), f"{name}: the released check returns its report")
        folder = os.path.join(directory, "gil_" + name)
        geode_test_env.assert_gil_released(
            lambda: simulator.write_inputs(model, problem, folder),
            deadline=60.0,
            name=name + ".write_inputs",
        )
        check(os.path.isdir(folder), f"{name}: written with the GIL released")


def test_directory_errors():
    for name, (kind, _, _) in SIMULATORS.items():
        simulator = getattr(geosciences_io, name)()
        for bad in ["", "/"]:
            error = expect_data_error(
                simulator.write_inputs, model_of(kind), single_phase_problem(), bad
            )
            check("must not be empty" in error.message, f"{name}: message for {bad!r}")


def test_write_twice(directory):
    for name, (kind, _, _) in SIMULATORS.items():
        simulator = getattr(geosciences_io, name)()
        model = model_of(kind)
        folder = os.path.join(directory, "twice_" + name)
        simulator.write_inputs(model, single_phase_problem(), folder)
        files = sorted(os.listdir(folder))
        check(f"twice_{name}.vtu" in files, f"{name}: mesh missing in {files}")
        simulator.write_inputs(model, single_phase_problem(), folder)
        check(sorted(os.listdir(folder)) == files, f"{name}: files of the second write")


def test_initialize():
    for library in [
        geosciences_io.OpenGeodeGeosciencesIOMeshLibrary,
        geosciences_io.OpenGeodeGeosciencesIOModelLibrary,
    ]:
        name = library.__name__
        check(library.__doc__, f"No docstring for {name}")
        check(library.initialize.__doc__, f"No docstring for {name}.initialize")
        check(
            isinstance(library.__dict__["initialize"], staticmethod),
            f"{name}.initialize should be static",
        )
        check(
            "Initialize self" not in (library.__init__.__doc__ or ""),
            f"{name} should document its missing constructor",
        )
        try:
            library()
        except TypeError:
            pass
        else:
            raise ValueError(f"[Test] {name} should not be constructible")
        library.initialize()
        library.initialize()


if __name__ == "__main__":
    test_initialize()
    test_directory_errors()
    test_classes()
    test_base_class()
    test_point_sets_per_simulator()
    test_signatures()
    test_invalid_point_set_names()
    with tempfile.TemporaryDirectory() as directory:
        test_geos_workflow(directory)
        test_keeps_points(directory)
        test_structural_model(directory)
        test_refused(directory)
        test_gil_release(directory)
        test_write_twice(directory)
