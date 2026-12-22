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

"""The GEOS and OGS simulators of OpenGeode-GeosciencesIO: their Geosciences
base class, the catalogue, the check and write_inputs, the point sets they
keep alive, the refused names and problems (no directory created) and the
release of the GIL."""

import gc
import os
import tempfile
import weakref

import geode_test_env

import opengeode
import opengeode_geosciences as geosciences
import opengeode_geosciencesio as geosciences_io

Simulation = geosciences.Simulation

DATA = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../../tests/data"))

# name: (model, simulator, command and results file of the docstring)
SIMULATORS = {
    "BRepGeosSimulator": ("BRep", "GEOS", ["geosx -i <prefix>_simulation.xml", "vtkOutput.pvd"]),
    "StructuralModelGeosSimulator": (
        "StructuralModel",
        "GEOS",
        ["geosx -i <prefix>_simulation.xml", "vtkOutput.pvd"],
    ),
    "BRepOgsSimulator": ("BRep", "OGS", ["ogs -o . <prefix>.prj", "<prefix>.pvd"]),
    "StructuralModelOgsSimulator": (
        "StructuralModel",
        "OGS",
        ["ogs -o . <prefix>.prj", "<prefix>.pvd"],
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


def thermal_problem():
    """Thermal single-phase problem (OGS HT) with the point HeatSource probe"""
    problem = geosciences.PhysicalProblem()
    builder = geosciences.PhysicalProblemBuilder(problem)
    fluid_thermal = geosciences.FluidThermalProperties()
    fluid_thermal.specific_heat_capacity = 4182.0
    fluid_thermal.thermal_expansion = 0.0
    fluid_thermal.viscosity_temperature_coefficient = 0.0
    fluid = geosciences.SinglePhaseFluid(
        [geosciences.Phase.water],
        [geosciences.FluidComponent("water", 0.018)],
        reference_density=1000.0,
        reference_viscosity=1e-3,
        compressibility=0.0,
        viscosibility=0.0,
        reference_pressure=1e5,
        thermal=fluid_thermal,
    )
    flow = geosciences.SinglePhaseFlow()
    flow.set_fluid(fluid)
    builder.set_flow(flow)
    material = rock()
    rock_thermal = geosciences.RockThermalProperties()
    rock_thermal.volumetric_heat_capacity = 2e6
    rock_thermal.thermal_conductivity = [2.0, 2.0, 3.0]
    material.thermal = rock_thermal
    builder.add_material(material)
    builder.add_initial_condition(
        geosciences.UniformInitialCondition([], 1e7, temperature=300.0)
    )
    builder.set_thermal(geosciences.ThermalParameters(300.0))
    builder.set_schedule(geosciences.Schedule(0.0, 1e5, 1e3, 1e4))
    output = geosciences.OutputSettings()
    output.frequency = 5e4
    builder.set_output(output)
    builder.add_heat_source(geosciences.HeatSource("probe", None, [geosciences.TimedPower(0.0, 150.0)]))
    return problem


def with_well(problem, well):
    geosciences.PhysicalProblemBuilder(problem).add_source_term(
        geosciences.SourceTerm(well, "water", [geosciences.RateStep(0.0, 1.0)])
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
    check(
        isinstance(geosciences_io.StructuralModelOgsSimulator(), geosciences.StructuralModelSimulator),
        "OGS StructuralModelSimulator",
    )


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
        if "Ogs" in name:
            check(hasattr(cls(), "add_heat_source_points"), f"{name}.add_heat_source_points")


def test_signatures():
    for name, (model, _, _) in SIMULATORS.items():
        cls = getattr(geosciences_io, name)
        methods = {
            "add_well_perforations": "(self, well_perforations, name)",
            "write_inputs": "(self, model, problem, directory)",
        }
        if "Ogs" in name:
            methods["add_heat_source_points"] = "(self, points, name)"
        for method, arguments in methods.items():
            doc = vars(cls)[method].__doc__
            first = doc.splitlines()[0]
            for argument in arguments[1:-1].split(", ")[1:]:
                check(f"{argument}:" in first, f"{name}.{method} argument {argument}: {first}")
            check("arg0" not in doc, f"{name}.{method} has unnamed arguments")
            check(len(doc.splitlines()) > 2, f"{name}.{method} has a docstring")
        # The modules are top-level in a build tree, in their package in a wheel
        model_class = opengeode.BRep if model == "BRep" else geosciences.StructuralModel
        check(
            f"model: {model_class.__module__}.{model_class.__qualname__}"
            in vars(cls)["write_inputs"].__doc__,
            f"{name}.write_inputs model type",
        )


def test_geos_workflow(directory):
    simulator = geosciences_io.BRepGeosSimulator()
    supported = simulator.supported_simulations()
    check(Simulation.single_phase_flow in supported, f"GEOS supported simulations: {supported}")
    check(Simulation.multiphase_poromechanics in supported, "GEOS runs multiphase_poromechanics")
    parameters = simulator.parameters(
        simulation=geosciences.simulation_description(Simulation.single_phase_flow)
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


def test_ogs_workflow(directory):
    simulator = geosciences_io.BRepOgsSimulator()
    supported = simulator.supported_simulations()
    check(Simulation.single_phase_flow in supported, f"OGS supported simulations: {supported}")
    check(
        Simulation.multiphase_poromechanics not in supported,
        "OGS has no process for multiphase_poromechanics",
    )
    # Never raises, even for a simulation the simulator does not support
    simulator.parameters(geosciences.simulation_description(Simulation.multiphase_poromechanics))
    parameters = simulator.parameters(geosciences.simulation_description(Simulation.single_phase_flow))
    check(
        "nonlinear/type" in [item.name for item in parameters],
        "OGS parameters end with its solver options",
    )
    model = load_picasso()
    problem = single_phase_problem()
    report = simulator.check(model, problem)
    check(report.is_simulable(), f"Picasso should be simulable by OGS:\n{report.string()}")
    check(report.simulator() == "OGS", "OGS report")
    simulator.write_inputs(model, problem, os.path.join(directory, "ogs_out", "case"))
    project = os.path.join(directory, "ogs_out", "case", "case.prj")
    check(os.path.isfile(project), "The OGS project should be written")
    with open(project) as file:
        check("LIQUID_FLOW" in file.read(), "The project should describe the problem")


def test_keeps_points(directory):
    model = load_picasso()
    geos = geosciences_io.BRepGeosSimulator()
    ogs = geosciences_io.BRepOgsSimulator()
    references = []

    def add_points():
        well = model_points(model, [50])
        heat = model_points(model, [0, 100, 200])
        references.extend([weakref.ref(well), weakref.ref(heat)])
        geos.add_well_perforations(well_perforations=well, name="W1")
        ogs.add_heat_source_points(points=heat, name="probe")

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
    ogs_problem = thermal_problem()
    report = ogs.check(model, ogs_problem)
    check(report.is_simulable(), f"The kept heat points are used:\n{report.string()}")
    ogs.write_inputs(model, ogs_problem, os.path.join(directory, "kept_ogs"))
    check(
        os.path.isfile(os.path.join(directory, "kept_ogs", "kept_ogs_heat_probe.vtu")),
        "The kept heat source points are written",
    )
    del geos, ogs
    gc.collect()
    check(
        all(reference() is None for reference in references),
        "The point sets are released with their simulator",
    )


def test_structural_model(directory):
    brep = load_picasso()
    for name in ["StructuralModelGeosSimulator", "StructuralModelOgsSimulator"]:
        simulator = getattr(geosciences_io, name)()
        model = geosciences.StructuralModel(brep)
        report = simulator.check(model, single_phase_problem())
        check(report.is_simulable(), f"{name}: Picasso is simulable:\n{report.string()}")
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
    simulator = geosciences_io.StructuralModelGeosSimulator()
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
        context = "[GeosSimulator]" if "Geos" in name else "[OgsSimulator]"
        refused = ["", "W 1", "W,1", "W{1}"]
        adds = [simulator.add_well_perforations]
        if "Ogs" in name:
            refused += ["W.1", "W/1"]
            adds.append(simulator.add_heat_source_points)
        for add in adds:
            add(points, "W_1-a")
            for bad in refused + ["W_1-a"]:
                error = expect_data_error(add, points, bad)
                check(context in error.message, f"{name}.{add.__name__}({bad!r}): {error.message}")
            add(points, "W2")


def test_refused(directory):
    model = load_picasso()
    problem = with_well(single_phase_problem(), "W1")
    for name, message in [
        ("BRepGeosSimulator", "[GeosSimulator] Cannot write the GEOS simulation deck."),
        ("BRepOgsSimulator", "[OgsSimulator] Cannot write the OGS project."),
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
    for name in ["BRepGeosSimulator", "BRepOgsSimulator"]:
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
        test_ogs_workflow(directory)
        test_keeps_points(directory)
        test_structural_model(directory)
        test_refused(directory)
        test_gil_release(directory)
        test_write_twice(directory)
