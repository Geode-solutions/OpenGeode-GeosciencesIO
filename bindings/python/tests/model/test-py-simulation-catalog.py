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

"""The simulation catalogue of the simulators of OpenGeode-GeosciencesIO (GEOS
and OGS): the simulations they support, the parameters of a simulation, their
solver options, defaults, allowed values and bounds as Python values."""

import geode_test_env

import opengeode
import opengeode_geosciences as geosciences
import opengeode_geosciencesio

Simulation = geosciences.Simulation

SIMULATORS = {
    "geos": opengeode_geosciencesio.BRepGeosSimulator(),
    "ogs": opengeode_geosciencesio.BRepOgsSimulator(),
}


def check(condition, message):
    if not condition:
        raise ValueError(f"[Test] {message}")


def parameters(simulator, simulation):
    return SIMULATORS[simulator].parameters(geosciences.simulation_description(simulation))


def parameter(simulator, simulation, name):
    for found in parameters(simulator, simulation):
        if found.name == name:
            return found
    raise ValueError(f"[Test] {simulator} {simulation.name}: no parameter {name}")


def test_supported_simulations():
    for name, simulator in SIMULATORS.items():
        check(
            Simulation.poromechanics in simulator.supported_simulations(),
            f"{name} supports poromechanics",
        )
    check(
        Simulation.multiphase_poromechanics in SIMULATORS["geos"].supported_simulations(),
        "GEOS supports multiphase_poromechanics",
    )
    check(
        Simulation.multiphase_poromechanics not in SIMULATORS["ogs"].supported_simulations(),
        f"OGS supported simulations: {SIMULATORS['ogs'].supported_simulations()}",
    )
    check(
        SIMULATORS["geos"].supported_simulations()
        == [simulation.type for simulation in geosciences.simulations()],
        "GEOS supports every simulation of the catalogue",
    )


def test_unsupported_simulation():
    # The parameters are given even for a simulation the simulator does not
    # support: supported_simulations tells which ones it runs
    check(
        len(parameters("ogs", Simulation.multiphase_poromechanics)) > 0,
        "OGS multiphase_poromechanics parameters",
    )


def test_solver_options():
    tol = parameter("geos", Simulation.poromechanics, "poromechanicsNonlinear/newtonTol")
    check(tol.default_value == 1e-6, f"newtonTol default {tol.default_value}")
    check(type(tol.default_value) is float, "newtonTol default is a float")
    check(tol.group == geosciences.ParameterGroup.simulator_parameters, "newtonTol group")
    check(tol.target == geosciences.ParameterTarget.problem, "newtonTol target")
    check(tol.value_type == geosciences.ParameterValueType.number, "newtonTol type")
    max_iter = parameter(
        "geos", Simulation.poromechanics, "poromechanicsNonlinear/newtonMaxIter"
    )
    check(max_iter.default_value == 15, f"newtonMaxIter default {max_iter.default_value}")
    check(type(max_iter.default_value) is int, "newtonMaxIter default is an int")
    solver = parameter(
        "geos", Simulation.poromechanics, "poromechanicsLinear/solverType"
    )
    check(solver.default_value == "fgmres", f"solverType default {solver.default_value}")
    check(type(solver.default_value) is str, "solverType default is a str")
    reltols = parameter("ogs", Simulation.poromechanics, "convergence/reltols")
    check(reltols.is_list, "reltols is a list")
    check(reltols.value_type == geosciences.ParameterValueType.number, "reltols type")
    check(reltols.default_value == [1e-10] * 4, f"reltols default {reltols.default_value}")
    iterations = parameter("ogs", Simulation.poromechanics, "time_stepping/number_iterations")
    check(
        iterations.is_list
        and iterations.value_type == geosciences.ParameterValueType.integer,
        "number_iterations is a list of integers",
    )
    check(iterations.default_value == [5, 8, 15], "number_iterations default")
    check(
        all(type(value) is int for value in iterations.default_value),
        "number_iterations values are ints",
    )
    ogs_type = parameter("ogs", Simulation.poromechanics, "nonlinear/type")
    check(ogs_type.default_value == "Newton", "OGS nonlinear type default")
    check(
        ogs_type.group == geosciences.ParameterGroup.simulator_parameters,
        "OGS option group",
    )


def test_defaults():
    binary = parameter("geos", Simulation.poromechanics, "output_binary")
    check(binary.default_value is True, f"output_binary default {binary.default_value!r}")
    check(binary.value_type == geosciences.ParameterValueType.boolean, "binary type")
    gravity = parameter("ogs", Simulation.poromechanics, "gravity")
    check(
        list(gravity.default_value) == [0.0, 0.0, -9.81],
        f"gravity default {gravity.default_value}",
    )
    check(
        all(type(value) is float for value in gravity.default_value),
        "gravity components are floats",
    )
    check(gravity.value_type == geosciences.ParameterValueType.vector3, "gravity type")
    check(
        parameter("geos", Simulation.poromechanics, "fluid_type").default_value is None,
        "no default for fluid_type",
    )


def test_options():
    for name in ("geos", "ogs"):
        fluid = parameter(name, Simulation.poromechanics, "fluid_type")
        check(
            [option.value for option in fluid.options] == ["SinglePhaseFluid"],
            f"{name} fluid options",
        )
        nested = [option.parameters for option in fluid.options][0]
        check(
            "fluid_reference_density" in [item.name for item in nested],
            f"{name} nested fluid_reference_density",
        )
    check(
        [
            option.value
            for option in parameter("ogs", Simulation.multiphase_flow, "fluid_type").options
        ]
        == ["DeadOilFluid"],
        "OGS multiphase_flow fluid options",
    )
    check(
        "DeadOilFluid"
        in [
            option.value
            for option in parameter("geos", Simulation.multiphase_flow, "fluid_type").options
        ],
        "GEOS multiphase_flow has DeadOilFluid",
    )


def test_bounds():
    porosity = parameter("geos", Simulation.poromechanics, "material_porosity")
    check(
        (porosity.minimum.value, porosity.minimum.inclusive) == (0.0, False),
        "porosity minimum (0 not inclusive)",
    )
    check(
        (porosity.maximum.value, porosity.maximum.inclusive) == (1.0, True),
        "porosity maximum (1 inclusive)",
    )
    check(
        parameter("geos", Simulation.poromechanics, "gravity").minimum is None,
        "gravity has no minimum",
    )


def test_items():
    check(
        parameter("geos", Simulation.poromechanics, "material_porosity").item == geosciences.ParameterItem.material,
        "material_porosity is filled per material",
    )
    check(
        parameter("geos", Simulation.poromechanics, "initial_pressure").item
        == geosciences.ParameterItem.initial_condition,
        "initial_pressure is filled per initial condition",
    )
    for name in ("fluid_type", "gravity", "porosity", "end_time"):
        check(
            parameter("geos", Simulation.poromechanics, name).item
            == geosciences.ParameterItem.none,
            f"{name} is filled once",
        )
    fluid = parameter("geos", Simulation.multiphase_flow, "fluid_type")
    dead_oil = [option for option in fluid.options if option.value == "DeadOilFluid"]
    nested = {item.name: item.item for item in dead_oil[0].parameters}
    check(nested["pvt_pressures"] == geosciences.ParameterItem.pvt_table, "pvt_pressures per PVT table")
    check(nested["surface_densities"] == geosciences.ParameterItem.none, "surface_densities filled once")


def test_repr():
    for name in ("geos", "ogs"):
        for item in parameters(name, Simulation.poromechanics):
            check(repr(item).startswith("ParameterDescription("), "parameter repr")
            for option in item.options:
                check(repr(option).startswith("ParameterOption("), "option repr")
            for bound in (item.minimum, item.maximum):
                if bound is not None:
                    check(repr(bound).startswith("ParameterBound("), "bound repr")


if __name__ == "__main__":
    test_supported_simulations()
    test_unsupported_simulation()
    test_solver_options()
    test_defaults()
    test_options()
    test_bounds()
    test_items()
    test_repr()
