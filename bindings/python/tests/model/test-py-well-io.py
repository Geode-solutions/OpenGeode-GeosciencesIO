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


"""The Well readers of OpenGeode-GeosciencesIO (gOcad .wl, CSV drillholes with
their markers table, LAS 3, Petrel deviation, Petrel well heads) are reached
through load_well once opengeode_geosciencesio is imported, and the Petrel well
tops are applied with apply_petrel_well_tops."""

import math
import os
import tempfile

import geode_test_env

import opengeode
import opengeode_geosciences as geosciences
import opengeode_geosciencesio as geosciencesio

DATA = os.path.abspath(
    os.path.join(os.path.dirname(__file__), "../../../../tests/data")
)
TOLERANCE = 1e-6

# The files written by the test, removed at exit
OUTPUT_DIRECTORY = tempfile.TemporaryDirectory()


def check(condition, message):
    if not condition:
        raise ValueError("[Test] " + message)


def load(name):
    return geosciences.load_well(os.path.join(DATA, name))


def close(point, answer):
    return all(
        math.isclose(point.value(axis), answer[axis], abs_tol=TOLERANCE)
        for axis in range(3)
    )


def find_well(wells, name):
    found = [well for well in wells if well.name() == name]
    check(len(found) == 1, f"One Well should be called {name}")
    return found[0]


def horizon_corners(well, name):
    """The (abscissa, point of the opengeode.COMPONENT_MESH_3D_CRS_NAME CRS) of the Corners of the
    Horizon called name"""
    horizons = [horizon for horizon in well.horizons() if horizon.name() == name]
    check(len(horizons) == 1, f"One Horizon should be called {name}")
    corners = []
    for corner in well.horizon_items(horizons[0]):
        mesh = corner.mesh()
        trajectory = mesh.coordinate_reference_system_manager3D()
        corners.append(
            (
                mesh.point(0).value(0),
                trajectory.find_coordinate_reference_system(
                    opengeode.COMPONENT_MESH_3D_CRS_NAME
                ).point(0),
            )
        )
    return corners


def check_horizon_corner(well, name, abscissa, position):
    corners = horizon_corners(well, name)
    check(len(corners) == 1, f"One Corner in the Horizon {name}")
    check(
        math.isclose(corners[0][0], abscissa, abs_tol=TOLERANCE),
        f"Wrong abscissa of {name}: {corners[0][0]}",
    )
    check(close(corners[0][1], position), f"Wrong position of {name}")


def horizon_names(well):
    return sorted(horizon.name() for horizon in well.horizons())


def check_registration():
    for extension in ["wl", "dat", "dev", "txt", "csv", "las", "json"]:
        check(
            extension in opengeode.input_extensions(geosciences.Well),
            f"Wells should be readable from .{extension} files",
        )


def check_wl():
    wells = load("well_markers.wl")
    check(len(wells) == 2, "well_markers.wl should give 2 Wells")
    well_a = find_well(wells, "well_a")
    check(
        well_a.nb_corners() == 4 and well_a.nb_lines() == 3,
        "well_a should have 4 Corners and 3 Lines",
    )
    check(horizon_names(well_a) == ["top_A", "top_B"], "Wrong Horizons of well_a")
    check_horizon_corner(well_a, "top_A", 10.0, [103.0, 200.0, 4.0])
    check_horizon_corner(well_a, "top_B", 25.0, [107.5, 200.0, 10.0])
    well_b = find_well(wells, "well_b")
    check(horizon_names(well_b) == ["top_C"], "Wrong Horizons of well_b")
    check(len(horizon_corners(well_b, "top_C")) == 2, "top_C has 2 Corners in well_b")


def check_csv():
    wells = load("drillholes_collars.csv")
    check(len(wells) == 3, "drillholes_collars.csv should give 3 Wells")
    check(
        sorted(well.name() for well in wells) == ["H_GAP", "H_INCL", "H_VERT"],
        "Wrong names of the drillholes",
    )
    # The markers table issue224_collars_markers.csv sits next to the collars
    wells = load("issue224_collars.csv")
    check(len(wells) == 3, "issue224_collars.csv should give 3 Wells")
    well1 = find_well(wells, "W1")
    check(
        horizon_names(well1) == ["base_A", "base_B", "base_C"],
        "Wrong Horizons of W1",
    )
    check(
        well1.nb_corners() == 5 and well1.nb_lines() == 4,
        "W1 should have 5 Corners and 4 Lines",
    )
    check_horizon_corner(well1, "base_A", 8.1, [1000.0, 2000.0, 3756.0 - 8.1])
    check_horizon_corner(well1, "base_C", 68.8, [1000.0, 2000.0, 3756.0 - 68.8])
    check_horizon_corner(
        find_well(wells, "W2"), "base_C", 77.5, [3500.0, 1800.0, 3756.0 - 77.5]
    )
    check(horizon_names(find_well(wells, "W3")) == [], "W3 has no marker")


def last_line(well):
    return max(
        well.lines(), key=lambda line: line.mesh().point(line.mesh().nb_vertices() - 1).value(0)
    )


def check_las():
    wells = load("sample_3.0.las")
    check(len(wells) == 1, "sample_3.0.las should give 1 Well")
    well = wells[0]
    check(well.name() == "ANY ET AL 12-34-12-34", "Wrong LAS Well name")
    check(
        well.nb_corners() == 6 and well.nb_lines() == 5 and well.nb_horizons() == 3,
        "Wrong structure of the LAS 3 Well",
    )
    check(
        horizon_names(well) == ["Basal Quartz", "Colony", "Viking"],
        "Wrong Horizons of the LAS 3 Well",
    )
    # Desurveyed with the ~Inclinometry survey, at the measured depth
    check_horizon_corner(
        well, "Viking", 545.5, [-16.7463665685869, -13.7930118722167, -544.675161278411]
    )
    mesh = last_line(well).mesh()
    last = mesh.nb_vertices() - 1
    check(math.isclose(mesh.point(last).value(0), 1670.0), "Wrong LAS depth")
    attributes = mesh.vertex_attribute_manager()
    check(
        math.isclose(opengeode.find_attribute(attributes, "DT").value(last), 123.45),
        "Wrong DT log value",
    )
    check(
        math.isclose(opengeode.find_attribute(attributes, "YME").value(last), 1.45e12),
        "Wrong YME log value",
    )


def check_dev():
    wells = load("test_well.dev")
    check(len(wells) == 1, "test_well.dev should give 1 Well")
    well = wells[0]
    check(well.name() == "TEST", "Wrong name of the Petrel deviation Well")
    check(
        well.nb_corners() == 2 and well.nb_lines() == 1,
        "Wrong structure of the Petrel deviation Well",
    )
    mesh = next(iter(well.lines())).mesh()
    check(mesh.nb_vertices() == 104, "Wrong number of vertices of the .dev Well")
    # The abscissa is the measured depth of the last station
    check(
        math.isclose(mesh.point(103).value(0), 4995.0563629, abs_tol=TOLERANCE),
        "Wrong measured depth at the bottom of the .dev Well",
    )
    point = opengeode.wire_trajectory_point(well, 500.0)
    check(
        close(point, [1056334.05978809, 6881077.75590675, -332.03041335279]),
        "Wrong trajectory point of the .dev Well at its measured depth 500",
    )


def check_petrel_heads_and_tops():
    wells = load("petrel_well_heads.txt")
    check(len(wells) == 3, "The Petrel heads file should give 3 Wells")
    for well in wells:
        check(
            well.nb_corners() == 2 and well.nb_lines() == 1 and well.nb_horizons() == 0,
            "A Well from a head should be vertical, without Horizon",
        )
    tops = geosciencesio.apply_petrel_well_tops(
        wells, os.path.join(DATA, "petrel_well_tops.txt")
    )
    # The given Wells are not modified
    check(
        [well.name() for well in wells] == ["Well A", "Well B", "H3"]
        and all(
            well.nb_corners() == 2 and well.nb_lines() == 1 and well.nb_horizons() == 0
            for well in wells
        ),
        "The Wells given to apply_petrel_well_tops should be unchanged",
    )
    check(len(tops) == 3, "Applying the tops should keep the Wells")
    check(
        [well.name() for well in tops] == ["Well A", "Well B", "H3"],
        "The Wells should stay in the input order",
    )
    well_a = find_well(tops, "Well A")
    check(horizon_names(well_a) == ["Base Chalk", "Top Chalk"], "Wrong Horizons")
    check(
        well_a.nb_corners() == 4 and well_a.nb_lines() == 3,
        "Well A should have 4 Corners and 3 Lines",
    )
    check_horizon_corner(well_a, "Top Chalk", 500.0, [1000.0, 2000.0, -475.0])
    check_horizon_corner(well_a, "Base Chalk", 1000.0, [1000.0, 2000.0, -975.0])
    well_b = find_well(tops, "Well B")
    check(horizon_names(well_b) == ["Top Chalk"], "Only a valid top of Well B")
    check_horizon_corner(well_b, "Top Chalk", 400.0, [1500.5, 2100.25, -370.0])
    check(find_well(tops, "H3").nb_horizons() == 0, "H3 has no top")
    # The point of the Wire at an abscissa follows the 3D CRS opengeode.COMPONENT_MESH_3D_CRS_NAME
    check(
        close(opengeode.wire_trajectory_point(well_a, 250.0), [1000.0, 2000.0, -225.0]),
        "Wrong trajectory point of Well A",
    )
    try:
        geosciencesio.apply_petrel_well_tops(
            wells, os.path.join(DATA, "missing_tops.txt")
        )
    except opengeode.OpenGeodeDataError:
        check(
            len(wells) == 3 and wells[0].name() == "Well A" and wells[0].nb_corners() == 2,
            "The Wells should stay usable after a failed call",
        )
        return
    raise ValueError("[Test] OpenGeodeDataError expected for a missing file")


def check_json():
    wells = load("data.json")
    check(len(wells) == 8, "data.json should give 8 drillholes")
    check(
        [well.name() for well in wells] == [f"drillhole_{i}" for i in range(8)],
        "Wrong names of the JSON drillholes",
    )


def check_round_trip():
    well = find_well(load("issue224_collars.csv"), "W1")
    filename = os.path.join(OUTPUT_DIRECTORY.name, "round_trip.og_well")
    geosciences.save_well(well, filename)
    reloaded = geosciences.load_well(filename)
    check(len(reloaded) == 1, "One Well should be reloaded")
    reloaded = reloaded[0]
    for count in [
        "nb_corners",
        "nb_lines",
        "nb_horizons",
        "nb_stratigraphic_units",
        "nb_unique_vertices",
    ]:
        check(
            getattr(reloaded, count)() == getattr(well, count)(),
            f"{count} should be kept by the og_well round trip",
        )
    check(reloaded.name() == "W1", "The name should be kept by the round trip")
    check_horizon_corner(
        reloaded, "base_B", 13.8, [1000.0, 2000.0, 3756.0 - 13.8]
    )


if __name__ == "__main__":
    check_registration()
    check_wl()
    check_csv()
    check_las()
    check_dev()
    check_json()
    check_petrel_heads_and_tops()
    check_round_trip()
