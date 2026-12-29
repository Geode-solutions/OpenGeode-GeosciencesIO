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

add_geode_test(
    SOURCE "test-brep-fem-output.cpp"
    DEPENDENCIES
        OpenGeode::basic
        OpenGeode::mesh
        OpenGeode::model
        ${PROJECT_NAME}::model
)
add_geode_test(
    SOURCE "test-ml.cpp"
    DEPENDENCIES
        OpenGeode::basic
        OpenGeode::model
        OpenGeode-Geosciences::explicit
        ${PROJECT_NAME}::model
    ESSENTIAL
)
add_geode_test(
    SOURCE "test-lso.cpp"
    DEPENDENCIES
        OpenGeode::basic
        OpenGeode::model
        OpenGeode-Geosciences::explicit
        ${PROJECT_NAME}::model
)
add_geode_test(
    SOURCE "test-smh3d.cpp"
    DEPENDENCIES
        OpenGeode::basic
        OpenGeode::geometry
        OpenGeode::mesh
        OpenGeode::model
        OpenGeode-Geosciences::explicit
        ${PROJECT_NAME}::model
)
add_geode_test(
    SOURCE "test-shp.cpp"
    DEPENDENCIES
        OpenGeode::basic
        OpenGeode::mesh
        OpenGeode::model
        GDAL::GDAL
        ${PROJECT_NAME}::model
)
add_geode_test(
    SOURCE "test-skua-horizons-stack.cpp"
    DEPENDENCIES
        OpenGeode::basic
        OpenGeode::model
        OpenGeode-Geosciences::explicit
        OpenGeode-Geosciences::implicit
        ${PROJECT_NAME}::model
)
add_geode_test(
    SOURCE "test-geos.cpp"
    DEPENDENCIES
        OpenGeode::basic
        OpenGeode::mesh
        OpenGeode::model
        OpenGeode-Geosciences::explicit
        OpenGeode-Geosciences::simulation
        OpenGeode-IO::mesh
        OpenGeode-IO::model
        pugixml::pugixml
        ${PROJECT_NAME}::model
)
add_geode_test(
    SOURCE "test-wl-well.cpp"
    DEPENDENCIES
        OpenGeode::basic
        OpenGeode::mesh
        OpenGeode::model
        OpenGeode-Geosciences::explicit
        ${PROJECT_NAME}::model
)
add_geode_test(
    SOURCE "test-well-formats.cpp"
    DEPENDENCIES
        OpenGeode::basic
        OpenGeode::mesh
        OpenGeode::model
        OpenGeode-Geosciences::explicit
        ${PROJECT_NAME}::model
)
add_geode_test(
    SOURCE "test-json-well.cpp"
    DEPENDENCIES
        OpenGeode::basic
        OpenGeode::mesh
        OpenGeode::model
        OpenGeode-Geosciences::explicit
        ${PROJECT_NAME}::model
)
add_geode_test(
    SOURCE "test-csv-drillholes.cpp"
    DEPENDENCIES
        OpenGeode::basic
        OpenGeode::geometry
        OpenGeode::mesh
        OpenGeode::model
        OpenGeode-Geosciences::explicit
        ${PROJECT_NAME}::model
)
add_geode_test(
    SOURCE "test-las.cpp"
    DEPENDENCIES
        OpenGeode::basic
        OpenGeode::geometry
        OpenGeode::mesh
        OpenGeode::model
        OpenGeode-Geosciences::explicit
        ${PROJECT_NAME}::model
)
add_geode_test(
    SOURCE "test-petrel-wells.cpp"
    DEPENDENCIES
        OpenGeode::basic
        OpenGeode::geometry
        OpenGeode::mesh
        OpenGeode::model
        OpenGeode-Geosciences::explicit
        ${PROJECT_NAME}::model
)
add_geode_test(
    SOURCE "test-ogs.cpp"
    DEPENDENCIES
        OpenGeode::basic
        OpenGeode::geometry
        OpenGeode::mesh
        OpenGeode::model
        OpenGeode-Geosciences::explicit
        OpenGeode-Geosciences::simulation
        OpenGeode-IO::mesh
        OpenGeode-IO::model
        pugixml::pugixml
        ${PROJECT_NAME}::model
)
# test-vtpc parses the written files with pugixml, also when the tests are
# built against an installed OpenGeode-IO
if(NOT TARGET pugixml::pugixml)
    find_package(pugixml REQUIRED CONFIG)
endif()

add_geode_test(
    SOURCE "test-vtpc.cpp"
    DEPENDENCIES
        OpenGeode::basic
        OpenGeode::geometry
        OpenGeode::mesh
        OpenGeode::model
        OpenGeode-Geosciences::explicit
        OpenGeode-IO::mesh
        pugixml::pugixml
        ${PROJECT_NAME}::model
)

add_geode_test(
    SOURCE "test-solver-option-defaults.cpp"
    DEPENDENCIES
        OpenGeode::basic
        OpenGeode-Geosciences::simulation
        ${PROJECT_NAME}::model
)

add_geode_test(
    SOURCE "test-simulation-catalog.cpp"
    DEPENDENCIES
        OpenGeode::basic
        OpenGeode::mesh
        OpenGeode::model
        OpenGeode-Geosciences::simulation
        OpenGeode-IO::model
        ${PROJECT_NAME}::model
)
