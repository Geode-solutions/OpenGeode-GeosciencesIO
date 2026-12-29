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

add_geode_library(
    NAME model
    FOLDER "geode/geosciences_io/model"
    SOURCES
        "common.cpp"
        "helpers/geos_simulator.cpp"
        "helpers/ogs_simulator.cpp"
        "helpers/petrel_well_tops.cpp"
        "internal/brep_fem_output.cpp"
        "internal/csv_drillholes_input.cpp"
        "internal/curve_well_input.cpp"
        "internal/desurvey.cpp"
        "internal/geos_boundary_tables.cpp"
        "internal/simulation_boundary_values.cpp"
        "internal/simulation_cell_properties.cpp"
        "internal/simulation_checks.cpp"
        "internal/simulation_export.cpp"
        "internal/simulation_parameters.cpp"
        "internal/simulation_regions.cpp"
        "internal/simulation_solid.cpp"
        "internal/simulation_vtu.cpp"
        "internal/simulation_xml.cpp"
        "internal/source_term_schedule.cpp"
        "internal/geos_export.cpp"
        "internal/geos_simulation_checker.cpp"
        "internal/geos_simulation_rules.cpp"
        "internal/geos_simulation_writer.cpp"
        "internal/geos_xml.cpp"
        "internal/gocad_common.cpp"
        "internal/horizons_stack_skua_input.cpp"
        "internal/json_well_input.cpp"
        "internal/las_input.cpp"
        "internal/lso_input.cpp"
        "internal/lso_output.cpp"
        "internal/ml_input.cpp"
        "internal/ml_output_brep.cpp"
        "internal/ml_output_structural_model.cpp"
        "internal/ogs_export.cpp"
        "internal/ogs_project_writer.cpp"
        "internal/ogs_simulation_checker.cpp"
        "internal/ogs_simulation_rules.cpp"
        "internal/ogs_vtu.cpp"
        "internal/petrel_table.cpp"
        "internal/petrel_well_heads.cpp"
        "internal/shp_input.cpp"
        "internal/smh3d_components.cpp"
        "internal/smh3d_geology.cpp"
        "internal/smh3d_input.cpp"
        "internal/smh3d_model_builder.cpp"
        "internal/smh3d_reader.cpp"
        "internal/smh3d_regions.cpp"
        "internal/smh3d_topology.cpp"
        "internal/vtpc_cross_section_output.cpp"
        "internal/vtpc_structural_model_output.cpp"
        "internal/vtpc_well_output.cpp"
        "internal/well_units.cpp"
        "internal/wl_well_input.cpp"
    PUBLIC_HEADERS
        "common.hpp"
        "helpers/geos_simulator.hpp"
        "helpers/ogs_simulator.hpp"
        "helpers/petrel_well_tops.hpp"
    INTERNAL_HEADERS
        "internal/brep_fem_output.hpp"
        "internal/csv_drillholes_input.hpp"
        "internal/curve_well_input.hpp"
        "internal/desurvey.hpp"
        "internal/geos_boundary_tables.hpp"
        "internal/simulation_boundary_values.hpp"
        "internal/simulation_cell_properties.hpp"
        "internal/simulation_checks.hpp"
        "internal/simulation_export.hpp"
        "internal/simulation_parameters.hpp"
        "internal/simulation_regions.hpp"
        "internal/simulation_solid.hpp"
        "internal/simulation_vtu.hpp"
        "internal/simulation_xml.hpp"
        "internal/source_term_schedule.hpp"
        "internal/geos_deck_context.hpp"
        "internal/geos_export.hpp"
        "internal/geos_simulation_checker.hpp"
        "internal/geos_simulation_rules.hpp"
        "internal/geos_simulation_writer.hpp"
        "internal/geos_xml.hpp"
        "internal/gocad_common.hpp"
        "internal/horizons_stack_skua_input.hpp"
        "internal/json_well_input.hpp"
        "internal/las_input.hpp"
        "internal/lso_input.hpp"
        "internal/lso_output.hpp"
        "internal/ml_input.hpp"
        "internal/ml_output_brep.hpp"
        "internal/ml_output_impl.hpp"
        "internal/ml_output_structural_model.hpp"
        "internal/ogs_export.hpp"
        "internal/ogs_project_writer.hpp"
        "internal/ogs_simulation_checker.hpp"
        "internal/ogs_simulation_rules.hpp"
        "internal/ogs_vtu.hpp"
        "internal/petrel_table.hpp"
        "internal/petrel_well_heads.hpp"
        "internal/shp_input.hpp"
        "internal/smh3d_components.hpp"
        "internal/smh3d_geology.hpp"
        "internal/smh3d_helpers.hpp"
        "internal/smh3d_input.hpp"
        "internal/smh3d_model_builder.hpp"
        "internal/smh3d_reader.hpp"
        "internal/smh3d_regions.hpp"
        "internal/smh3d_topology.hpp"
        "internal/vtpc_cross_section_output.hpp"
        "internal/vtpc_geosciences_output_impl.hpp"
        "internal/vtpc_structural_model_output.hpp"
        "internal/vtpc_well_output.hpp"
        "internal/well_units.hpp"
        "internal/wl_well_input.hpp"
    PUBLIC_DEPENDENCIES
        OpenGeode::basic
    PRIVATE_DEPENDENCIES
        OpenGeode::geometry
        OpenGeode::mesh
        OpenGeode::model
        OpenGeode-Geosciences::explicit
        OpenGeode-Geosciences::implicit
        OpenGeode-Geosciences::simulation
        OpenGeode-IO::image
        OpenGeode-IO::mesh
        OpenGeode-IO::model
        Async++
        GDAL::GDAL
        pugixml::pugixml
        ${PROJECT_NAME}::mesh
)
