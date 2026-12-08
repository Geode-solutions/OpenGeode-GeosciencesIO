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
    NAME mesh
    FOLDER "geode/geosciences_io/mesh"
    SOURCES
        "common.cpp"
        "dem_input.cpp"
        "fem_output.cpp"
        "geotiff_input.cpp"
        "gocad_common.cpp"
        "grdecl_input.cpp"
        "json_common.cpp"
        "json_edged_curve_input.cpp"
        "json_grid_input.cpp"
        "omf_common.cpp"
        "omf_edged_curve_input.cpp"
        "omf_light_regular_grid_input.cpp"
        "omf_point_set_input.cpp"
        "omf_polygonal_surface_input.cpp"
        "omf_triangulated_surface_input.cpp"
        "pl_input.cpp"
        "pl_output.cpp"
        "polytiff_input.cpp"
        "ts_input.cpp"
        "ts_output.cpp"
        "vo_input.cpp"
        "vs_input.cpp"
        "vs_output.cpp"
        "wl_common.cpp"
        "wl_input.cpp"
        "well_dat_input.cpp"
        "well_dev_common.cpp"
        "well_dev_input.cpp"
        "well_txt_input.cpp"
    PUBLIC_HEADERS
        "common.hpp"
    INTERNAL_HEADERS
        "internal/dem_input.hpp"
        "internal/fem_output.hpp"
        "internal/geotiff_input.hpp"
        "internal/gocad_common.hpp"
        "internal/grdecl_input.hpp"
        "internal/json_common.hpp"
        "internal/json_edged_curve_input.hpp"
        "internal/json_grid_input.hpp"
        "internal/omf_common.hpp"
        "internal/omf_edged_curve_input.hpp"
        "internal/omf_light_regular_grid_input.hpp"
        "internal/omf_point_set_input.hpp"
        "internal/omf_polygonal_surface_input.hpp"
        "internal/omf_triangulated_surface_input.hpp"
        "internal/pl_input.hpp"
        "internal/pl_output.hpp"
        "internal/polytiff_input.hpp"
        "internal/ts_input.hpp"
        "internal/ts_output.hpp"
        "internal/vo_input.hpp"
        "internal/vs_input.hpp"
        "internal/vs_output.hpp"
        "internal/well_input.hpp"
        "internal/well_dat_input.hpp"
        "internal/well_dev_common.hpp"
        "internal/well_dev_input.hpp"
        "internal/well_txt_input.hpp"
        "internal/wl_common.hpp"
        "internal/wl_input.hpp"
    PUBLIC_DEPENDENCIES
        OpenGeode::basic
    PRIVATE_DEPENDENCIES
        OpenGeode::geometry
        OpenGeode::mesh
        OpenGeode::image
        OpenGeode-IO::image
        OpenGeode-Geosciences::explicit
        GDAL::GDAL
        nlohmann_json::nlohmann_json
        ZLIB::ZLIB

)
