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

#pragma once

#include <string_view>

#include <absl/types/span.h>

#include <geode/basic/types.hpp>

#include <geode/mesh/core/solid_mesh.hpp>
#include <geode/mesh/core/surface_mesh.hpp>

namespace geode
{
    class AttributeManager;
} // namespace geode

namespace geode::internal
{
    /// How the strings of the FieldData (CRS names) are stored in a VTU file
    enum struct VTU_FIELD_DATA_STRINGS
    {
        /// VTK String arrays
        text,
        /// UInt8 arrays of the same bytes, for the simulators reading only
        /// numeric arrays. OpenGeode-IO reads both.
        bytes
    };

    /*!
     * Writes the solid polyhedra followed by \p extra_polygons in one VTU
     * UnstructuredGrid, all the cells sharing the solid vertices. Cell data
     * are the attributes of \p cell_attributes (one item per polyhedron, then
     * per extra polygon), point data the solid vertex attributes.
     * @return false if the solid is not a TetrahedralSolid, HybridSolid or
     * PolyhedralSolid (nothing is written)
     */
    [[nodiscard]] bool save_simulation_vtu( std::string_view filename,
        const SolidMesh3D& solid,
        absl::Span< const PolygonVertices > extra_polygons,
        const AttributeManager& cell_attributes,
        VTU_FIELD_DATA_STRINGS field_data_strings );
} // namespace geode::internal
