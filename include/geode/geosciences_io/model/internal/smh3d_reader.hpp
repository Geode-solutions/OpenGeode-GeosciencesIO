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

#include <array>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <absl/container/flat_hash_map.h>

#include <geode/basic/types.hpp>

#include <geode/geometry/point.hpp>

#include <geode/geosciences_io/model/common.hpp>

namespace geode::internal
{
    struct SupermeshId
    {
        [[nodiscard]] bool operator==( const SupermeshId& other ) const
        {
            return type == other.type && number == other.number;
        }

        template < typename H >
        friend H AbslHashValue( H hash, const SupermeshId& value )
        {
            return H::combine( std::move( hash ), value.type, value.number );
        }

        index_t type{ NO_ID };
        index_t number{ NO_ID };
    };

    struct SupermeshSurface
    {
        SupermeshId id;
        std::string name;
        std::vector< index_t > triangles;
    };

    struct SupermeshLine
    {
        std::string name;
        std::vector< index_t > vertices;
    };

    struct SupermeshPoint
    {
        std::string name;
        index_t vertex{ NO_ID };
    };

    struct SupermeshBlock
    {
        SupermeshId id;
        std::string name;
        std::vector< SupermeshId > surfaces;
        std::vector< SupermeshId > markers;
    };

    struct SupermeshGroup
    {
        std::string name;
        std::vector< SupermeshId > items;
    };

    /*!
     * Content of a FEFLOW supermesh. The origin of the file is already added
     * to all the coordinates.
     */
    struct Supermesh
    {
        std::vector< Point3D > points;
        std::vector< std::array< index_t, 3 > > triangles;
        /// Each triangle is in exactly one surface
        std::vector< SupermeshSurface > surfaces;
        std::vector< SupermeshLine > lines;
        std::vector< SupermeshPoint > corners;
        /// Points inside the blocks
        absl::flat_hash_map< SupermeshId, std::vector< Point3D > > markers;
        std::vector< SupermeshBlock > blocks;
        std::vector< SupermeshGroup > units;
        std::vector< SupermeshGroup > interfaces;
        std::vector< SupermeshGroup > fault_blocks;
        std::vector< SupermeshGroup > faults;
        std::vector< SupermeshGroup > boundaries;
    };

    /*!
     * @return true if the file starts with the header of the binary FEFLOW
     * supermeshes (smh3d).
     */
    [[nodiscard]] bool opengeode_geosciencesio_model_api is_smh3d(
        std::string_view filename );

    /*!
     * Reads a binary FEFLOW supermesh (smh3d).
     * All the vertex and triangle indices of the result are valid. The ids
     * referenced by the blocks and the groups are not checked: they may be
     * unknown in the supermesh.
     * @throw OpenGeodeGeosciencesIOModelException of type data if the file is
     * truncated or corrupted.
     */
    [[nodiscard]] Supermesh opengeode_geosciencesio_model_api read_smh3d(
        std::string_view filename );
} // namespace geode::internal
