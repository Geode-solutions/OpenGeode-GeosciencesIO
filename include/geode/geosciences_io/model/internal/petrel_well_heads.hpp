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
#include <vector>

#include <geode/geosciences_io/model/common.hpp>

namespace geode
{
    class Well;
} // namespace geode

namespace geode::internal
{
    /*!
     * Reads a Petrel well heads file (BEGIN HEADER ... END HEADER with the
     * columns name, X, Y, KB (elevation of the measured depth 0, 0 if absent)
     * and TD (measured depth of the bottom)) as one vertical Well per row,
     * from the head (X, Y, KB) down to (X, Y, KB - TD).
     * @return The Wells, or an empty vector if the file is not a Petrel well
     * heads file.
     */
    [[nodiscard]] std::vector< Well > opengeode_geosciencesio_model_api
        read_petrel_well_heads( std::string_view filename );

    /*!
     * @return true if the file is a Petrel well heads file: BEGIN HEADER
     * with name, X, Y and TD columns and without Surface column.
     */
    [[nodiscard]] bool opengeode_geosciencesio_model_api is_petrel_well_heads(
        std::string_view filename );
} // namespace geode::internal
