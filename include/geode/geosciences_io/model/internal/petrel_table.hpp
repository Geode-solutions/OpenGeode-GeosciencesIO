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

#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include <geode/basic/types.hpp>

#include <geode/geosciences_io/model/common.hpp>

namespace geode::internal
{
    /*!
     * Petrel ASCII table: lines between BEGIN HEADER and END HEADER give the
     * column names (one per line), the following lines one row each. Values
     * are separated by blanks, a value with blanks is between double quotes.
     * Lines starting with # and blank lines are ignored.
     */
    struct opengeode_geosciencesio_model_api PetrelTable
    {
        std::vector< std::string > columns;
        std::vector< std::vector< std::string > > rows;

        /*!
         * First column whose name, split into words, holds one of the given
         * words (case-insensitive).
         */
        [[nodiscard]] std::optional< index_t > find_column(
            const std::vector< std::string_view >& words ) const;

        /*!
         * Column called "well" or "well name" (case-insensitive).
         */
        [[nodiscard]] std::optional< index_t > find_well_column() const;
    };

    /*!
     * @return true if the file contains a BEGIN HEADER line.
     */
    [[nodiscard]] bool opengeode_geosciencesio_model_api is_petrel_table(
        std::string_view filename );

    /*!
     * @exception OpenGeodeException if the file cannot be read or a row does
     * not have one value per column.
     */
    [[nodiscard]] PetrelTable opengeode_geosciencesio_model_api
        read_petrel_table( std::string_view filename );

    /*!
     * @return The value as a number, empty if it is not a number or is the
     * Petrel null value (-999).
     */
    [[nodiscard]] std::optional< double > opengeode_geosciencesio_model_api
        petrel_number( std::string_view value );
} // namespace geode::internal
