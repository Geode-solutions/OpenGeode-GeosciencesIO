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

#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <absl/types/span.h>

#include <geode/geosciences_io/model/common.hpp>

namespace geode
{
    FORWARD_DECLARATION_DIMENSION_CLASS( PointSet );
    ALIAS_3D( PointSet );
} // namespace geode

namespace geode::internal
{
    /*!
     * Point sets given to a simulator under a name (well perforations, heat
     * source points), kept by reference: they must outlive this object.
     */
    class NamedPointSets
    {
    public:
        /*!
         * Adds the point set under this name. Throws a data error if the name
         * is empty or already added.
         * @param[in] context Prefix of the exception messages, e.g.
         * "[GeosSimulator] Well perforations"
         */
        void add( const PointSet3D& points,
            std::string_view name,
            std::string_view context );

        /// Names and point sets, in insertion order
        [[nodiscard]] absl::Span<
            const std::pair< std::string, const PointSet3D* > >
            items() const;

    private:
        std::vector< std::pair< std::string, const PointSet3D* > > items_;
    };
} // namespace geode::internal
