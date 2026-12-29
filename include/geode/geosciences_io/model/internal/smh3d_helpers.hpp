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

#include <algorithm>
#include <array>
#include <cstddef>
#include <vector>

#include <absl/algorithm/container.h>

#include <geode/basic/logger.hpp>
#include <geode/basic/range.hpp>
#include <geode/basic/types.hpp>

#include <geode/geosciences_io/model/common.hpp>

namespace geode::internal
{
    /*!
     * Logs everything doubtful in the model
     */
    class SMH3DDoubtLogger
    {
    public:
        template < typename... Args >
        void warn( const Args&... message )
        {
            Logger::warning( "[SMH3DInput] ", message... );
            has_doubts_ = true;
        }

        [[nodiscard]] bool has_doubts() const
        {
            return has_doubts_;
        }

    private:
        bool has_doubts_{ false };
    };

    /*!
     * Sorted vertices of an edge
     */
    using SMH3DEdge = std::array< index_t, 2 >;

    [[nodiscard]] inline SMH3DEdge smh3d_sorted_edge(
        index_t vertex0, index_t vertex1 )
    {
        return { std::min( vertex0, vertex1 ), std::max( vertex0, vertex1 ) };
    }

    /*!
     * Union-find structure, where each set is represented by its smallest
     * element
     */
    class SMH3DDisjointSets
    {
    public:
        explicit SMH3DDisjointSets( std::size_t nb_elements )
            : parents_( nb_elements )
        {
            absl::c_iota( parents_, 0 );
        }

        [[nodiscard]] index_t find( index_t element )
        {
            while( parents_[element] != element )
            {
                parents_[element] = parents_[parents_[element]];
                element = parents_[element];
            }
            return element;
        }

        void join( index_t element0, index_t element1 )
        {
            const auto set0 = find( element0 );
            const auto set1 = find( element1 );
            parents_[std::max( set0, set1 )] = std::min( set0, set1 );
        }

        /*!
         * @return The sorted elements of each set, by smallest element
         */
        [[nodiscard]] std::vector< std::vector< index_t > > sets()
        {
            std::vector< std::vector< index_t > > result;
            std::vector< index_t > set_ids( parents_.size() );
            for( const auto element : Indices{ parents_ } )
            {
                const auto root = find( element );
                if( root == element )
                {
                    set_ids[element] = static_cast< index_t >( result.size() );
                    result.emplace_back();
                }
                result[set_ids[root]].push_back( element );
            }
            return result;
        }

    private:
        std::vector< index_t > parents_;
    };
} // namespace geode::internal
