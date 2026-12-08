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

#include <geode/geosciences_io/model/internal/well_units.hpp>

#include <algorithm>

#include <absl/container/flat_hash_map.h>

#include <geode/basic/uuid.hpp>

#include <geode/mesh/core/edged_curve.hpp>

#include <geode/model/mixin/core/line.hpp>

#include <geode/geosciences/explicit/representation/builder/well_builder.hpp>
#include <geode/geosciences/explicit/representation/core/well.hpp>

namespace geode::internal
{
    void add_stratigraphic_units( const Well& well,
        WellBuilder& builder,
        absl::Span< const AbscissaInterval > intervals )
    {
        absl::flat_hash_map< std::string, uuid > units;
        for( const auto& interval : intervals )
        {
            auto unit_it = units.find( interval.name );
            if( unit_it == units.end() )
            {
                const auto& unit_id = builder.add_stratigraphic_unit();
                builder.set_stratigraphic_unit_name(
                    well.stratigraphic_unit( unit_id ), interval.name );
                unit_it = units.emplace( interval.name, unit_id ).first;
            }
            const auto& unit = well.stratigraphic_unit( unit_it->second );
            for( const auto& line : well.lines() )
            {
                const auto& mesh = line.mesh();
                const auto start = mesh.point( 0 ).value( 0 );
                const auto end =
                    mesh.point( mesh.nb_vertices() - 1 ).value( 0 );
                if( std::min( start, end ) >= interval.start - GLOBAL_EPSILON
                    && std::max( start, end ) <= interval.end + GLOBAL_EPSILON
                    && !well.is_stratigraphic_unit_item( line, unit ) )
                {
                    builder.add_line_in_stratigraphic_unit( line, unit );
                }
            }
        }
    }
} // namespace geode::internal
