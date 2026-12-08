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

#include <geode/geosciences_io/model/internal/petrel_well_heads.hpp>

#include <array>

#include <geode/basic/logger.hpp>

#include <geode/geometry/point.hpp>

#include <geode/mesh/builder/edged_curve_builder.hpp>
#include <geode/mesh/core/edged_curve.hpp>

#include <geode/model/helpers/convert_to_wire.hpp>
#include <geode/model/representation/core/wire.hpp>

#include <geode/geosciences/explicit/representation/builder/well_builder.hpp>
#include <geode/geosciences/explicit/representation/core/well.hpp>

#include <geode/geosciences_io/model/internal/petrel_table.hpp>

namespace
{
    constexpr auto HEADS_LOG_PREFIX = "[PetrelWellHeads]";

    struct HeadColumns
    {
        geode::index_t name;
        geode::index_t x;
        geode::index_t y;
        std::optional< geode::index_t > kb;
        geode::index_t td;
    };

    std::optional< HeadColumns > find_head_columns(
        const geode::internal::PetrelTable& table )
    {
        if( table.find_column( { "surface", "horizon" } ) )
        {
            return std::nullopt;
        }
        const auto name = table.find_well_column().has_value()
                              ? table.find_well_column()
                              : table.find_column( { "name" } );
        const auto x_column = table.find_column( { "x" } );
        const auto y_column = table.find_column( { "y" } );
        const auto td_column = table.find_column( { "td" } );
        if( !name || !x_column || !y_column || !td_column )
        {
            return std::nullopt;
        }
        return HeadColumns{ name.value(), x_column.value(), y_column.value(),
            table.find_column( { "kb", "datum", "z", "elevation" } ),
            td_column.value() };
    }

    geode::Well vertical_well(
        std::string_view name, const geode::Point3D& head, double depth )
    {
        auto curve = geode::EdgedCurve3D::create();
        auto builder = geode::EdgedCurveBuilder3D::create( *curve );
        builder->create_point( head );
        builder->create_point( geode::Point3D{
            { head.value( 0 ), head.value( 1 ), head.value( 2 ) - depth } } );
        builder->create_edge( 0, 1 );
        const std::array< double, 2 > measured_depths{ 0., depth };
        geode::Well well{ geode::convert_curve_into_wire(
            *curve, absl::Span< const geode::index_t >{}, measured_depths ) };
        geode::WellBuilder{ well }.set_name( name );
        return well;
    }
} // namespace

namespace geode::internal
{
    bool is_petrel_well_heads( std::string_view filename )
    {
        if( !is_petrel_table( filename ) )
        {
            return false;
        }
        return find_head_columns( read_petrel_table( filename ) ).has_value();
    }

    std::vector< Well > read_petrel_well_heads( std::string_view filename )
    {
        const auto table = read_petrel_table( filename );
        const auto columns = find_head_columns( table );
        if( !columns )
        {
            return {};
        }
        std::vector< Well > wells;
        for( const auto& row : table.rows )
        {
            const auto x_value = petrel_number( row[columns->x] );
            const auto y_value = petrel_number( row[columns->y] );
            const auto depth = petrel_number( row[columns->td] );
            const auto elevation =
                columns->kb ? petrel_number( row[columns->kb.value()] )
                            : std::optional< double >{ 0. };
            if( !x_value || !y_value || !elevation || !depth
                || depth.value() <= GLOBAL_EPSILON )
            {
                Logger::warning( HEADS_LOG_PREFIX, " Skipped well ",
                    row[columns->name], " without valid position or TD" );
                continue;
            }
            wells.push_back( vertical_well( row[columns->name],
                Point3D{
                    { x_value.value(), y_value.value(), elevation.value() } },
                depth.value() ) );
        }
        OpenGeodeGeosciencesIOModelException::check_exception( !wells.empty(),
            nullptr, OpenGeodeException::TYPE::data, HEADS_LOG_PREFIX,
            " No valid well in ", filename );
        return wells;
    }
} // namespace geode::internal
