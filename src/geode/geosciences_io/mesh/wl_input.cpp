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

#include <geode/geosciences_io/mesh/internal/wl_input.hpp>

#include <fstream>

#include <geode/basic/file.hpp>
#include <geode/basic/range.hpp>
#include <geode/basic/string.hpp>

#include <geode/geometry/point.hpp>

#include <geode/mesh/builder/edged_curve_builder.hpp>
#include <geode/mesh/core/edged_curve.hpp>

#include <geode/geosciences_io/mesh/internal/wl_common.hpp>

namespace
{
    std::vector< std::unique_ptr< geode::EdgedCurve3D > > read_file(
        std::string_view filename, const geode::MeshImpl& impl )
    {
        std::ifstream file{ geode::to_string( filename ), std::ios::binary };
        geode::OpenGeodeGeosciencesIOMeshException::check_exception(
            file.good(), nullptr, geode::OpenGeodeException::TYPE::data,
            "Error while opening file: ", filename );
        std::vector< std::unique_ptr< geode::EdgedCurve3D > > wells;
        while( const auto trajectory =
                   geode::internal::read_wl_trajectory( file ) )
        {
            auto well = geode::EdgedCurve3D::create( impl );
            auto builder = geode::EdgedCurveBuilder3D::create( *well );
            if( trajectory->name )
            {
                builder->set_name( trajectory->name.value() );
            }
            for( const auto point_id :
                geode::Range{ trajectory->points.size() } )
            {
                const auto vertex_id =
                    builder->create_point( trajectory->points[point_id] );
                if( point_id != 0 )
                {
                    builder->create_edge( vertex_id - 1, vertex_id );
                }
            }
            wells.push_back( std::move( well ) );
        }
        geode::OpenGeodeGeosciencesIOMeshException::check_exception(
            !wells.empty(), nullptr, geode::OpenGeodeException::TYPE::data,
            "[WLInput] Cannot find Well in the file" );
        return wells;
    }
} // namespace

namespace geode::internal
{
    std::vector< std::unique_ptr< EdgedCurve3D > > WLInput::read(
        const MeshImpl& impl )
    {
        return read_file( this->filename(), impl );
    }

    Percentage WLInput::is_loadable() const
    {
        std::ifstream file{ to_string( this->filename() ) };
        if( goto_keyword_if_it_exists( file, "GOCAD Well" ) )
        {
            return Percentage{ 1 };
        }
        return Percentage{ 0 };
    }
} // namespace geode::internal
