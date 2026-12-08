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

#include <geode/geosciences_io/mesh/internal/wl_common.hpp>

#include <geode/basic/file.hpp>
#include <geode/basic/string.hpp>

namespace
{
    geode::Point3D read_coord( std::string_view line, geode::index_t offset )
    {
        const auto tokens = geode::string_split( line );
        geode::OpenGeodeGeosciencesIOMeshException::check_exception(
            tokens.size() == 3 + offset, nullptr,
            geode::OpenGeodeException::TYPE::data,
            "[WLInput::read_coord] Wrong number of tokens" );
        return geode::Point3D{ { geode::string_to_double( tokens[offset] ),
            geode::string_to_double( tokens[1 + offset] ),
            geode::string_to_double( tokens[2 + offset] ) } };
    }

    double z_sign( const geode::internal::CRSData& crs )
    {
        return crs.z_sign_positive ? 1. : -1.;
    }

    geode::Point3D read_ref(
        std::ifstream& file, const geode::internal::CRSData& crs )
    {
        const auto line = geode::goto_keyword( file, "WREF" );
        auto ref = read_coord( line, 1 );
        ref.set_value( 2, ref.value( 2 ) * z_sign( crs ) );
        return ref;
    }

    geode::Point3D read_path_point( std::string_view line,
        const geode::Point3D& ref,
        const geode::internal::CRSData& crs )
    {
        const auto translation = read_coord( line, 2 );
        geode::Point3D point;
        point.set_value( 0, translation.value( 1 ) + ref.value( 0 ) );
        point.set_value( 1, translation.value( 2 ) + ref.value( 1 ) );
        point.set_value( 2, translation.value( 0 ) * z_sign( crs ) );
        return point;
    }

    bool is_path_line( std::string_view line )
    {
        const auto tokens = geode::string_split( line );
        return !tokens.empty() && tokens.front() == "PATH";
    }

    /*!
     * Reads the PATH lines (measured depth, z, x and y translations from the
     * reference point). The file is left at the start of the first line that
     * is not a PATH.
     */
    void read_paths(
        std::ifstream& file, geode::internal::WLTrajectory& trajectory )
    {
        const auto ref = trajectory.points.front();
        auto line = geode::goto_keyword( file, "PATH " );
        auto is_first_path = true;
        while( is_path_line( line ) )
        {
            const auto point = read_path_point( line, ref, trajectory.crs );
            const auto depth =
                geode::string_to_double( geode::string_split( line )[1] );
            if( is_first_path && point.inexact_equal( ref ) )
            {
                trajectory.measured_depths.front() = depth;
            }
            else
            {
                trajectory.points.push_back( point );
                trajectory.measured_depths.push_back( depth );
            }
            is_first_path = false;
            const auto line_start = file.tellg();
            if( !std::getline( file, line ) )
            {
                file.clear();
                return;
            }
            if( !is_path_line( line ) )
            {
                file.seekg( line_start );
                return;
            }
        }
    }
} // namespace

namespace geode::internal
{
    std::optional< WLTrajectory > read_wl_trajectory( std::ifstream& file )
    {
        if( !goto_keyword_if_it_exists( file, "GOCAD Well" ) )
        {
            return std::nullopt;
        }
        WLTrajectory trajectory;
        trajectory.name = read_header( file ).name;
        trajectory.crs = read_CRS( file );
        trajectory.points.push_back( read_ref( file, trajectory.crs ) );
        trajectory.measured_depths.push_back( 0. );
        read_paths( file, trajectory );
        return trajectory;
    }
} // namespace geode::internal
