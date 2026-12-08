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

#include <geode/geosciences_io/model/internal/desurvey.hpp>

#include <algorithm>
#include <cmath>

#include <absl/algorithm/container.h>

#include <geode/basic/assert.hpp>
#include <geode/basic/types.hpp>

#include <geode/geometry/vector.hpp>

namespace
{
    constexpr auto DEGREES_TO_RADIANS = 3.14159265358979323846 / 180.;

    geode::Vector3D tangent( const geode::internal::SurveyStation& station )
    {
        const auto inclination = station.inclination * DEGREES_TO_RADIANS;
        const auto azimuth = station.azimuth * DEGREES_TO_RADIANS;
        return geode::Vector3D{ { std::sin( inclination ) * std::sin( azimuth ),
            std::sin( inclination ) * std::cos( azimuth ),
            -std::cos( inclination ) } };
    }

    struct Node
    {
        double depth;
        geode::Vector3D tangent;
        geode::Point3D position;
    };

    /*!
     * Position after the length from the node, along the arc going from the
     * node tangent to the tangent at the end of the segment.
     */
    geode::Point3D advance( const Node& node,
        const geode::Vector3D& end_tangent,
        double segment,
        double length )
    {
        const auto cosine =
            std::clamp( node.tangent.dot( end_tangent ), -1., 1. );
        const auto dogleg = std::acos( cosine );
        const auto sine = std::sin( dogleg );
        const auto ratio = length / segment;
        auto tangent_at_length = node.tangent;
        auto factor = 1.;
        if( dogleg > geode::GLOBAL_EPSILON && sine > geode::GLOBAL_EPSILON )
        {
            const auto angle = dogleg * ratio;
            tangent_at_length = ( node.tangent * std::sin( dogleg - angle )
                                    + end_tangent * std::sin( angle ) )
                                / sine;
            if( angle > geode::GLOBAL_EPSILON )
            {
                factor = std::tan( angle / 2. ) / ( angle / 2. );
            }
        }
        return node.position
               + ( ( node.tangent + tangent_at_length ) * ( length / 2. )
                   * factor );
    }

    std::vector< Node > create_nodes( const geode::Point3D& collar,
        absl::Span< const geode::internal::SurveyStation > stations )
    {
        std::vector< Node > nodes;
        if( stations.empty() )
        {
            nodes.push_back( { 0., tangent( { 0., 0., 0. } ), collar } );
            return nodes;
        }
        nodes.push_back( { 0., tangent( stations.front() ), collar } );
        for( const auto& station : stations )
        {
            const auto end_tangent = tangent( station );
            if( station.depth <= nodes.back().depth + geode::GLOBAL_EPSILON )
            {
                nodes.back().tangent = end_tangent;
                continue;
            }
            const auto length = station.depth - nodes.back().depth;
            const auto position =
                advance( nodes.back(), end_tangent, length, length );
            nodes.push_back( { station.depth, end_tangent, position } );
        }
        return nodes;
    }
} // namespace

namespace geode::internal
{
    std::vector< Point3D > desurvey( const Point3D& collar,
        absl::Span< const SurveyStation > stations,
        absl::Span< const double > depths )
    {
        OpenGeodeGeosciencesIOModelException::check_exception(
            absl::c_is_sorted( stations,
                []( const auto& station0, const auto& station1 ) {
                    return station0.depth < station1.depth;
                } ),
            nullptr, OpenGeodeException::TYPE::data,
            "[desurvey] Stations should be sorted by depth" );
        const auto nodes = create_nodes( collar, stations );
        std::vector< Point3D > positions;
        positions.reserve( depths.size() );
        for( const auto depth : depths )
        {
            OpenGeodeGeosciencesIOModelException::check_exception( depth >= 0.,
                nullptr, OpenGeodeException::TYPE::data,
                "[desurvey] Negative depth" );
            const auto next = absl::c_upper_bound(
                nodes, depth, []( double value, const Node& node ) {
                    return value < node.depth;
                } );
            const auto& node = *std::prev( next );
            const auto length = depth - node.depth;
            if( next == nodes.end() )
            {
                positions.push_back(
                    advance( node, node.tangent, 1., length ) );
            }
            else
            {
                positions.push_back( advance(
                    node, next->tangent, next->depth - node.depth, length ) );
            }
        }
        return positions;
    }
} // namespace geode::internal
