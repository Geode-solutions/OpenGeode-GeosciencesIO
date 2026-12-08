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

#include <geode/geosciences_io/model/internal/wl_well_input.hpp>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>

#include <absl/algorithm/container.h>
#include <absl/container/flat_hash_map.h>
#include <absl/strings/numbers.h>

#include <geode/basic/attribute_manager.hpp>
#include <geode/basic/attribute_utils.hpp>
#include <geode/basic/file.hpp>
#include <geode/basic/logger.hpp>
#include <geode/basic/range.hpp>
#include <geode/basic/string.hpp>
#include <geode/basic/types.hpp>
#include <geode/basic/uuid.hpp>
#include <geode/basic/variable_attribute.hpp>

#include <geode/geometry/point.hpp>
#include <geode/geometry/vector.hpp>

#include <geode/mesh/builder/edged_curve_builder.hpp>
#include <geode/mesh/core/edged_curve.hpp>
#include <geode/mesh/core/point_set.hpp>

#include <geode/model/helpers/convert_to_wire.hpp>
#include <geode/model/mixin/core/corner.hpp>
#include <geode/model/mixin/core/line.hpp>

#include <geode/geosciences/explicit/representation/builder/well_builder.hpp>
#include <geode/geosciences/explicit/representation/core/well.hpp>

#include <geode/geosciences_io/mesh/internal/wl_common.hpp>

namespace
{
    struct WLMarker
    {
        std::string name;
        double depth;
    };

    struct WLZone
    {
        std::string name;
        double top;
        double bottom;
    };

    struct WLLog
    {
        std::string name;
        std::vector< std::pair< double, double > > records;
    };

    /*!
     * Everything a "GOCAD Well" block holds, depths being measured depths.
     */
    struct WLWellData
    {
        geode::internal::WLTrajectory trajectory;
        std::vector< WLMarker > markers;
        std::vector< WLZone > zones;
        std::vector< WLLog > logs;
    };

    double to_double( std::string_view token )
    {
        double value{ 0. };
        if( absl::SimpleAtod( token, &value ) )
        {
            return value;
        }
        return std::numeric_limits< double >::quiet_NaN();
    }

    /*!
     * Reads the entries following the PATH lines, until the END of the block
     * or the next Well. Supported forms (unknown keywords are skipped):
     *   MRKR <name> <type> <md>   (<name> <md> is accepted too)
     *   ZONE <name> <top_md> <bottom_md> [<index>]
     *   WLOG <name> [<unit>]  (or WELL_CURVE <name> ...) followed by
     *   REC <md> <value> lines
     */
    /*!
     * Adds the MRKR, ZONE or WLOG entry given by the tokens, other keywords
     * are skipped.
     * @return true if a log was started.
     */
    bool add_entry(
        absl::Span< const std::string_view > tokens, WLWellData& data )
    {
        const auto keyword = tokens.front();
        if( keyword == "MRKR" && tokens.size() >= 3 )
        {
            const auto depth = tokens.size() >= 4 ? tokens[3] : tokens[2];
            data.markers.push_back(
                { std::string{ tokens[1] }, to_double( depth ) } );
        }
        else if( keyword == "ZONE" && tokens.size() >= 4 )
        {
            data.zones.push_back( { std::string{ tokens[1] },
                to_double( tokens[2] ), to_double( tokens[3] ) } );
        }
        else if( ( keyword == "WLOG" || keyword == "WELL_CURVE" )
                 && tokens.size() >= 2 )
        {
            data.logs.push_back( { std::string{ tokens[1] }, {} } );
            return true;
        }
        return false;
    }

    void read_entries( std::ifstream& file, WLWellData& data )
    {
        auto in_log = false;
        std::string line;
        auto line_start = file.tellg();
        while( std::getline( file, line ) )
        {
            const auto tokens = geode::string_split( line );
            if( !tokens.empty() )
            {
                const auto keyword = tokens.front();
                if( keyword == "GOCAD" )
                {
                    file.seekg( line_start );
                    return;
                }
                if( keyword == "END" )
                {
                    return;
                }
                if( keyword == "REC" )
                {
                    if( in_log && tokens.size() >= 3 )
                    {
                        data.logs.back().records.emplace_back(
                            to_double( tokens[1] ), to_double( tokens[2] ) );
                    }
                }
                else
                {
                    in_log = add_entry( tokens, data );
                }
            }
            line_start = file.tellg();
        }
        file.clear();
    }

    /*!
     * Trajectory polyline sampled at increasing measured depths. The
     * abscissa is the cumulated 3D length from the first point, as in the
     * Wire built by convert_curve_into_wire.
     */
    class Trajectory
    {
    public:
        explicit Trajectory( const WLWellData& data )
        {
            const auto& base = data.trajectory;
            geode::OpenGeodeGeosciencesIOModelException::check_exception(
                absl::c_is_sorted( base.measured_depths ), nullptr,
                geode::OpenGeodeException::TYPE::data,
                "[WLWellInput] Measured depths are not increasing" );
            std::vector< std::pair< double, geode::Point3D > > samples;
            for( const auto point_id : geode::Range{ base.points.size() } )
            {
                samples.emplace_back(
                    base.measured_depths[point_id], base.points[point_id] );
            }
            add_log_samples( data, samples );
            std::stable_sort( samples.begin(), samples.end(),
                []( const auto& sample0, const auto& sample1 ) {
                    return sample0.first < sample1.first;
                } );
            for( const auto& [depth, point] : samples )
            {
                abscissas_.push_back(
                    depths_.empty()
                        ? 0.
                        : abscissas_.back()
                              + geode::Vector3D{ points_.back(), point }
                                  .length() );
                depths_.push_back( depth );
                points_.push_back( point );
            }
        }

        [[nodiscard]] const std::vector< double >& depths() const
        {
            return depths_;
        }

        [[nodiscard]] const geode::Point3D& point(
            geode::index_t point_id ) const
        {
            return points_[point_id];
        }

        [[nodiscard]] bool contains( double depth ) const
        {
            return depth >= depths_.front() - geode::GLOBAL_EPSILON
                   && depth <= depths_.back() + geode::GLOBAL_EPSILON;
        }

        [[nodiscard]] double length() const
        {
            return abscissas_.back();
        }

        /*!
         * Index of the sample at the given depth.
         */
        [[nodiscard]] std::optional< geode::index_t > sample(
            double depth ) const
        {
            const auto depth_it =
                absl::c_lower_bound( depths_, depth - geode::GLOBAL_EPSILON );
            if( depth_it != depths_.end()
                && std::fabs( *depth_it - depth ) <= geode::GLOBAL_EPSILON )
            {
                return static_cast< geode::index_t >(
                    std::distance( depths_.begin(), depth_it ) );
            }
            return std::nullopt;
        }

        [[nodiscard]] double abscissa( double depth ) const
        {
            if( const auto sample_id = sample( depth ) )
            {
                return abscissas_[sample_id.value()];
            }
            const auto next = static_cast< geode::index_t >( std::distance(
                depths_.begin(), absl::c_upper_bound( depths_, depth ) ) );
            if( next == 0 )
            {
                return 0.;
            }
            if( next == depths_.size() )
            {
                return length();
            }
            const auto ratio = ( depth - depths_[next - 1] )
                               / ( depths_[next] - depths_[next - 1] );
            return abscissas_[next - 1]
                   + ( ratio * ( abscissas_[next] - abscissas_[next - 1] ) );
        }

    private:
        static geode::Point3D interpolate(
            const WLWellData& data, double depth )
        {
            const auto& depths = data.trajectory.measured_depths;
            const auto& points = data.trajectory.points;
            auto next = static_cast< geode::index_t >( std::distance(
                depths.begin(), absl::c_upper_bound( depths, depth ) ) );
            next = std::clamp( next, geode::index_t{ 1 },
                static_cast< geode::index_t >( depths.size() - 1 ) );
            const auto delta = depths[next] - depths[next - 1];
            const auto ratio =
                delta > 0. ? ( depth - depths[next - 1] ) / delta : 0.;
            return points[next - 1]
                   + geode::Vector3D{ points[next - 1], points[next] } * ratio;
        }

        void add_log_samples( const WLWellData& data,
            std::vector< std::pair< double, geode::Point3D > >& samples ) const
        {
            if( data.trajectory.points.size() < 2 )
            {
                return;
            }
            const auto& depths = data.trajectory.measured_depths;
            std::vector< double > extra_depths;
            for( const auto& log : data.logs )
            {
                for( const auto& record : log.records )
                {
                    const auto depth = record.first;
                    if( std::isfinite( depth )
                        && depth >= depths.front() - geode::GLOBAL_EPSILON
                        && depth <= depths.back() + geode::GLOBAL_EPSILON )
                    {
                        extra_depths.push_back( depth );
                    }
                }
            }
            absl::c_sort( extra_depths );
            extra_depths.erase(
                std::unique( extra_depths.begin(), extra_depths.end(),
                    []( double depth0, double depth1 ) {
                        return std::fabs( depth1 - depth0 )
                               <= geode::GLOBAL_EPSILON;
                    } ),
                extra_depths.end() );
            for( const auto depth : extra_depths )
            {
                const auto trajectory_it = absl::c_lower_bound(
                    depths, depth - geode::GLOBAL_EPSILON );
                if( trajectory_it != depths.end()
                    && std::fabs( *trajectory_it - depth )
                           <= geode::GLOBAL_EPSILON )
                {
                    continue;
                }
                samples.emplace_back( depth, interpolate( data, depth ) );
            }
        }

    private:
        std::vector< double > depths_;
        std::vector< double > abscissas_;
        std::vector< geode::Point3D > points_;
    };

    class WLWellBuilder
    {
    public:
        explicit WLWellBuilder( const WLWellData& data )
            : data_( data ), trajectory_( data )
        {
        }

        geode::Well build()
        {
            const auto curve = build_curve();
            const auto marker_abscissas = abscissas_of( data_.markers );
            const auto zone_abscissas = abscissas_of( data_.zones );
            std::vector< double > corner_abscissas;
            for( const auto& marker : marker_abscissas )
            {
                corner_abscissas.push_back( marker.second );
            }
            for( const auto& zone : zone_abscissas )
            {
                corner_abscissas.push_back( zone.second.first );
                corner_abscissas.push_back( zone.second.second );
            }
            geode::Well well{ geode::convert_curve_into_wire(
                *curve, corner_abscissas ) };
            geode::WellBuilder builder{ well };
            if( data_.trajectory.name )
            {
                builder.set_name( data_.trajectory.name.value() );
            }
            add_horizons( well, builder, marker_abscissas );
            add_units( well, builder, zone_abscissas );
            return well;
        }

    private:
        [[nodiscard]] std::unique_ptr< geode::EdgedCurve3D > build_curve() const
        {
            auto curve = geode::EdgedCurve3D::create();
            auto builder = geode::EdgedCurveBuilder3D::create( *curve );
            for( const auto sample_id :
                geode::Range{ trajectory_.depths().size() } )
            {
                const auto vertex_id =
                    builder->create_point( trajectory_.point( sample_id ) );
                if( sample_id != 0 )
                {
                    builder->create_edge( vertex_id - 1, vertex_id );
                }
            }
            for( const auto& log : data_.logs )
            {
                auto attribute = log_attribute( *curve, log.name );
                for( const auto& [depth, value] : log.records )
                {
                    if( const auto sample_id = trajectory_.sample( depth ) )
                    {
                        attribute->set_value( sample_id.value(), value );
                    }
                }
            }
            return curve;
        }

        static std::shared_ptr< geode::VariableAttribute< double > >
            log_attribute( geode::EdgedCurve3D& curve, std::string_view name )
        {
            auto& manager = curve.vertex_attribute_manager();
            if( const auto ids = manager.attribute_ids_matching_name( name ) )
            {
                return manager
                    .find_attribute< geode::VariableAttribute, double >(
                        ids->front() );
            }
            constexpr auto NO_VALUE =
                std::numeric_limits< double >::quiet_NaN();
            geode::AttributeValues< double > values;
            values.default_value = NO_VALUE;
            values.no_value = NO_VALUE;
            geode::AttributeProperties properties;
            properties.assignable = true;
            properties.interpolable = true;
            properties.transferable = true;
            const auto attribute_id =
                manager.create_attribute< geode::VariableAttribute, double >(
                    name, values, properties );
            return manager.find_attribute< geode::VariableAttribute, double >(
                attribute_id );
        }

        [[nodiscard]] std::optional< double > abscissa_of(
            std::string_view what, std::string_view name, double depth ) const
        {
            if( !std::isfinite( depth ) || !trajectory_.contains( depth ) )
            {
                geode::Logger::warning( "[WLWellInput] ", what, " ", name,
                    " is outside of the Well trajectory, ignored" );
                return std::nullopt;
            }
            return std::clamp(
                trajectory_.abscissa( depth ), 0., trajectory_.length() );
        }

        [[nodiscard]] std::vector< std::pair< std::string, double > >
            abscissas_of( const std::vector< WLMarker >& markers ) const
        {
            std::vector< std::pair< std::string, double > > result;
            for( const auto& marker : markers )
            {
                if( const auto abscissa =
                        abscissa_of( "Marker", marker.name, marker.depth ) )
                {
                    result.emplace_back( marker.name, abscissa.value() );
                }
            }
            return result;
        }

        [[nodiscard]] std::vector<
            std::pair< std::string, std::pair< double, double > > >
            abscissas_of( const std::vector< WLZone >& zones ) const
        {
            std::vector< std::pair< std::string, std::pair< double, double > > >
                result;
            for( const auto& zone : zones )
            {
                const auto top = abscissa_of( "Zone", zone.name, zone.top );
                const auto bottom =
                    abscissa_of( "Zone", zone.name, zone.bottom );
                if( top && bottom )
                {
                    result.push_back( { zone.name,
                        { std::min( top.value(), bottom.value() ),
                            std::max( top.value(), bottom.value() ) } } );
                }
            }
            return result;
        }

        static const geode::Corner1D& corner_at(
            const geode::Well& well, double abscissa )
        {
            for( const auto& corner : well.corners() )
            {
                if( std::fabs( corner.mesh().point( 0 ).value( 0 ) - abscissa )
                    <= geode::GLOBAL_EPSILON )
                {
                    return corner;
                }
            }
            throw geode::OpenGeodeGeosciencesIOModelException{ nullptr,
                geode::OpenGeodeException::TYPE::data,
                "[WLWellInput] Cannot find the Corner at abscissa ", abscissa };
        }

        static void add_horizons( const geode::Well& well,
            geode::WellBuilder& builder,
            const std::vector< std::pair< std::string, double > >& markers )
        {
            absl::flat_hash_map< std::string, geode::uuid > horizons;
            for( const auto& [name, abscissa] : markers )
            {
                auto horizon_it = horizons.find( name );
                if( horizon_it == horizons.end() )
                {
                    const auto& horizon_id = builder.add_horizon();
                    builder.set_horizon_name(
                        well.horizon( horizon_id ), name );
                    horizon_it = horizons.emplace( name, horizon_id ).first;
                }
                const auto& horizon = well.horizon( horizon_it->second );
                const auto& corner = corner_at( well, abscissa );
                if( !well.is_horizon_item( corner, horizon ) )
                {
                    builder.add_corner_in_horizon( corner, horizon );
                }
            }
        }

        static void add_units( const geode::Well& well,
            geode::WellBuilder& builder,
            const std::vector<
                std::pair< std::string, std::pair< double, double > > >& zones )
        {
            absl::flat_hash_map< std::string, geode::uuid > units;
            for( const auto& [name, bounds] : zones )
            {
                auto unit_it = units.find( name );
                if( unit_it == units.end() )
                {
                    const auto& unit_id = builder.add_stratigraphic_unit();
                    builder.set_stratigraphic_unit_name(
                        well.stratigraphic_unit( unit_id ), name );
                    unit_it = units.emplace( name, unit_id ).first;
                }
                const auto& unit = well.stratigraphic_unit( unit_it->second );
                for( const auto& line : well.lines() )
                {
                    const auto& mesh = line.mesh();
                    const auto start = mesh.point( 0 ).value( 0 );
                    const auto end =
                        mesh.point( mesh.nb_vertices() - 1 ).value( 0 );
                    if( std::min( start, end )
                            >= bounds.first - geode::GLOBAL_EPSILON
                        && std::max( start, end )
                               <= bounds.second + geode::GLOBAL_EPSILON
                        && !well.is_stratigraphic_unit_item( line, unit ) )
                    {
                        builder.add_line_in_stratigraphic_unit( line, unit );
                    }
                }
            }
        }

    private:
        const WLWellData& data_;
        Trajectory trajectory_;
    };
} // namespace

namespace geode::internal
{
    std::vector< Well > WLWellInput::read()
    {
        std::ifstream file{ to_string( this->filename() ), std::ios::binary };
        OpenGeodeGeosciencesIOModelException::check_exception( file.good(),
            nullptr, OpenGeodeException::TYPE::data,
            "Error while opening file: ", this->filename() );
        std::vector< Well > wells;
        while( auto trajectory = read_wl_trajectory( file ) )
        {
            WLWellData data;
            data.trajectory = std::move( trajectory.value() );
            read_entries( file, data );
            wells.push_back( WLWellBuilder{ data }.build() );
        }
        OpenGeodeGeosciencesIOModelException::check_exception( !wells.empty(),
            nullptr, OpenGeodeException::TYPE::data,
            "[WLWellInput] Cannot find Well in the file" );
        return wells;
    }

    Percentage WLWellInput::is_loadable() const
    {
        std::ifstream file{ to_string( this->filename() ) };
        if( goto_keyword_if_it_exists( file, "GOCAD Well" ) )
        {
            return Percentage{ 1 };
        }
        return Percentage{ 0 };
    }
} // namespace geode::internal
