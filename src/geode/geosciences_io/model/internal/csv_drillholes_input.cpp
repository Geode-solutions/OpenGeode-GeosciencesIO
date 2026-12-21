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

#include <geode/geosciences_io/model/internal/csv_drillholes_input.hpp>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <functional>
#include <optional>

#include <absl/algorithm/container.h>
#include <absl/container/flat_hash_map.h>
#include <absl/strings/ascii.h>
#include <absl/strings/match.h>
#include <absl/strings/numbers.h>
#include <absl/strings/str_cat.h>
#include <absl/strings/str_split.h>

#include <geode/basic/file.hpp>
#include <geode/basic/logger.hpp>
#include <geode/basic/percentage.hpp>
#include <geode/basic/range.hpp>
#include <geode/basic/string.hpp>

#include <geode/geometry/point.hpp>

#include <geode/mesh/builder/edged_curve_builder.hpp>
#include <geode/mesh/core/edged_curve.hpp>

#include <geode/model/helpers/convert_to_wire.hpp>

#include <geode/geosciences/explicit/representation/builder/well_builder.hpp>
#include <geode/geosciences/explicit/representation/core/well.hpp>

#include <geode/geosciences_io/model/internal/desurvey.hpp>
#include <geode/geosciences_io/model/internal/well_units.hpp>

namespace
{
    using Aliases = std::vector< std::string_view >;

    constexpr auto LOG_PREFIX = "[CSVDrillholesInput]";
    constexpr auto SURVEY_SUFFIX = "_survey.csv";
    constexpr auto INTERVALS_SUFFIX = "_intervals.csv";
    constexpr auto MARKERS_SUFFIX = "_markers.csv";
    constexpr double DEGREES_FLAT_TO_VERTICAL = 90.;

    const Aliases HOLE_ALIASES{ "HOLEID", "HOLE_ID", "BHID", "HOLE", "DHID",
        "WELL", "DRILLHOLE", "DRILLHOLE_ID" };
    const Aliases X_ALIASES{ "X", "EAST", "EASTING", "XCOLLAR" };
    const Aliases Y_ALIASES{ "Y", "NORTH", "NORTHING", "YCOLLAR" };
    const Aliases Z_ALIASES{ "Z", "RL", "ELEV", "ELEVATION", "ZCOLLAR" };
    const Aliases MAX_DEPTH_ALIASES{ "DEPTH", "MAX_DEPTH", "MAXDEPTH", "TD",
        "TOTAL_DEPTH", "LENGTH", "EOH" };
    const Aliases SURVEY_DEPTH_ALIASES{ "DEPTH", "AT", "MD" };
    const Aliases DIP_ALIASES{ "DIP" };
    const Aliases INCLINATION_ALIASES{ "INCL", "INCLINATION" };
    const Aliases AZIMUTH_ALIASES{ "AZIMUTH", "AZI", "AZ", "BEARING" };
    const Aliases FROM_ALIASES{ "FROM", "DEPTH_FROM", "FROM_DEPTH" };
    const Aliases TO_ALIASES{ "TO", "DEPTH_TO", "TO_DEPTH" };
    const Aliases MARKER_DEPTH_ALIASES{ "MD", "DEPTH" };
    const Aliases MARKER_NAME_ALIASES{ "HORIZON", "SURFACE", "MARKER", "TOP" };

    std::string clean_cell( std::string_view cell )
    {
        auto cleaned = absl::StripAsciiWhitespace( cell );
        if( cleaned.size() >= 2 && cleaned.front() == '"'
            && cleaned.back() == '"' )
        {
            cleaned = absl::StripAsciiWhitespace(
                cleaned.substr( 1, cleaned.size() - 2 ) );
        }
        return std::string{ cleaned };
    }

    std::vector< std::string > split_line( std::string_view line )
    {
        std::vector< std::string > cells;
        for( const auto cell : absl::StrSplit( line, ',' ) )
        {
            cells.push_back( clean_cell( cell ) );
        }
        return cells;
    }

    std::vector< std::string > read_header( std::string_view filename )
    {
        std::ifstream file{ geode::to_string( filename ) };
        std::string line;
        while( std::getline( file, line ) )
        {
            if( !absl::StripAsciiWhitespace( line ).empty() )
            {
                auto cells = split_line( line );
                if( !cells.empty()
                    && absl::StartsWith( cells.front(), "\xEF\xBB\xBF" ) )
                {
                    cells.front() = cells.front().substr( 3 );
                }
                for( auto& cell : cells )
                {
                    absl::AsciiStrToUpper( &cell );
                }
                return cells;
            }
        }
        return {};
    }

    std::optional< geode::index_t > find_column(
        const std::vector< std::string >& header, const Aliases& aliases )
    {
        for( const auto column : geode::Indices{ header } )
        {
            if( absl::c_linear_search( aliases, header[column] ) )
            {
                return column;
            }
        }
        return std::nullopt;
    }

    struct Table
    {
        std::vector< std::string > header;
        std::vector< std::vector< std::string > > rows;
    };

    Table read_table( std::string_view filename )
    {
        Table table;
        table.header = read_header( filename );
        std::ifstream file{ geode::to_string( filename ) };
        geode::OpenGeodeGeosciencesIOModelException::check_exception(
            file.good(), nullptr, geode::OpenGeodeException::TYPE::data,
            LOG_PREFIX, " Error while opening file: ", filename );
        std::string line;
        auto header_skipped = false;
        while( std::getline( file, line ) )
        {
            if( absl::StripAsciiWhitespace( line ).empty() )
            {
                continue;
            }
            if( !header_skipped )
            {
                header_skipped = true;
                continue;
            }
            table.rows.push_back( split_line( line ) );
        }
        return table;
    }

    std::optional< double > to_number(
        const std::vector< std::string >& row, geode::index_t column )
    {
        double value{ 0. };
        if( column < row.size() && absl::SimpleAtod( row[column], &value )
            && std::isfinite( value ) )
        {
            return value;
        }
        return std::nullopt;
    }

    std::string_view cell( const std::vector< std::string >& row,
        std::optional< geode::index_t > column )
    {
        if( column && column.value() < row.size() )
        {
            return row[column.value()];
        }
        return {};
    }

    struct Interval
    {
        std::string name;
        double from;
        double to;
    };

    struct Hole
    {
        std::string name;
        geode::Point3D collar;
        std::optional< double > max_depth;
        std::vector< geode::internal::SurveyStation > stations;
        std::vector< Interval > intervals;
        std::vector< std::pair< std::string, double > > markers;
    };

    std::string companion( std::string_view filename, std::string_view suffix )
    {
        return absl::StrCat(
            geode::filepath_without_extension( filename ).string(), suffix );
    }

    class DrillholesReader
    {
    public:
        explicit DrillholesReader( std::string_view filename )
            : filename_( filename )
        {
            read_collars();
            const auto survey_file = companion( filename_, SURVEY_SUFFIX );
            if( geode::file_exists( survey_file ) )
            {
                read_survey( survey_file );
            }
            const auto intervals_file =
                companion( filename_, INTERVALS_SUFFIX );
            if( geode::file_exists( intervals_file ) )
            {
                read_intervals( intervals_file );
            }
            const auto markers_file = companion( filename_, MARKERS_SUFFIX );
            if( geode::file_exists( markers_file ) )
            {
                read_markers( markers_file );
            }
        }

        std::vector< geode::Well > build_wells() const
        {
            std::vector< geode::Well > wells;
            for( const auto& hole : holes_ )
            {
                if( auto well = build_well( hole ) )
                {
                    wells.push_back( std::move( well.value() ) );
                }
            }
            geode::OpenGeodeGeosciencesIOModelException::check_exception(
                !wells.empty(), nullptr, geode::OpenGeodeException::TYPE::data,
                LOG_PREFIX, " No valid drillhole in ", filename_ );
            return wells;
        }

    private:
        static std::vector< double > sample_depths(
            const Hole& hole, double length )
        {
            std::vector< double > depths{ 0., length };
            for( const auto& station : hole.stations )
            {
                depths.push_back( station.depth );
            }
            for( const auto& interval : hole.intervals )
            {
                depths.push_back( interval.from );
                depths.push_back( interval.to );
            }
            for( const auto& marker : hole.markers )
            {
                depths.push_back( marker.second );
            }
            depths.erase( std::remove_if( depths.begin(), depths.end(),
                              [length]( double depth ) {
                                  return depth < 0. || depth > length;
                              } ),
                depths.end() );
            absl::c_sort( depths );
            depths.erase( std::unique( depths.begin(), depths.end(),
                              []( double depth0, double depth1 ) {
                                  return depth1 - depth0
                                         <= geode::GLOBAL_EPSILON;
                              } ),
                depths.end() );
            return depths;
        }

        static double hole_length( const Hole& hole )
        {
            if( hole.max_depth && hole.max_depth.value() > 0. )
            {
                return hole.max_depth.value();
            }
            auto length = 0.;
            for( const auto& station : hole.stations )
            {
                length = std::max( length, station.depth );
            }
            for( const auto& interval : hole.intervals )
            {
                length = std::max( length, interval.to );
            }
            return length;
        }

        /*!
         * Intervals sorted by depth, clipped to the hole (with a warning) and
         * without the ones overlapping a previous one.
         */
        static std::vector< Interval > valid_intervals(
            const Hole& hole, double length )
        {
            auto intervals = hole.intervals;
            std::stable_sort( intervals.begin(), intervals.end(),
                []( const Interval& interval0, const Interval& interval1 ) {
                    return interval0.from < interval1.from;
                } );
            std::vector< Interval > valid;
            auto last_end = 0.;
            for( auto& interval : intervals )
            {
                const auto clipped =
                    interval.to > length + geode::GLOBAL_EPSILON;
                interval.to = std::min( interval.to, length );
                if( interval.to - interval.from <= geode::GLOBAL_EPSILON )
                {
                    geode::Logger::warning( LOG_PREFIX, " Hole ", hole.name,
                        ": the interval ", interval.name,
                        " is empty or outside of the hole, ignored" );
                }
                else if( !valid.empty()
                         && interval.from < last_end - geode::GLOBAL_EPSILON )
                {
                    geode::Logger::warning( LOG_PREFIX, " Hole ", hole.name,
                        ": the interval ", interval.name, " starting at ",
                        interval.from,
                        " overlaps a previous interval, ignored" );
                }
                else
                {
                    if( clipped )
                    {
                        geode::Logger::warning( LOG_PREFIX, " Hole ", hole.name,
                            ": the interval ", interval.name,
                            " is clipped at the max depth of the hole (",
                            length, ")" );
                    }
                    last_end = interval.to;
                    valid.push_back( std::move( interval ) );
                }
            }
            return valid;
        }

        /*!
         * The abscissa along the Well is the measured depth.
         */
        std::optional< geode::Well > build_well( const Hole& hole ) const
        {
            const auto length = hole_length( hole );
            if( length <= geode::GLOBAL_EPSILON )
            {
                geode::Logger::warning( LOG_PREFIX, " Hole ", hole.name,
                    " has no length (no max depth, survey or interval), "
                    "ignored" );
                return std::nullopt;
            }
            const auto depths = sample_depths( hole, length );
            const auto points =
                geode::internal::desurvey( hole.collar, hole.stations, depths );
            auto curve = geode::EdgedCurve3D::create();
            auto curve_builder = geode::EdgedCurveBuilder3D::create( *curve );
            for( const auto point_id : geode::Indices{ points } )
            {
                curve_builder->create_point( points[point_id] );
                if( point_id != 0 )
                {
                    curve_builder->create_edge( point_id - 1, point_id );
                }
            }
            const auto abscissa_of = [&depths]( double depth ) {
                return *absl::c_lower_bound(
                    depths, depth - geode::GLOBAL_EPSILON );
            };
            std::vector< geode::internal::AbscissaInterval > intervals;
            std::vector< double > corner_abscissas;
            const auto add_corner = [&corner_abscissas, &depths](
                                        double abscissa ) {
                if( abscissa > geode::GLOBAL_EPSILON
                    && abscissa < depths.back() - geode::GLOBAL_EPSILON
                    && absl::c_none_of(
                        corner_abscissas,
                        [abscissa]( double other ) {
                            return std::fabs( abscissa - other )
                                   <= geode::GLOBAL_EPSILON;
                        } ) )
                {
                    corner_abscissas.push_back( abscissa );
                }
            };
            for( const auto& interval : valid_intervals( hole, length ) )
            {
                const auto start = abscissa_of( interval.from );
                const auto end = abscissa_of( interval.to );
                intervals.push_back( { interval.name, start, end } );
                add_corner( start );
                add_corner( end );
            }
            std::vector< std::pair< std::string, double > > markers;
            for( const auto& [name, depth] : hole.markers )
            {
                if( depth < 0. || depth > length )
                {
                    geode::Logger::warning( LOG_PREFIX, " Hole ", hole.name,
                        ": the marker ", name, " at ", depth,
                        " is outside of the hole, ignored" );
                    continue;
                }
                const auto abscissa = abscissa_of( depth );
                markers.emplace_back( name, abscissa );
                add_corner( abscissa );
            }
            geode::Well well{ geode::convert_curve_into_wire(
                *curve, corner_abscissas, depths ) };
            geode::WellBuilder builder{ well };
            builder.set_name( hole.name );
            geode::internal::add_horizons( well, builder, markers );
            geode::internal::add_stratigraphic_units(
                well, builder, intervals );
            return well;
        }

        void read_collars()
        {
            const auto table = read_table( filename_ );
            const auto hole_column = find_column( table.header, HOLE_ALIASES );
            const auto x_column = find_column( table.header, X_ALIASES );
            const auto y_column = find_column( table.header, Y_ALIASES );
            const auto z_column = find_column( table.header, Z_ALIASES );
            geode::OpenGeodeGeosciencesIOModelException::check_exception(
                hole_column && x_column && y_column && z_column, nullptr,
                geode::OpenGeodeException::TYPE::data, LOG_PREFIX,
                " The collar file needs hole id, X, Y and Z columns" );
            const auto depth_column =
                find_column( table.header, MAX_DEPTH_ALIASES );
            for( const auto& row : table.rows )
            {
                const auto name = cell( row, hole_column );
                const auto east = to_number( row, x_column.value() );
                const auto north = to_number( row, y_column.value() );
                const auto elevation = to_number( row, z_column.value() );
                if( name.empty() || !east || !north || !elevation )
                {
                    geode::Logger::warning( LOG_PREFIX,
                        " Collar row without hole id or numeric X, Y and Z, "
                        "ignored" );
                    continue;
                }
                if( hole_ids_.contains( name ) )
                {
                    geode::Logger::warning( LOG_PREFIX, " Hole ", name,
                        " is defined twice, the second collar is ignored" );
                    continue;
                }
                Hole hole{ std::string{ name },
                    geode::Point3D{
                        { east.value(), north.value(), elevation.value() } },
                    {}, {}, {}, {} };
                if( depth_column )
                {
                    hole.max_depth = to_number( row, depth_column.value() );
                }
                hole_ids_.emplace(
                    hole.name, static_cast< geode::index_t >( holes_.size() ) );
                holes_.push_back( std::move( hole ) );
            }
        }

        std::optional< std::reference_wrapper< Hole > > find_hole(
            std::string_view name )
        {
            const auto hole_it = hole_ids_.find( name );
            if( hole_it == hole_ids_.end() )
            {
                return std::nullopt;
            }
            return std::ref( holes_[hole_it->second] );
        }

        void read_survey( std::string_view survey_file )
        {
            const auto table = read_table( survey_file );
            const auto hole_column = find_column( table.header, HOLE_ALIASES );
            const auto depth_column =
                find_column( table.header, SURVEY_DEPTH_ALIASES );
            const auto inclination_column =
                find_column( table.header, INCLINATION_ALIASES );
            const auto dip_column = find_column( table.header, DIP_ALIASES );
            const auto azimuth_column =
                find_column( table.header, AZIMUTH_ALIASES );
            geode::OpenGeodeGeosciencesIOModelException::check_exception(
                hole_column && depth_column && azimuth_column
                    && ( inclination_column || dip_column ),
                nullptr, geode::OpenGeodeException::TYPE::data, LOG_PREFIX,
                " The survey file needs hole id, depth, dip or inclination "
                "and azimuth columns" );
            for( const auto& row : table.rows )
            {
                auto hole = find_hole( cell( row, hole_column ) );
                const auto depth = to_number( row, depth_column.value() );
                const auto azimuth = to_number( row, azimuth_column.value() );
                const auto angle = to_number(
                    row, inclination_column ? inclination_column.value()
                                            : dip_column.value() );
                if( !hole || !depth || !azimuth || !angle )
                {
                    geode::Logger::warning( LOG_PREFIX,
                        " Survey row of an unknown hole or without numeric "
                        "values, ignored" );
                    continue;
                }
                const auto inclination =
                    inclination_column
                        ? angle.value()
                        : DEGREES_FLAT_TO_VERTICAL + angle.value();
                hole->get().stations.push_back(
                    { depth.value(), inclination, azimuth.value() } );
            }
            for( auto& hole : holes_ )
            {
                absl::c_stable_sort( hole.stations,
                    []( const auto& station0, const auto& station1 ) {
                        return station0.depth < station1.depth;
                    } );
            }
        }

        void read_intervals( std::string_view intervals_file )
        {
            const auto table = read_table( intervals_file );
            const auto hole_column = find_column( table.header, HOLE_ALIASES );
            const auto from_column = find_column( table.header, FROM_ALIASES );
            const auto to_column = find_column( table.header, TO_ALIASES );
            geode::OpenGeodeGeosciencesIOModelException::check_exception(
                hole_column && from_column && to_column, nullptr,
                geode::OpenGeodeException::TYPE::data, LOG_PREFIX,
                " The intervals file needs hole id, FROM and TO columns" );
            std::optional< geode::index_t > category_column;
            for( const auto column : geode::Indices{ table.header } )
            {
                if( column != hole_column && column != from_column
                    && column != to_column )
                {
                    category_column = column;
                    break;
                }
            }
            if( !category_column )
            {
                geode::Logger::warning( LOG_PREFIX,
                    " The intervals file has no category column, no "
                    "StratigraphicUnit is created" );
                return;
            }
            for( const auto& row : table.rows )
            {
                auto hole = find_hole( cell( row, hole_column ) );
                const auto from = to_number( row, from_column.value() );
                const auto to = to_number( row, to_column.value() );
                const auto name = cell( row, category_column );
                if( !hole || !from || !to || name.empty() )
                {
                    geode::Logger::warning( LOG_PREFIX,
                        " Interval row of an unknown hole or without numeric "
                        "FROM/TO or category, ignored" );
                    continue;
                }
                hole->get().intervals.push_back(
                    { std::string{ name }, from.value(), to.value() } );
            }
        }

        void read_markers( std::string_view markers_file )
        {
            const auto table = read_table( markers_file );
            const auto hole_column = find_column( table.header, HOLE_ALIASES );
            const auto depth_column =
                find_column( table.header, MARKER_DEPTH_ALIASES );
            const auto name_column =
                find_column( table.header, MARKER_NAME_ALIASES );
            geode::OpenGeodeGeosciencesIOModelException::check_exception(
                hole_column && depth_column && name_column, nullptr,
                geode::OpenGeodeException::TYPE::data, LOG_PREFIX,
                " The markers file needs hole id, MD and horizon columns" );
            for( const auto& row : table.rows )
            {
                auto hole = find_hole( cell( row, hole_column ) );
                const auto depth = to_number( row, depth_column.value() );
                const auto name = cell( row, name_column );
                if( !hole || !depth || name.empty() )
                {
                    geode::Logger::warning( LOG_PREFIX,
                        " Marker row of an unknown hole or without numeric "
                        "MD or horizon, ignored" );
                    continue;
                }
                hole->get().markers.emplace_back(
                    std::string{ name }, depth.value() );
            }
        }

    private:
        std::string filename_;
        std::vector< Hole > holes_;
        absl::flat_hash_map< std::string, geode::index_t > hole_ids_;
    };
} // namespace

namespace geode::internal
{
    std::vector< Well > CSVDrillholesInput::read()
    {
        return DrillholesReader{ filename() }.build_wells();
    }

    auto CSVDrillholesInput::additional_files() const -> AdditionalFiles
    {
        AdditionalFiles files;
        for( const auto suffix :
            { SURVEY_SUFFIX, INTERVALS_SUFFIX, MARKERS_SUFFIX } )
        {
            const auto file = companion( filename(), suffix );
            files.optional_files.emplace_back( file, !file_exists( file ) );
        }
        return files;
    }

    Percentage CSVDrillholesInput::is_loadable() const
    {
        try
        {
            const auto header = read_header( filename() );
            if( find_column( header, HOLE_ALIASES )
                && find_column( header, X_ALIASES )
                && find_column( header, Y_ALIASES )
                && find_column( header, Z_ALIASES ) )
            {
                return Percentage{ 1 };
            }
        }
        catch( const std::exception& )
        {
        }
        return Percentage{ 0 };
    }
} // namespace geode::internal
