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

#include <geode/geosciences_io/model/internal/las_input.hpp>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <optional>
#include <string>
#include <vector>

#include <absl/algorithm/container.h>
#include <absl/container/flat_hash_map.h>
#include <absl/strings/ascii.h>
#include <absl/strings/match.h>
#include <absl/strings/numbers.h>
#include <absl/strings/str_split.h>

#include <geode/basic/logger.hpp>
#include <geode/basic/percentage.hpp>
#include <geode/basic/range.hpp>
#include <geode/basic/string.hpp>

#include <geode/geometry/point.hpp>
#include <geode/geometry/vector.hpp>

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

    constexpr auto LOG_PREFIX = "[LASInput]";
    constexpr auto DEFAULT_NULL = -999.25;
    constexpr auto NO_VALUE = std::numeric_limits< double >::quiet_NaN();

    const Aliases X_ALIASES{ "X", "XCOORD", "EAST" };
    const Aliases Y_ALIASES{ "Y", "YCOORD", "NORTH" };
    const Aliases Z_ALIASES{ "KB", "EKB", "EDF", "EGL", "ELEV", "EREF" };
    const Aliases SURVEY_DEPTH_ALIASES{ "MD", "DEPT", "DEPTH", "MDEPTH" };
    const Aliases AZIMUTH_ALIASES{ "AZIM", "AZI", "AZIMUTH", "AZ" };
    const Aliases INCLINATION_ALIASES{ "DEVI", "INCL", "INCLINATION",
        "DEVIATION" };
    const Aliases TOP_DEPTH_ALIASES{ "TOPT", "TOP", "DEPT", "DEPTH", "MD" };
    const Aliases BASE_DEPTH_ALIASES{ "TOPB", "BASE", "BOTM", "BOTTOM" };
    const Aliases TOP_NAME_ALIASES{ "TOPN", "NAME", "FORMATION", "TOPNAME" };
    const Aliases SURVEY_SECTIONS{ "INCLINOMETRY", "DIRECTIONAL", "SURVEY" };
    const Aliases TOPS_SECTIONS{ "TOPS", "TOP" };

    std::string clean( std::string_view text )
    {
        return std::string{ absl::StripAsciiWhitespace( text ) };
    }

    std::string upper( std::string_view text )
    {
        return absl::AsciiStrToUpper( clean( text ) );
    }

    std::optional< double > to_number( std::string_view text )
    {
        double value{ 0. };
        if( absl::SimpleAtod( absl::StripAsciiWhitespace( text ), &value )
            && std::isfinite( value ) )
        {
            return value;
        }
        return std::nullopt;
    }

    /*!
     * Parameter line "MNEM.UNIT   VALUE : DESCRIPTION".
     */
    struct Entry
    {
        std::string mnemonic;
        std::string value;
        std::string description;
    };

    std::optional< Entry > parse_entry( std::string_view line )
    {
        const auto text = absl::StripAsciiWhitespace( line );
        if( text.empty() || text.front() == '#' || text.front() == '~' )
        {
            return std::nullopt;
        }
        const auto dot = text.find( '.' );
        if( dot == std::string_view::npos )
        {
            return std::nullopt;
        }
        Entry entry;
        entry.mnemonic = upper( text.substr( 0, dot ) );
        const auto rest = text.substr( dot + 1 );
        const auto unit_end = rest.find_first_of( " \t:" );
        if( unit_end == std::string_view::npos )
        {
            return entry;
        }
        const auto after_unit = rest.substr( unit_end );
        const auto colon = after_unit.rfind( ':' );
        entry.value = clean( after_unit.substr( 0, colon ) );
        if( colon != std::string_view::npos )
        {
            entry.description = clean( after_unit.substr( colon + 1 ) );
        }
        return entry;
    }

    struct Section
    {
        enum struct Kind
        {
            version,
            well,
            definition,
            data,
            other
        };

        Kind kind{ Kind::other };
        /// LAS 3 name shared by a definition and its data sections.
        std::string base;
        std::vector< std::string > lines;
    };

    Section make_section( std::string_view title )
    {
        Section section;
        const auto bar = title.find( '|' );
        const auto name = upper( title.substr( 0, bar ) );
        const auto token = name.substr( 0, name.find_first_of( " \t" ) );
        const auto data_position = token.find( "_DATA" );
        if( absl::EndsWith( token, "_DEFINITION" ) )
        {
            section.kind = Section::Kind::definition;
            section.base = token.substr( 0, token.size() - 11 );
        }
        else if( data_position != std::string::npos )
        {
            section.kind = Section::Kind::data;
            section.base = token.substr( 0, data_position );
            if( bar != std::string_view::npos )
            {
                auto definition = upper( title.substr( bar + 1 ) );
                if( absl::EndsWith( definition, "_DEFINITION" ) )
                {
                    definition.resize( definition.size() - 11 );
                }
                section.base = definition;
            }
        }
        else if( !token.empty() )
        {
            switch( token.front() )
            {
                case 'V':
                    section.kind = Section::Kind::version;
                    break;
                case 'W':
                    section.kind = Section::Kind::well;
                    break;
                case 'C':
                    section.kind = Section::Kind::definition;
                    break;
                case 'A':
                    section.kind = Section::Kind::data;
                    break;
                default:
                    break;
            }
        }
        return section;
    }

    std::vector< Section > read_sections( std::istream& file )
    {
        std::vector< Section > sections;
        std::string line;
        while( std::getline( file, line ) )
        {
            const auto text = absl::StripAsciiWhitespace( line );
            if( !text.empty() && text.front() == '~' )
            {
                sections.push_back( make_section( text.substr( 1 ) ) );
            }
            else if( !sections.empty() && !text.empty() && text.front() != '#' )
            {
                sections.back().lines.push_back( std::string{ text } );
            }
        }
        return sections;
    }

    absl::flat_hash_map< std::string, Entry > entries_of(
        const Section& section )
    {
        absl::flat_hash_map< std::string, Entry > entries;
        for( const auto& line : section.lines )
        {
            if( auto entry = parse_entry( line ) )
            {
                entries.emplace( entry->mnemonic, entry.value() );
            }
        }
        return entries;
    }

    using Entries = absl::flat_hash_map< std::string, Entry >;

    const Entry* find_entry( const Entries& entries, const Aliases& aliases )
    {
        for( const auto alias : aliases )
        {
            const auto entry_it = entries.find( alias );
            if( entry_it != entries.end() )
            {
                return &entry_it->second;
            }
        }
        return nullptr;
    }

    std::optional< double > find_number(
        const Entries& entries, const Aliases& aliases )
    {
        for( const auto alias : aliases )
        {
            const auto entry_it = entries.find( alias );
            if( entry_it != entries.end() )
            {
                if( const auto value = to_number( entry_it->second.value ) )
                {
                    return value;
                }
            }
        }
        return std::nullopt;
    }

    /*!
     * Table of a definition section and the cells of its data sections.
     */
    struct Table
    {
        std::vector< Entry > columns;
        std::vector< std::vector< std::string > > rows;

        [[nodiscard]] std::optional< geode::index_t > column(
            const Aliases& aliases ) const
        {
            for( const auto column_id : geode::Indices{ columns } )
            {
                if( absl::c_linear_search(
                        aliases, columns[column_id].mnemonic ) )
                {
                    return column_id;
                }
            }
            return std::nullopt;
        }
    };

    std::vector< std::string > split_cells(
        std::string_view line, std::string_view delimiter )
    {
        std::vector< std::string > cells;
        if( delimiter == "," || delimiter == "\t" )
        {
            for( const auto cell : absl::StrSplit( line, delimiter[0] ) )
            {
                cells.push_back( clean( cell ) );
            }
        }
        else
        {
            for( const auto cell : absl::StrSplit(
                     line, absl::ByAnyChar( " \t" ), absl::SkipEmpty() ) )
            {
                cells.emplace_back( cell );
            }
        }
        return cells;
    }

    void append_rows( const Section& data,
        std::string_view delimiter,
        bool wrapped,
        geode::index_t nb_columns,
        Table& table )
    {
        if( wrapped )
        {
            std::vector< std::string > record;
            for( const auto& line : data.lines )
            {
                for( auto& cell : split_cells( line, delimiter ) )
                {
                    record.push_back( std::move( cell ) );
                    if( record.size() == nb_columns )
                    {
                        table.rows.push_back( std::move( record ) );
                        record.clear();
                    }
                }
            }
            if( !record.empty() )
            {
                geode::Logger::warning(
                    LOG_PREFIX, " Incomplete last record, ignored" );
            }
            return;
        }
        for( const auto& line : data.lines )
        {
            auto cells = split_cells( line, delimiter );
            if( cells.size() == nb_columns )
            {
                table.rows.push_back( std::move( cells ) );
            }
            else
            {
                geode::Logger::warning( LOG_PREFIX, " A data line has ",
                    cells.size(), " values instead of ", nb_columns,
                    ", ignored" );
            }
        }
    }

    struct Header
    {
        std::string name;
        double null_value{ DEFAULT_NULL };
        std::optional< double > start;
        std::optional< double > stop;
        geode::Point3D wellhead;
    };

    struct Top
    {
        std::string name;
        double top;
        std::optional< double > base;
    };

    class LASReader
    {
    public:
        explicit LASReader( std::string_view filename )
            : filename_( filename ),
              sections_( read_file( filename ) ),
              delimiter_( find_delimiter() ),
              wrapped_( find_wrapped() )
        {
            read_header();
            read_log();
            read_survey();
            read_tops();
        }

        geode::Well build() const
        {
            const auto length = well_length();
            geode::OpenGeodeGeosciencesIOModelException::check_exception(
                length > geode::GLOBAL_EPSILON, nullptr,
                geode::OpenGeodeException::TYPE::data, LOG_PREFIX,
                " The Well has no depth extent" );
            const auto depths = sample_depths( length );
            const auto points = geode::internal::desurvey(
                header_.wellhead, stations_, depths );
            auto curve = geode::EdgedCurve3D::create();
            auto curve_builder = geode::EdgedCurveBuilder3D::create( *curve );
            std::vector< double > abscissas;
            for( const auto point_id : geode::Indices{ points } )
            {
                curve_builder->create_point( points[point_id] );
                if( point_id == 0 )
                {
                    abscissas.push_back( 0. );
                    continue;
                }
                curve_builder->create_edge( point_id - 1, point_id );
                abscissas.push_back(
                    abscissas.back()
                    + geode::Vector3D{ points[point_id - 1], points[point_id] }
                        .length() );
            }
            const auto sample_of = [&depths]( double depth ) {
                return static_cast< geode::index_t >( std::distance(
                    depths.begin(), absl::c_lower_bound( depths,
                                        depth - geode::GLOBAL_EPSILON ) ) );
            };
            set_log_values( *curve, sample_of );
            std::vector< std::pair< std::string, double > > markers;
            std::vector< geode::internal::AbscissaInterval > intervals;
            std::vector< double > corner_abscissas;
            for( const auto& top : tops_ )
            {
                const auto start = abscissas[sample_of( top.top )];
                markers.emplace_back( top.name, start );
                add_corner( start, abscissas.back(), corner_abscissas );
                if( top.base
                    && top.base.value() > top.top + geode::GLOBAL_EPSILON )
                {
                    const auto end = abscissas[sample_of( top.base.value() )];
                    intervals.push_back( { top.name, start, end } );
                    add_corner( end, abscissas.back(), corner_abscissas );
                }
            }
            geode::Well well{ geode::convert_curve_into_wire(
                *curve, corner_abscissas ) };
            geode::WellBuilder builder{ well };
            builder.set_name( header_.name );
            geode::internal::add_horizons( well, builder, markers );
            geode::internal::add_stratigraphic_units(
                well, builder, intervals );
            return well;
        }

    private:
        static std::vector< Section > read_file( std::string_view filename )
        {
            std::ifstream file{ geode::to_string( filename ) };
            geode::OpenGeodeGeosciencesIOModelException::check_exception(
                file.good(), nullptr, geode::OpenGeodeException::TYPE::data,
                LOG_PREFIX, " Error while opening file: ", filename );
            return read_sections( file );
        }

        [[nodiscard]] Entries section_entries( Section::Kind kind ) const
        {
            for( const auto& section : sections_ )
            {
                if( section.kind == kind )
                {
                    return entries_of( section );
                }
            }
            return {};
        }

        [[nodiscard]] std::string find_delimiter() const
        {
            const auto version = section_entries( Section::Kind::version );
            const auto entry_it = version.find( "DLM" );
            if( entry_it != version.end() )
            {
                const auto value = upper( entry_it->second.value );
                if( value == "COMMA" )
                {
                    return ",";
                }
                if( value == "TAB" )
                {
                    return "\t";
                }
            }
            return " ";
        }

        [[nodiscard]] bool find_wrapped() const
        {
            const auto version = section_entries( Section::Kind::version );
            const auto entry_it = version.find( "WRAP" );
            return entry_it != version.end()
                   && absl::StartsWith( upper( entry_it->second.value ), "Y" );
        }

        void read_header()
        {
            const auto well = section_entries( Section::Kind::well );
            if( const auto* name = find_entry( well, { "WELL" } );
                name && !name->value.empty() )
            {
                header_.name = name->value;
            }
            else
            {
                header_.name =
                    std::filesystem::path{ geode::to_string( filename_ ) }
                        .stem()
                        .string();
            }
            if( const auto null_value = find_number( well, { "NULL" } ) )
            {
                header_.null_value = null_value.value();
            }
            header_.start = find_number( well, { "STRT" } );
            header_.stop = find_number( well, { "STOP" } );
            const auto east = find_number( well, X_ALIASES );
            const auto north = find_number( well, Y_ALIASES );
            if( !east || !north )
            {
                geode::Logger::warning( LOG_PREFIX,
                    " No numeric X and Y in the well section, the wellhead "
                    "is at (0, 0)",
                    well.contains( "LATI" ) || well.contains( "LONG" )
                        ? " (geographic coordinates are not projected)"
                        : "" );
            }
            header_.wellhead =
                geode::Point3D{ { east.value_or( 0. ), north.value_or( 0. ),
                    find_number( well, Z_ALIASES ).value_or( 0. ) } };
        }

        [[nodiscard]] std::optional< Table > read_table(
            const Aliases& bases, bool is_log ) const
        {
            for( const auto& definition : sections_ )
            {
                if( definition.kind != Section::Kind::definition
                    || !( bases.empty()
                          || absl::c_linear_search( bases, definition.base ) ) )
                {
                    continue;
                }
                Table table;
                for( const auto& line : definition.lines )
                {
                    if( auto entry = parse_entry( line ) )
                    {
                        table.columns.push_back( std::move( entry.value() ) );
                    }
                }
                if( table.columns.empty() )
                {
                    continue;
                }
                for( const auto& data : sections_ )
                {
                    if( data.kind == Section::Kind::data
                        && data.base == definition.base )
                    {
                        append_rows( data, delimiter_, is_log && wrapped_,
                            static_cast< geode::index_t >(
                                table.columns.size() ),
                            table );
                    }
                }
                return table;
            }
            return std::nullopt;
        }

        static bool is_log_section( std::string_view base )
        {
            return base.empty() || absl::StartsWith( base, "LOG" );
        }

        void read_log()
        {
            for( const auto& section : sections_ )
            {
                if( section.kind == Section::Kind::definition
                    && is_log_section( section.base ) )
                {
                    log_ = read_table( { section.base }, true );
                    break;
                }
            }
            if( !log_ )
            {
                geode::Logger::warning( LOG_PREFIX, " No curve section" );
                return;
            }
            log_depths_.reserve( log_->rows.size() );
            for( const auto& row : log_->rows )
            {
                const auto depth = to_number( row.front() );
                if( !depth || depth.value() < -geode::GLOBAL_EPSILON )
                {
                    geode::Logger::warning( LOG_PREFIX,
                        " A record without valid depth or above the "
                        "wellhead, ignored" );
                    log_depths_.push_back( std::nullopt );
                    continue;
                }
                log_depths_.push_back( std::max( depth.value(), 0. ) );
            }
        }

        void read_survey()
        {
            const auto survey = read_table( SURVEY_SECTIONS, false );
            if( !survey )
            {
                return;
            }
            const auto depth_column = survey->column( SURVEY_DEPTH_ALIASES );
            const auto azimuth_column = survey->column( AZIMUTH_ALIASES );
            const auto inclination_column =
                survey->column( INCLINATION_ALIASES );
            if( !depth_column || !azimuth_column || !inclination_column )
            {
                geode::Logger::warning( LOG_PREFIX,
                    " The survey section needs depth, azimuth and deviation "
                    "columns, the Well is vertical" );
                return;
            }
            for( const auto& row : survey->rows )
            {
                const auto depth = to_number( row[depth_column.value()] );
                const auto azimuth = to_number( row[azimuth_column.value()] );
                const auto inclination =
                    to_number( row[inclination_column.value()] );
                if( depth && azimuth && inclination )
                {
                    stations_.push_back( { depth.value(), inclination.value(),
                        azimuth.value() } );
                }
            }
            absl::c_stable_sort(
                stations_, []( const auto& station0, const auto& station1 ) {
                    return station0.depth < station1.depth;
                } );
        }

        void read_tops()
        {
            const auto table = read_table( TOPS_SECTIONS, false );
            if( !table )
            {
                return;
            }
            const auto top_column = table->column( TOP_DEPTH_ALIASES );
            const auto base_column = table->column( BASE_DEPTH_ALIASES );
            const auto name_column = table->column( TOP_NAME_ALIASES );
            if( !top_column || !name_column )
            {
                geode::Logger::warning( LOG_PREFIX,
                    " The tops section needs top depth and name columns, "
                    "ignored" );
                return;
            }
            for( const auto& row : table->rows )
            {
                const auto top = to_number( row[top_column.value()] );
                if( row[name_column.value()].empty() || !top
                    || top.value() < -geode::GLOBAL_EPSILON )
                {
                    geode::Logger::warning( LOG_PREFIX,
                        " A top without name or valid depth, ignored" );
                    continue;
                }
                std::optional< double > base;
                if( base_column )
                {
                    base = to_number( row[base_column.value()] );
                }
                tops_.push_back( { row[name_column.value()],
                    std::max( top.value(), 0. ), base } );
            }
        }

        [[nodiscard]] double well_length() const
        {
            auto length = std::max(
                header_.start.value_or( 0. ), header_.stop.value_or( 0. ) );
            for( const auto& depth : log_depths_ )
            {
                length = std::max( length, depth.value_or( 0. ) );
            }
            for( const auto& station : stations_ )
            {
                length = std::max( length, station.depth );
            }
            for( const auto& top : tops_ )
            {
                length = std::max( length, top.top );
                length = std::max( length, top.base.value_or( 0. ) );
            }
            return length;
        }

        [[nodiscard]] std::vector< double > sample_depths( double length ) const
        {
            std::vector< double > depths{ 0., length };
            for( const auto& depth : log_depths_ )
            {
                if( depth )
                {
                    depths.push_back( depth.value() );
                }
            }
            for( const auto& station : stations_ )
            {
                depths.push_back( station.depth );
            }
            for( const auto& top : tops_ )
            {
                depths.push_back( top.top );
                if( top.base )
                {
                    depths.push_back( top.base.value() );
                }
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

        static void add_corner( double abscissa,
            double length,
            std::vector< double >& corner_abscissas )
        {
            if( abscissa > geode::GLOBAL_EPSILON
                && abscissa < length - geode::GLOBAL_EPSILON
                && absl::c_none_of(
                    corner_abscissas,
                    [abscissa]( double other ) {
                        return std::fabs( abscissa - other )
                               <= geode::GLOBAL_EPSILON;
                    } ) )
            {
                corner_abscissas.push_back( abscissa );
            }
        }

        [[nodiscard]] bool is_text_curve( geode::index_t column_id ) const
        {
            if( log_->columns[column_id].description.find( "{S}" )
                != std::string::npos )
            {
                return true;
            }
            return absl::c_any_of( log_->rows, [column_id]( const auto& row ) {
                return !row[column_id].empty() && !to_number( row[column_id] );
            } );
        }

        template < typename SampleOf >
        void set_log_values(
            geode::EdgedCurve3D& curve, const SampleOf& sample_of ) const
        {
            if( !log_ )
            {
                return;
            }
            for( const auto column_id :
                geode::Range{ 1, log_->columns.size() } )
            {
                const auto& name = log_->columns[column_id].mnemonic;
                if( is_text_curve( column_id ) )
                {
                    geode::Logger::warning( LOG_PREFIX, " The curve ", name,
                        " has text values, skipped" );
                    continue;
                }
                const auto attribute =
                    geode::internal::create_log_attribute( curve, name );
                for( const auto row_id : geode::Indices{ log_->rows } )
                {
                    if( !log_depths_[row_id] )
                    {
                        continue;
                    }
                    const auto value =
                        to_number( log_->rows[row_id][column_id] );
                    attribute->set_value(
                        sample_of( log_depths_[row_id].value() ),
                        value
                                && std::fabs(
                                       value.value() - header_.null_value )
                                       > geode::GLOBAL_EPSILON
                            ? value.value()
                            : NO_VALUE );
                }
            }
        }

    private:
        std::string filename_;
        std::vector< Section > sections_;
        std::string delimiter_;
        bool wrapped_;
        Header header_;
        std::optional< Table > log_;
        std::vector< std::optional< double > > log_depths_;
        std::vector< geode::internal::SurveyStation > stations_;
        std::vector< Top > tops_;
    };
} // namespace

namespace geode::internal
{
    std::vector< Well > LASInput::read()
    {
        std::vector< Well > wells;
        wells.push_back( LASReader{ filename() }.build() );
        return wells;
    }

    Percentage LASInput::is_loadable() const
    {
        try
        {
            std::ifstream file{ to_string( filename() ) };
            std::string line;
            while( std::getline( file, line ) )
            {
                const auto text = absl::StripAsciiWhitespace( line );
                if( text.empty() || text.front() == '#' )
                {
                    continue;
                }
                if( text.front() != '~' )
                {
                    break;
                }
                if( make_section( text.substr( 1 ) ).kind
                    != Section::Kind::version )
                {
                    break;
                }
                while( std::getline( file, line ) )
                {
                    if( const auto entry = parse_entry( line );
                        entry && entry->mnemonic == "VERS" )
                    {
                        return Percentage{ absl::StartsWith( entry->value, "2" )
                                                   || absl::StartsWith(
                                                       entry->value, "3" )
                                               ? 1.
                                               : 0. };
                    }
                }
                break;
            }
        }
        catch( ... )
        {
        }
        return Percentage{ 0 };
    }
} // namespace geode::internal
