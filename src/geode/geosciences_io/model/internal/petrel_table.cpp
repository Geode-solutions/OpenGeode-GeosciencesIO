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

#include <geode/geosciences_io/model/internal/petrel_table.hpp>

#include <algorithm>
#include <cmath>
#include <fstream>

#include <absl/strings/ascii.h>
#include <absl/strings/numbers.h>
#include <absl/strings/str_split.h>

#include <geode/basic/file.hpp>
#include <geode/basic/range.hpp>
#include <geode/basic/string.hpp>

namespace
{
    constexpr auto TABLE_LOG_PREFIX = "[PetrelTable]";
    constexpr double PETREL_NULL = -999;

    std::string normalized_line( const std::string& line )
    {
        return absl::AsciiStrToLower( absl::StripAsciiWhitespace( line ) );
    }

    bool is_data_line( const std::string& line )
    {
        const auto trimmed = absl::StripAsciiWhitespace( line );
        return !trimmed.empty() && trimmed.front() != '#';
    }

    std::vector< std::string > split_values( const std::string& line )
    {
        std::vector< std::string > values;
        std::string current;
        bool in_quotes{ false };
        bool has_value{ false };
        for( const auto character : line )
        {
            if( character == '"' )
            {
                in_quotes = !in_quotes;
                has_value = true;
            }
            else if( !in_quotes && absl::ascii_isspace( character ) )
            {
                if( has_value )
                {
                    values.push_back( current );
                    current.clear();
                    has_value = false;
                }
            }
            else
            {
                current.push_back( character );
                has_value = true;
            }
        }
        if( has_value )
        {
            values.push_back( current );
        }
        return values;
    }

    std::vector< std::string > words_of( const std::string& column )
    {
        std::vector< std::string > words;
        std::string current;
        for( const auto character : absl::AsciiStrToLower( column ) )
        {
            if( absl::ascii_isalnum( character ) )
            {
                current.push_back( character );
            }
            else if( !current.empty() )
            {
                words.push_back( current );
                current.clear();
            }
        }
        if( !current.empty() )
        {
            words.push_back( current );
        }
        return words;
    }
} // namespace

namespace geode::internal
{
    std::optional< index_t > PetrelTable::find_column(
        const std::vector< std::string_view >& words ) const
    {
        for( const auto column_id : Indices{ columns } )
        {
            const auto column_words = words_of( columns[column_id] );
            for( const auto& word : words )
            {
                if( std::find( column_words.begin(), column_words.end(), word )
                    != column_words.end() )
                {
                    return column_id;
                }
            }
        }
        return std::nullopt;
    }

    std::optional< index_t > PetrelTable::find_well_column() const
    {
        for( const auto column_id : Indices{ columns } )
        {
            const auto name = normalized_line( columns[column_id] );
            if( name == "well" || name == "well name" || name == "well_name" )
            {
                return column_id;
            }
        }
        return std::nullopt;
    }

    bool is_petrel_table( std::string_view filename )
    {
        std::ifstream file{ to_string( filename ) };
        std::string line;
        while( std::getline( file, line ) )
        {
            if( normalized_line( line ) == "begin header" )
            {
                return true;
            }
        }
        return false;
    }

    PetrelTable read_petrel_table( std::string_view filename )
    {
        std::ifstream file{ to_string( filename ) };
        OpenGeodeGeosciencesIOModelException::check_exception( file.good(),
            nullptr, OpenGeodeException::TYPE::data, TABLE_LOG_PREFIX,
            " Error while opening file: ", filename );
        PetrelTable table;
        std::string line;
        bool in_header{ false };
        bool header_done{ false };
        while( std::getline( file, line ) )
        {
            if( !header_done )
            {
                const auto keyword = normalized_line( line );
                if( keyword == "begin header" )
                {
                    in_header = true;
                }
                else if( keyword == "end header" )
                {
                    in_header = false;
                    header_done = true;
                }
                else if( in_header && is_data_line( line ) )
                {
                    table.columns.emplace_back(
                        absl::StripAsciiWhitespace( line ) );
                }
                continue;
            }
            if( !is_data_line( line ) )
            {
                continue;
            }
            auto values = split_values( line );
            OpenGeodeGeosciencesIOModelException::check_exception(
                values.size() == table.columns.size(), nullptr,
                OpenGeodeException::TYPE::data, TABLE_LOG_PREFIX, " Expected ",
                table.columns.size(), " values per row in ", filename,
                " but found ", values.size(), " in: ", line );
            table.rows.push_back( std::move( values ) );
        }
        OpenGeodeGeosciencesIOModelException::check_exception( header_done,
            nullptr, OpenGeodeException::TYPE::data, TABLE_LOG_PREFIX,
            " No BEGIN HEADER ... END HEADER block in ", filename );
        return table;
    }

    std::optional< double > petrel_number( std::string_view value )
    {
        double number;
        if( !absl::SimpleAtod( value, &number ) || !std::isfinite( number )
            || std::fabs( number - PETREL_NULL ) < GLOBAL_EPSILON )
        {
            return std::nullopt;
        }
        return number;
    }
} // namespace geode::internal
