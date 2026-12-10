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

#include <geode/geosciences_io/model/internal/curve_well_input.hpp>

#include <fstream>
#include <typeinfo>
#include <vector>

#include <geode/basic/attribute_manager.hpp>
#include <geode/basic/file.hpp>
#include <geode/basic/range.hpp>
#include <geode/basic/string.hpp>

#include <geode/mesh/core/edged_curve.hpp>

#include <geode/model/helpers/convert_to_wire.hpp>
#include <geode/model/representation/core/wire.hpp>

#include <geode/geosciences/explicit/representation/builder/well_builder.hpp>
#include <geode/geosciences/explicit/representation/core/well.hpp>

#include <geode/geosciences_io/mesh/internal/well_dev_common.hpp>
#include <geode/geosciences_io/mesh/internal/well_input.hpp>
#include <geode/geosciences_io/model/internal/petrel_table.hpp>
#include <geode/geosciences_io/model/internal/petrel_well_heads.hpp>
#include <geode/geosciences_io/model/internal/well_units.hpp>

namespace
{
    /*!
     * The abscissa along the Well is the measured depth when the curve has a
     * double "MD" vertex attribute (.dev files) finite and strictly
     * increasing, else the length of the polyline (with a warning if the MD
     * is invalid). The curve vertices are in the order of the trajectory, as
     * the readers create them.
     */
    geode::Wire curve_into_wire( const geode::EdgedCurve3D& curve )
    {
        const auto& manager = curve.vertex_attribute_manager();
        const auto md_ids = manager.attribute_ids_matching_name( "MD" );
        if( md_ids && md_ids->size() == 1
            && manager.attribute_type( md_ids->front() )
                   == typeid( double ).name() )
        {
            const auto md_attribute =
                manager.find_read_only_attribute< double >( md_ids->front() );
            std::vector< double > measured_depths;
            measured_depths.reserve( curve.nb_vertices() );
            for( const auto vertex : geode::Range{ curve.nb_vertices() } )
            {
                measured_depths.push_back( md_attribute->value( vertex ) );
            }
            if( geode::internal::measured_depths_are_abscissas( measured_depths,
                    "[CurveWellInput]", curve.name().value_or( "" ) ) )
            {
                return geode::convert_curve_into_wire( curve,
                    absl::Span< const geode::index_t >{}, measured_depths );
            }
        }
        return geode::convert_curve_into_wire(
            curve, absl::Span< const geode::index_t >{} );
    }

    std::vector< geode::Well > curve_into_wells(
        const geode::EdgedCurve3D& curve )
    {
        geode::Well well{ curve_into_wire( curve ) };
        if( curve.name() )
        {
            geode::WellBuilder{ well }.set_name( curve.name().value() );
        }
        std::vector< geode::Well > wells;
        wells.push_back( std::move( well ) );
        return wells;
    }

    std::vector< geode::Well > read_points_file( std::string_view filename )
    {
        auto curve = geode::EdgedCurve3D::create();
        geode::internal::WellInputImpl reader{ filename, *curve };
        reader.read_file();
        return curve_into_wells( *curve );
    }
} // namespace

namespace geode::internal
{
    std::vector< Well > WellDatWellInput::read()
    {
        return read_points_file( this->filename() );
    }

    Percentage WellDatWellInput::is_loadable() const
    {
        return Percentage{ 1 };
    }

    std::vector< Well > WellDevWellInput::read()
    {
        auto curve = EdgedCurve3D::create();
        read_well_dev( this->filename(), *curve );
        return curve_into_wells( *curve );
    }

    Percentage WellDevWellInput::is_loadable() const
    {
        std::ifstream file{ to_string( this->filename() ) };
        if( goto_keyword_if_it_exists( file, "# WELL TRACE" ) )
        {
            return Percentage{ 1 };
        }
        return Percentage{ 0 };
    }

    std::vector< Well > WellTxtWellInput::read()
    {
        if( is_petrel_table( this->filename() ) )
        {
            OpenGeodeGeosciencesIOModelException::check_exception(
                is_petrel_well_heads( this->filename() ), nullptr,
                OpenGeodeException::TYPE::data,
                "[WellTxtWellInput] Petrel file without well heads (well "
                "tops are applied to loaded Wells with "
                "apply_petrel_well_tops): ",
                this->filename() );
            return read_petrel_well_heads( this->filename() );
        }
        return read_points_file( this->filename() );
    }

    Percentage WellTxtWellInput::is_loadable() const
    {
        if( is_petrel_table( this->filename() ) )
        {
            return Percentage{ is_petrel_well_heads( this->filename() ) ? 1.
                                                                        : 0. };
        }
        return Percentage{ 1 };
    }
} // namespace geode::internal
