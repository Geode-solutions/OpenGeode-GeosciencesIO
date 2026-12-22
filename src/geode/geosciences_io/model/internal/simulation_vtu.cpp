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

#include <geode/geosciences_io/model/internal/simulation_vtu.hpp>

#include <string_view>

#include <pugixml.hpp>

#include <absl/algorithm/container.h>

#include <geode/basic/attribute_manager.hpp>

#include <geode/mesh/core/hybrid_solid.hpp>
#include <geode/mesh/core/polyhedral_solid.hpp>
#include <geode/mesh/core/tetrahedral_solid.hpp>

#include <geode/io/mesh/detail/vtu_solid_output_impl.hpp>

namespace
{
    // Same content, declared as one UInt8 per character (each string is ended
    // by a 0)
    void store_strings_as_bytes( pugi::xml_node field_data )
    {
        for( auto array : field_data.children() )
        {
            if( std::string_view{ array.attribute( "type" ).value() }
                != "String" )
            {
                continue;
            }
            const std::string_view content{ array.child_value() };
            const auto nb_bytes =
                content.empty() ? 0 : absl::c_count( content, ' ' ) + 1;
            array.set_name( "DataArray" );
            array.attribute( "type" ).set_value( "UInt8" );
            array.attribute( "NumberOfTuples" )
                .set_value( static_cast< unsigned long long >( nb_bytes ) );
        }
    }

    // Writes the solid polyhedra followed by the extra polygons in a single
    // UnstructuredGrid, all the cells sharing the solid vertices
    template < typename SolidOutputImpl >
    class SimulationVTUOutputImpl : public SolidOutputImpl
    {
    public:
        template < typename Solid >
        SimulationVTUOutputImpl( std::string_view filename,
            const Solid& solid,
            absl::Span< const geode::PolygonVertices > extra_polygons,
            const geode::AttributeManager& cell_attributes,
            geode::internal::VTU_FIELD_DATA_STRINGS field_data_strings )
            : SolidOutputImpl{ filename, solid },
              extra_polygons_{ extra_polygons },
              cell_attributes_( cell_attributes ),
              field_data_strings_{ field_data_strings }
        {
        }

    private:
        [[nodiscard]] geode::index_t nb_additional_polygons() const override
        {
            return extra_polygons_.size();
        }

        [[nodiscard]] absl::Span< const geode::index_t >
            additional_polygon_vertices(
                geode::index_t polygon_id ) const override
        {
            return extra_polygons_[polygon_id];
        }

        [[nodiscard]] const geode::AttributeManager&
            cell_attribute_manager() const override
        {
            return cell_attributes_;
        }

        // Called once the FieldData is written, before the piece content
        void append_number_elements( pugi::xml_node& piece ) override
        {
            piece.append_attribute( "NumberOfCells" )
                .set_value(
                    this->mesh().nb_polyhedra() + nb_additional_polygons() );
            if( field_data_strings_
                == geode::internal::VTU_FIELD_DATA_STRINGS::bytes )
            {
                store_strings_as_bytes( piece.parent().child( "FieldData" ) );
            }
        }

        absl::Span< const geode::PolygonVertices > extra_polygons_;
        const geode::AttributeManager& cell_attributes_;
        geode::internal::VTU_FIELD_DATA_STRINGS field_data_strings_;
    };

    template < typename SolidOutputImpl, typename Solid >
    void save_vtu( std::string_view filename,
        const Solid& solid,
        absl::Span< const geode::PolygonVertices > extra_polygons,
        const geode::AttributeManager& cell_attributes,
        geode::internal::VTU_FIELD_DATA_STRINGS field_data_strings )
    {
        SimulationVTUOutputImpl< SolidOutputImpl > writer{ filename, solid,
            extra_polygons, cell_attributes, field_data_strings };
        writer.write_file();
    }
} // namespace

namespace geode::internal
{
    bool save_simulation_vtu( std::string_view filename,
        const SolidMesh3D& solid,
        absl::Span< const PolygonVertices > extra_polygons,
        const AttributeManager& cell_attributes,
        VTU_FIELD_DATA_STRINGS field_data_strings )
    {
        if( const auto* tetra =
                dynamic_cast< const TetrahedralSolid3D* >( &solid ) )
        {
            save_vtu< detail::VTUTetrahedralOutputImpl >( filename, *tetra,
                extra_polygons, cell_attributes, field_data_strings );
            return true;
        }
        if( const auto* hybrid =
                dynamic_cast< const HybridSolid3D* >( &solid ) )
        {
            save_vtu< detail::VTUHybridOutputImpl >( filename, *hybrid,
                extra_polygons, cell_attributes, field_data_strings );
            return true;
        }
        if( const auto* poly =
                dynamic_cast< const PolyhedralSolid3D* >( &solid ) )
        {
            save_vtu< detail::VTUPolyhedralOutputImpl >( filename, *poly,
                extra_polygons, cell_attributes, field_data_strings );
            return true;
        }
        return false;
    }
} // namespace geode::internal
