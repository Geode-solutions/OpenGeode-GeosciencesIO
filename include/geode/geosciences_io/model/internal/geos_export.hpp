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

#pragma once

#include <array>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <absl/container/flat_hash_map.h>
#include <absl/types/span.h>

#include <geode/basic/uuid.hpp>
#include <geode/basic/variable_attribute.hpp>

#include <geode/geometry/bounding_box.hpp>

#include <geode/mesh/core/surface_mesh.hpp>

#include <geode/model/helpers/convert_to_mesh.hpp>
#include <geode/model/mixin/core/physical_properties.hpp>

#include <geode/geosciences_io/model/common.hpp>
#include <geode/geosciences_io/model/internal/geos_deck_context.hpp>
#include <geode/geosciences_io/model/internal/geos_simulation_checker.hpp>
#include <geode/geosciences_io/model/internal/simulation_export.hpp>
#include <geode/geosciences_io/model/internal/simulation_solid.hpp>

namespace pugi
{
    class xml_node;
} // namespace pugi

namespace geode
{
    FORWARD_DECLARATION_DIMENSION_CLASS( PointSet );
    class ProgressLogger;
    FORWARD_DECLARATION_DIMENSION_CLASS( SolidMesh );
    ALIAS_3D( PointSet );
    ALIAS_3D( SolidMesh );
    FORWARD_DECLARATION_DIMENSION_CLASS( Surface );
    ALIAS_3D( Surface );
    struct ModelToMeshMappings;
    FORWARD_DECLARATION_DIMENSION_CLASS( AABBTree );
    FORWARD_DECLARATION_DIMENSION_CLASS( Point );
    ALIAS_3D( AABBTree );
    ALIAS_3D( Point );
    class AttributeManager;
    class BRep;
    class PhysicalProblem;
    class StructuralModel;
} // namespace geode

namespace geode::internal
{
    class GeosSimulationWriter;
} // namespace geode::internal

namespace geode::internal
{
    /// GEOS cell regions of the model: one per Block for a BRep; for a
    /// StructuralModel, one per StratigraphicUnit (merging its Blocks) and one
    /// per Block of no StratigraphicUnit; then one per BlockCollection
    [[nodiscard]] SimulationRegions geos_simulator_regions( const BRep& model );

    /// GEOS cell regions of the model: one per Block for a BRep; for a
    /// StructuralModel, one per StratigraphicUnit (merging its Blocks) and one
    /// per Block of no StratigraphicUnit; then one per BlockCollection
    [[nodiscard]] SimulationRegions geos_simulator_regions(
        const StructuralModel& model );

    /// Writes the GEOS deck of a problem simulable on a model
    /// (GeosSimulationChecker reports no error)
    template < typename Model >
    class GeosExporterImpl : private SimulationExporterImpl< Model >
    {
        OPENGEODE_DISABLE_COPY_AND_MOVE( GeosExporterImpl );

    public:
        GeosExporterImpl() = delete;
        /// The point sets are kept by reference
        GeosExporterImpl( std::string_view directory,
            const Model& exported_model,
            const PhysicalProblem& problem,
            const GeosExportData& export_data );
        ~GeosExporterImpl();

        /// Creates the directory once the export cannot be refused anymore
        void run();

    private:
        void prepare_export( ProgressLogger& progress );
        void write_files() const;

        [[nodiscard]] index_t nb_solid_regions() const;
        void initialize_surface_cells( index_t first_surface_region_id );

        void compute_well_boxes();
        void write_well_perforations_boxes( pugi::xml_node& root ) const;
        void write_mesh_files( pugi::xml_node& root ) const;
        void write_boundary_conditions( pugi::xml_node& root ) const;
        void write_boundary_functions( pugi::xml_node& root ) const;

        void transfer_physical_properties();
        void transfer_mechanics_properties();
        void transfer_initial_stress();
        VariableAttribute< std::array< double, 6 > >& initial_stress_tensor();
        void compute_grain_bulk_modulus();
        void add_initial_pore_pressure(
            const RegionAssignment& initial_conditions );
        void transfer_boundary_conditions();
        void transfer_mechanics_boundary_conditions();
        void transfer_displacements( const uuid& attribute_id );
        void transfer_tractions( const uuid& attribute_id );

        [[nodiscard]] std::string solid_file() const;
        /// Attributes of the solid cells followed by the Surface ones
        [[nodiscard]] AttributeManager output_cell_attributes() const;
        void write_solid_file( const AttributeManager& cell_attributes ) const;
        void duplicate_imported_fields(
            AttributeManager& cell_attributes ) const;
        void prepare_simulation();

        void add_isothermal_boundary_temperature( double temperature );
        [[nodiscard]] GeosDeckContext build_deck_context() const;
        void write_simulation_sections( pugi::xml_node& problem_node ) const;
        void write_well_perforation_file() const;
        void write_boundary_table_files() const;

    private:
        enum struct BOUNDARY_KIND
        {
            field,
            vector_traction,
            normal_traction
        };

        struct BoundaryCondition
        {
            std::string name;
            std::string field_name;
            std::optional< local_index_t > component;
            std::vector< index_t > region_ids;
            double scale{ 0. };
            std::optional< std::string > function_name;
            BOUNDARY_KIND kind{ BOUNDARY_KIND::field };
            std::string object_path{ "faceManager" };
            std::optional< std::array< double, 3 > > direction;
        };

        /// Scales the Surface values by factor: uniform Surfaces sharing a
        /// value are grouped, the others get a table
        void transfer_boundary_condition( const uuid& attribute_id,
            std::string_view name_prefix,
            const BoundaryCondition& prototype,
            double factor );

        // GEOS TableFunction grid of a Surface, built from its polygon centers
        // so that each polygon is looked up on its own node
        struct BoundaryGrid
        {
            std::array< std::vector< double >, 3 > coordinates;
            std::array< std::string, 3 > files;
            // Surface polygon whose value is stored at each node, in Fortran
            // order
            std::vector< index_t > node_polygons;
        };

        struct BoundaryTable
        {
            std::string function_name;
            uuid surface_id;
            std::string voxel_file;
            std::vector< double > values;
        };

        const BoundaryGrid& boundary_grid( const Surface3D& surface );
        std::string add_boundary_table( const Surface3D& surface,
            absl::Span< const double > values,
            std::string_view name );

    private:
        const GeosExportData& export_data_;
        SimulationRegions region_definitions_;
        std::optional< SimulationSolid > solid_{};

        std::vector< PolygonVertices > surface_cells_{};
        std::vector< index_t > surface_cells_region_{};
        absl::flat_hash_map< uuid, index_t > surface_regions_{};

        std::vector< BoundaryCondition > boundary_conditions_{};
        absl::flat_hash_map< uuid, BoundaryGrid > boundary_grids_{};
        std::vector< BoundaryTable > boundary_tables_{};

        // Perforated cells box of each well, none if outside the model
        std::vector< std::optional< BoundingBox3D > > well_boxes_{};

        std::optional< uuid > porosity_attribute_id_{};
        std::optional< uuid > permeability_attribute_id_{};
        absl::flat_hash_map< PHYSICAL_PROPERTY_NAME, uuid >
            mechanics_attribute_ids_{};
        std::optional< uuid > initial_stress_attribute_id_{};
        std::optional< uuid > grain_bulk_modulus_attribute_id_{};
        GeosDeckContext context_{};
        std::unique_ptr< GeosSimulationWriter > writer_{};
    };
} // namespace geode::internal