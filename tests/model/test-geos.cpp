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

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <geode/basic/attribute_manager.hpp>
#include <geode/basic/constant_attribute.hpp>
#include <geode/basic/logger.hpp>
#include <geode/basic/range.hpp>
#include <geode/basic/variable_attribute.hpp>
#include <geode/tests_config.hpp>

#include <pugixml.hpp>

#include <absl/algorithm/container.h>
#include <absl/strings/match.h>
#include <absl/strings/str_cat.h>
#include <absl/types/span.h>

#include <geode/geosciences/simulation/builder/physical_problem_builder.hpp>
#include <geode/geosciences/simulation/core/flow_model.hpp>
#include <geode/geosciences/simulation/core/fluid.hpp>
#include <geode/geosciences/simulation/core/heat_source.hpp>
#include <geode/geosciences/simulation/core/initial_condition.hpp>
#include <geode/geosciences/simulation/core/material.hpp>
#include <geode/geosciences/simulation/core/physical_problem.hpp>
#include <geode/geosciences/simulation/core/saturation_functions.hpp>
#include <geode/geosciences/simulation/core/schedule.hpp>
#include <geode/geosciences/simulation/core/solid_mechanics.hpp>
#include <geode/geosciences/simulation/core/source_term.hpp>
#include <geode/geosciences/simulation/helpers/simulation_checker.hpp>

#include <geode/geosciences/explicit/mixin/core/stratigraphic_unit.hpp>
#include <geode/geosciences/explicit/representation/builder/structural_model_builder.hpp>
#include <geode/geosciences/explicit/representation/core/structural_model.hpp>

#include <geode/geosciences_io/model/helpers/geos_simulator.hpp>

#include "../progress_operation_recorder.hpp"

#include <absl/strings/str_split.h>
#include <geode/geometry/bounding_box.hpp>
#include <geode/geometry/point.hpp>
#include <geode/geometry/vector.hpp>
#include <geode/io/mesh/common.hpp>
#include <geode/io/model/common.hpp>
#include <geode/mesh/builder/hybrid_solid_builder.hpp>
#include <geode/mesh/builder/point_set_builder.hpp>
#include <geode/mesh/builder/polygonal_surface_builder.hpp>
#include <geode/mesh/builder/regular_grid_solid_builder.hpp>
#include <geode/mesh/builder/tetrahedral_solid_builder.hpp>
#include <geode/mesh/builder/triangulated_surface_builder.hpp>
#include <geode/mesh/core/geode/geode_hybrid_solid.hpp>
#include <geode/mesh/core/geode/geode_polygonal_surface.hpp>
#include <geode/mesh/core/geode/geode_regular_grid_solid.hpp>
#include <geode/mesh/core/geode/geode_tetrahedral_solid.hpp>
#include <geode/mesh/core/geode/geode_triangulated_surface.hpp>
#include <geode/mesh/core/point_set.hpp>
#include <geode/mesh/core/polygonal_surface.hpp>
#include <geode/mesh/core/tetrahedral_solid.hpp>
#include <geode/mesh/io/tetrahedral_solid_input.hpp>

#include <geode/mesh/core/geode/geode_point_set.hpp>
#include <geode/mesh/core/hybrid_solid.hpp>

#include <geode/mesh/core/surface_mesh.hpp>

#include <geode/model/mixin/core/block.hpp>
#include <geode/model/mixin/core/physical_properties.hpp>
#include <geode/model/mixin/core/surface.hpp>
#include <geode/model/representation/builder/brep_builder.hpp>
#include <geode/model/representation/core/brep.hpp>
#include <geode/model/representation/io/brep_input.hpp>

std::string read_file( const std::string& filename );

// Surfaces lying on the minimum or maximum face of the model box along axis
std::vector< geode::uuid > boundary_surfaces(
    const geode::BRep& model, geode::local_index_t axis, bool is_max )
{
    static constexpr double TOLERANCE{ 1e-3 };
    const auto model_box = model.bounding_box();
    const auto side =
        is_max ? model_box.max().value( axis ) : model_box.min().value( axis );
    std::vector< geode::uuid > surfaces;
    for( const auto& surface : model.surfaces() )
    {
        const auto box = surface.mesh().bounding_box();
        if( std::fabs( box.min().value( axis ) - side ) < TOLERANCE
            && std::fabs( box.max().value( axis ) - side ) < TOLERANCE )
        {
            surfaces.push_back( surface.id() );
        }
    }
    return surfaces;
}

std::vector< geode::uuid > east_surfaces( const geode::BRep& model )
{
    return boundary_surfaces( model, 0, true );
}

template < template < typename > class Attribute, typename T >
void add_boundary_condition( geode::BRep& model,
    absl::Span< const geode::uuid > surfaces,
    geode::PHYSICAL_PROPERTY_NAME property,
    std::string_view name,
    const geode::uuid& attribute_id,
    T value )
{
    geode::AttributeValues< T > values;
    values.default_value = value;
    for( const auto& surface_id : surfaces )
    {
        model.surface( surface_id )
            .mesh()
            .polygon_attribute_manager()
            .create_attribute< Attribute, T >( name, attribute_id, values, {} );
    }
    geode::BRepBuilder{ model }.set_physical_property(
        property, geode::Surface3D::component_type_static(), attribute_id );
}

template < template < typename > class Attribute, typename T >
geode::uuid add_boundary_condition( geode::BRep& model,
    absl::Span< const geode::uuid > surfaces,
    geode::PHYSICAL_PROPERTY_NAME property,
    std::string_view name,
    T value )
{
    const geode::uuid attribute_id;
    add_boundary_condition< Attribute >(
        model, surfaces, property, name, attribute_id, std::move( value ) );
    return attribute_id;
}

template < template < typename > class Attribute = geode::VariableAttribute,
    typename T >
void add_block_property( geode::BRep& model,
    geode::PHYSICAL_PROPERTY_NAME property,
    std::string_view name,
    T value )
{
    const geode::uuid attribute_id;
    geode::AttributeValues< T > values;
    values.default_value = value;
    for( const auto& block : model.blocks() )
    {
        block.mesh()
            .polyhedron_attribute_manager()
            .create_attribute< Attribute, T >( name, attribute_id, values, {} );
    }
    geode::BRepBuilder{ model }.set_physical_property(
        property, geode::Block3D::component_type_static(), attribute_id );
}

geode::PhysicalProblem single_phase_problem()
{
    geode::PhysicalProblem problem;
    geode::PhysicalProblemBuilder builder{ problem };
    auto flow = std::make_shared< geode::SinglePhaseFlow >();
    flow->set_fluid( std::make_shared< geode::SinglePhaseFluid >(
        std::vector< geode::PHASE >{ geode::PHASE::water },
        std::vector< geode::FluidComponent >{ { "water", 0.018 } }, 1000., 1e-3,
        4.5e-10, 0., 1e5 ) );
    builder.set_flow( flow );
    geode::Material rock;
    rock.name = "rock";
    rock.pore_compressibility = 1e-9;
    rock.reference_pressure = 1e7;
    rock.porosity = 0.2;
    rock.permeability = std::array< double, 3 >{ 1e-13, 1e-13, 1e-14 };
    builder.add_material( rock );
    builder.add_initial_condition(
        std::make_shared< geode::UniformInitialCondition >(
            std::vector< geode::uuid >{}, 1e7 ) );
    builder.set_schedule( { 0., 1e5, 1e3, 1e4 } );
    geode::OutputSettings output;
    output.frequency = 5e4;
    builder.set_output( output );
    return problem;
}

// Single-phase problem whose porosity and permeability are read on the Blocks
geode::PhysicalProblem block_properties_problem(
    bool porosity, bool permeability )
{
    auto problem = single_phase_problem();
    const auto& [material_id, material] = *problem.materials().begin();
    auto rock = material;
    if( porosity )
    {
        rock.porosity.reset();
    }
    if( permeability )
    {
        rock.permeability.reset();
    }
    geode::PhysicalProblemBuilder{ problem }.set_material( material_id, rock );
    return problem;
}

std::string read_file( const std::string& filename )
{
    std::ifstream file{ filename };
    geode::OpenGeodeGeosciencesIOModelException::test(
        file.good(), "[Test] Cannot open file ", filename );
    std::stringstream content;
    content << file.rdbuf();
    return content.str();
}

std::vector< double > read_table_values( const std::string& filename )
{
    std::istringstream content{ read_file( filename ) };
    std::vector< double > values;
    double value{ 0. };
    while( content >> value )
    {
        values.push_back( value );
    }
    return values;
}

geode::index_t count_occurrences(
    std::string_view content, std::string_view pattern )
{
    geode::index_t nb_occurrences{ 0 };
    for( auto position = content.find( pattern );
        position != std::string_view::npos;
        position = content.find( pattern, position + pattern.size() ) )
    {
        nb_occurrences++;
    }
    return nb_occurrences;
}

constexpr std::array< std::string_view, 3 > AXIS_NAMES{ "x", "y", "z" };
constexpr double PRESSURE_TOLERANCE{ 1e-3 };

// Mimics GEOS TableFunction nearest lookup along one axis, clamped outside
// the table bounds, ties going to the lower node. See
// https://github.com/GEOS-DEV/GEOS/blob/develop/src/coreComponents/functions/TableFunction.hpp
std::size_t nearest_index(
    absl::Span< const double > coordinates, double input )
{
    if( input <= coordinates.front() )
    {
        return 0;
    }
    if( input >= coordinates.back() )
    {
        return coordinates.size() - 1;
    }
    const auto upper = static_cast< std::size_t >(
        std::lower_bound( coordinates.begin(), coordinates.end(), input )
        - coordinates.begin() );
    if( input - coordinates[upper - 1] <= coordinates[upper] - input )
    {
        return upper - 1;
    }
    return upper;
}

// Mimics GEOS TableFunction nearest interpolation, values in Fortran order.
// The picasso Surfaces are triangulated, so GEOS face centers are the polygon
// barycenters.
double table_value( const std::array< std::vector< double >, 3 >& coordinates,
    absl::Span< const double > values,
    const geode::Point3D& point )
{
    const auto nb_x = coordinates[0].size();
    const auto nb_xy = nb_x * coordinates[1].size();
    return values[nearest_index( coordinates[0], point.value( 0 ) )
                  + nearest_index( coordinates[1], point.value( 1 ) ) * nb_x
                  + nearest_index( coordinates[2], point.value( 2 ) ) * nb_xy];
}

void test_uniform_variable_boundary_condition()
{
    const auto model_filename =
        absl::StrCat( geode::DATA_PATH, "picasso.og_brep" );
    auto model =
        geode::load_one( geode::load_brep( model_filename ), model_filename );
    const auto surfaces = east_surfaces( model );
    add_boundary_condition< geode::VariableAttribute >( model, surfaces,
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, "pressure", 1e7 );
    geode::test::check_export_progress( "Exporting GEOS simulation", [&] {
        geode::BRepGeosSimulator{}.write_inputs(
            model, single_phase_problem(), "picasso_uniform" );
    } );
    const auto xml =
        read_file( "picasso_uniform/picasso_uniform_simulation.xml" );
    geode::OpenGeodeGeosciencesIOModelException::test(
        count_occurrences( xml, "<TableFunction" ) == 0
            && count_occurrences( xml, "objectPath=\"faceManager\"" ) == 1,
        "[Test] Uniform VariableAttribute should be exported as a single "
        "scaled boundary condition" );
}

std::pair< double, double > set_depth_pressures( geode::BRep& model,
    absl::Span< const geode::uuid > surfaces,
    const geode::uuid& attribute_id )
{
    static constexpr double TOP_PRESSURE{ 1e7 };
    static constexpr double PRESSURE_GRADIENT{ 1e4 };
    const auto top_z = model.bounding_box().max().value( 2 );
    double min_pressure{ std::numeric_limits< double >::max() };
    double max_pressure{ std::numeric_limits< double >::lowest() };
    for( const auto& surface_id : surfaces )
    {
        const auto& mesh = model.surface( surface_id ).mesh();
        auto attribute =
            mesh.polygon_attribute_manager()
                .find_attribute< geode::VariableAttribute, double >(
                    attribute_id );
        for( const auto polygon_id : geode::Range{ mesh.nb_polygons() } )
        {
            const auto depth =
                top_z - mesh.polygon_barycenter( polygon_id ).value( 2 );
            const auto pressure = TOP_PRESSURE + PRESSURE_GRADIENT * depth;
            attribute->set_value( polygon_id, pressure );
            min_pressure = std::min( min_pressure, pressure );
            max_pressure = std::max( max_pressure, pressure );
        }
    }
    return { min_pressure, max_pressure };
}

void check_surface_pressure_table( const geode::Surface3D& surface,
    geode::index_t region_id,
    const geode::uuid& attribute_id,
    std::pair< double, double > pressure_range )
{
    const auto table_prefix =
        absl::StrCat( "picasso_variable/boundary_tables/surface", region_id );
    std::array< std::vector< double >, 3 > coordinates;
    std::size_t nb_grid_nodes{ 1 };
    for( const auto axis : geode::LRange{ 3 } )
    {
        coordinates[axis] = read_table_values(
            absl::StrCat( table_prefix, "_", AXIS_NAMES[axis], "lin.geos" ) );
        nb_grid_nodes *= coordinates[axis].size();
    }
    const auto values = read_table_values(
        absl::StrCat( "picasso_variable/boundary_tables/boundaryPressure_"
                      "surface",
            region_id, ".geos" ) );
    geode::OpenGeodeGeosciencesIOModelException::test(
        values.size() == nb_grid_nodes,
        "[Test] Wrong number of table values for Surface region ", region_id );
    const auto [min_pressure, max_pressure] = pressure_range;
    for( const auto value : values )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            value >= min_pressure - PRESSURE_TOLERANCE
                && value <= max_pressure + PRESSURE_TOLERANCE,
            "[Test] Table value ", value, " is out of the Surface range" );
    }
    const auto& mesh = surface.mesh();
    const auto attribute =
        mesh.polygon_attribute_manager().find_read_only_attribute< double >(
            attribute_id );
    for( const auto polygon_id : geode::Range{ mesh.nb_polygons() } )
    {
        const auto table_pressure = table_value(
            coordinates, values, mesh.polygon_barycenter( polygon_id ) );
        geode::OpenGeodeGeosciencesIOModelException::test(
            table_pressure == attribute->value( polygon_id ),
            "[Test] Boundary pressure table of Surface region ", region_id,
            " does not give the exact value of polygon ", polygon_id );
    }
}

void test_variable_boundary_condition()
{
    const auto model_filename =
        absl::StrCat( geode::DATA_PATH, "picasso.og_brep" );
    auto model =
        geode::load_one( geode::load_brep( model_filename ), model_filename );
    const auto surfaces = east_surfaces( model );
    const auto attribute_id =
        add_boundary_condition< geode::VariableAttribute >( model, surfaces,
            geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, "pressure", 0. );
    const auto pressure_range =
        set_depth_pressures( model, surfaces, attribute_id );
    geode::BRepGeosSimulator{}.write_inputs(
        model, single_phase_problem(), "picasso_variable" );

    const auto xml =
        read_file( "picasso_variable/picasso_variable_simulation.xml" );
    const auto nb_tables = count_occurrences( xml, "<TableFunction" );
    geode::OpenGeodeGeosciencesIOModelException::test(
        nb_tables == surfaces.size()
            && count_occurrences( xml, "faceCenter" ) == nb_tables
            && count_occurrences( xml, "functionName=" ) == nb_tables,
        "[Test] Wrong number of boundary condition tables: ", nb_tables );
    // Surface regions are numbered after the Block regions, following the
    // Surface order of the model
    auto region_id = model.nb_blocks();
    for( const auto& surface : model.surfaces() )
    {
        const auto current_region = region_id++;
        if( absl::c_find( surfaces, surface.id() ) != surfaces.end() )
        {
            check_surface_pressure_table(
                surface, current_region, attribute_id, pressure_range );
        }
    }
}
std::unique_ptr< geode::PointSet3D > vertical_well( double x, double y )
{
    static constexpr std::array< double, 2 > LAYER_CENTERS_Z{ 0.305, 0.915 };
    auto point_set = geode::PointSet3D::create(
        geode::OpenGeodePointSet3D::impl_name_static() );
    auto builder = geode::PointSetBuilder3D::create( *point_set );
    for( const auto z : LAYER_CENTERS_Z )
    {
        builder->create_point( geode::Point3D{ { x, y, z } } );
    }
    return point_set;
}

std::shared_ptr< geode::DeadOilFluid > three_phase_dead_oil()
{
    geode::HydrocarbonPvtTable oil_table;
    oil_table.phase = geode::PHASE::oil;
    oil_table.pressures = { 1e5, 2e7, 6e7 };
    oil_table.formation_volume_factors = { 1.02, 1.01, 0.99 };
    oil_table.viscosities = { 2.9e-3, 3e-3, 3.1e-3 };
    geode::HydrocarbonPvtTable gas_table;
    gas_table.phase = geode::PHASE::gas;
    gas_table.pressures = { 1e5, 2e7, 6e7 };
    gas_table.formation_volume_factors = { 0.9, 0.006, 0.0025 };
    gas_table.viscosities = { 1e-5, 1.5e-5, 2.5e-5 };
    return std::make_shared< geode::DeadOilFluid >(
        std::vector< geode::PHASE >{
            geode::PHASE::oil, geode::PHASE::gas, geode::PHASE::water },
        std::vector< geode::FluidComponent >{
            { "oil", 114e-3 }, { "gas", 16e-3 }, { "water", 18e-3 } },
        std::vector< double >{ 800.0, 0.9907, 1022.0 },
        std::vector< geode::HydrocarbonPvtTable >{ oil_table, gas_table },
        geode::WaterPvt{ 30600000.1, 1.03, 4.1e-10, 3e-4 } );
}

geode::Material spe10_material( std::string name, double compressibility )
{
    auto relperm = std::make_shared< geode::BrooksCoreyRelativePermeability >(
        std::vector< geode::PHASE >{
            geode::PHASE::oil, geode::PHASE::gas, geode::PHASE::water },
        std::vector< double >{ 0., 0., 0. },
        std::vector< double >{ 2., 2., 2. },
        std::vector< double >{ 1., 1., 1. } );
    geode::Material material;
    material.name = std::move( name );
    material.pore_compressibility = compressibility;
    material.reference_pressure = 1e7;
    material.relative_permeability = relperm;
    return material;
}

geode::PhysicalProblem spe10_problem( const geode::BRep& model )
{
    geode::PhysicalProblem problem;
    geode::PhysicalProblemBuilder builder{ problem };
    builder.set_name( "spe10" );
    builder.set_model_id( model.id() );
    auto flow = std::make_shared< geode::MultiphaseFlow >(
        geode::COMPOSITION_BASIS::mass );
    flow->set_fluid( three_phase_dead_oil() );
    builder.set_flow( flow );
    builder.add_material( spe10_material( "reservoir", 1e-10 ) );
    builder.add_initial_condition(
        std::make_shared< geode::UniformInitialCondition >(
            std::vector< geode::uuid >{}, 4.1369e7, 300.,
            std::vector< double >{ 0.9995, 0., 0.0005 } ) );
    builder.set_schedule( { 0., 2e6, 1e3, 5e5 } );
    geode::OutputSettings output;
    output.frequency = 5e5;
    builder.set_output( output );
    builder.set_solver_option( "geos", "nonlinear/newtonTol", "1e-4" );
    return problem;
}

std::vector< geode::uuid > all_surfaces( const geode::BRep& model )
{
    std::vector< geode::uuid > surfaces;
    for( const auto& surface : model.surfaces() )
    {
        surfaces.push_back( surface.id() );
    }
    return surfaces;
}

// The only Surface of the SPE10 grid is its west face
void add_spe10_boundary_conditions( geode::BRep& model )
{
    const auto surfaces = all_surfaces( model );
    add_boundary_condition< geode::ConstantAttribute >( model, surfaces,
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, "bc_pressure",
        4.5e7 );
    add_boundary_condition< geode::ConstantAttribute >( model, surfaces,
        geode::PHYSICAL_PROPERTY_NAME::boundary_oil_fraction, "bc_oil", 0.1 );
    add_boundary_condition< geode::ConstantAttribute >( model, surfaces,
        geode::PHYSICAL_PROPERTY_NAME::boundary_water_fraction, "bc_water",
        0.9 );
}

void add_spe10_gas_fraction( geode::BRep& model )
{
    add_boundary_condition< geode::ConstantAttribute >( model,
        all_surfaces( model ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_gas_fraction, "bc_gas", 0. );
}

// Values of the GEOS reference deck
// inputFiles/compositionalMultiphaseFlow/benchmarks/SPE10/
// deadOilSpe10Layers84_85_base_iterative.xml, without its wells
std::shared_ptr< geode::DeadOilFluid > spe10_reference_fluid()
{
    // pres_pvdo.txt, B_o_pvdo.txt and visc_pvdo.txt
    geode::HydrocarbonPvtTable oil_table;
    oil_table.phase = geode::PHASE::oil;
    oil_table.pressures = { 2.068e6, 5.516e6, 5.516e7 };
    oil_table.formation_volume_factors = { 1.05, 1.02, 1.01 };
    oil_table.viscosities = { 0.00285, 0.00299, 0.003 };
    return std::make_shared< geode::DeadOilFluid >(
        std::vector< geode::PHASE >{ geode::PHASE::oil, geode::PHASE::water },
        std::vector< geode::FluidComponent >{
            { "oil", 114e-3 }, { "water", 18e-3 } },
        std::vector< double >{ 800.0, 1022.0 },
        std::vector< geode::HydrocarbonPvtTable >{ oil_table },
        geode::WaterPvt{ 30600000.1, 1.03, 4.1e-10, 3e-4 } );
}

geode::Material spe10_reference_material()
{
    auto relperm = std::make_shared< geode::BrooksCoreyRelativePermeability >(
        std::vector< geode::PHASE >{ geode::PHASE::oil, geode::PHASE::water },
        std::vector< double >{ 0., 0. }, std::vector< double >{ 2., 2. },
        std::vector< double >{ 1., 1. } );
    geode::Material material;
    material.name = "rock";
    material.pore_compressibility = 1e-10;
    material.reference_pressure = 1e7;
    material.porosity = 0.1;
    material.permeability = std::array< double, 3 >{ 1e-14, 1e-14, 1e-18 };
    material.relative_permeability = relperm;
    return material;
}

geode::PhysicalProblem spe10_reference_problem( const geode::BRep& model )
{
    geode::PhysicalProblem problem;
    geode::PhysicalProblemBuilder builder{ problem };
    builder.set_name( "spe10_reference" );
    builder.set_model_id( model.id() );
    auto flow = std::make_shared< geode::MultiphaseFlow >(
        geode::COMPOSITION_BASIS::mass );
    flow->set_fluid( spe10_reference_fluid() );
    builder.set_flow( flow );
    builder.add_material( spe10_reference_material() );
    builder.add_initial_condition(
        std::make_shared< geode::UniformInitialCondition >(
            std::vector< geode::uuid >{}, 4.1369e7, 300.,
            std::vector< double >{ 0.9995, 0.0005 } ) );
    builder.set_schedule( { 0., 2e6, 1e3, 5e5 } );
    geode::OutputSettings output;
    output.frequency = 5e5;
    output.restart_frequency = 1e6;
    builder.set_output( output );
    builder.set_solver_option( "geos", "flow/maxCompFractionChange", "0.1" );
    builder.set_solver_option( "geos", "nonlinear/newtonTol", "1e-4" );
    builder.set_solver_option( "geos", "nonlinear/newtonMaxIter", "40" );
    builder.set_solver_option( "geos", "nonlinear/lineSearchAction", "None" );
    // Water injected in the central well, 10 kg/s
    builder.add_source_term( { "source", "water", { { 0., 10. } } } );
    return problem;
}

// Boundary conditions of the reference grid_geos_simulation.xml
void add_spe10_reference_boundary_conditions( geode::BRep& model )
{
    const auto surfaces = all_surfaces( model );
    add_boundary_condition< geode::ConstantAttribute >( model, surfaces,
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, "bc_pressure",
        2.7579e7 );
    add_boundary_condition< geode::ConstantAttribute >( model, surfaces,
        geode::PHYSICAL_PROPERTY_NAME::boundary_temperature, "bc_temperature",
        300. );
    add_boundary_condition< geode::ConstantAttribute >( model, surfaces,
        geode::PHYSICAL_PROPERTY_NAME::boundary_oil_fraction, "bc_oil",
        0.9995 );
    add_boundary_condition< geode::ConstantAttribute >( model, surfaces,
        geode::PHYSICAL_PROPERTY_NAME::boundary_water_fraction, "bc_water",
        0.0005 );
}

void test_spe10_reference()
{
    const auto model_filename = absl::StrCat(
        geode::DATA_PATH, "grid_geos_with_physical_properties.og_brep" );
    auto model =
        geode::load_one( geode::load_brep( model_filename ), model_filename );
    add_spe10_reference_boundary_conditions( model );
    // Ignored by flow simulations
    add_block_property( model, geode::PHYSICAL_PROPERTY_NAME::initial_stress,
        "initial_stress", std::array< double, 3 >{ 1e7, 1e7, 2e7 } );
    const auto problem = spe10_reference_problem( model );
    const auto source = vertical_well( 185.93, 336.8 );
    const auto sink1 = vertical_well( 3.048, 1.524 );
    const auto sink2 = vertical_well( 3.048, 669.036 );
    const auto sink3 = vertical_well( 362.712, 1.524 );
    const auto sink4 = vertical_well( 362.712, 669.036 );
    geode::BRepGeosSimulator simulator;
    simulator.add_well_perforations( *source, "source" );
    simulator.add_well_perforations( *sink1, "sink1" );
    simulator.add_well_perforations( *sink2, "sink2" );
    simulator.add_well_perforations( *sink3, "sink3" );
    simulator.add_well_perforations( *sink4, "sink4" );
    simulator.write_inputs( model, problem, "spe10_reference" );
    const auto deck =
        read_file( "spe10_reference/spe10_reference_simulation.xml" );
    simulator.write_inputs( model, problem, "spe10_reference" );
    geode::OpenGeodeGeosciencesIOModelException::test(
        read_file( "spe10_reference/spe10_reference_simulation.xml" ) == deck,
        "[Test] A second write should give the same deck" );
    geode::OpenGeodeGeosciencesIOModelException::test(
        !absl::StrContains( deck, "solid_stress" ),
        "[Test] Flow deck should ignore the initial stress" );
    for( const auto* pattern :
        { "phaseNames=\"{ oil, water }\"", "\"pvt_oil_fvf\"",
            "maxCompFractionChange=\"0.1\"", "newtonMaxIter=\"40\"",
            "lineSearchAction=\"None\"", "newtonTol=\"1e-4\"",
            "defaultReferencePorosity=\"0.1\"",
            "name=\"boundaryTemperature_0\"",
            "permeabilityComponents=\"{ 1e-14, 1e-14, 1e-18 }\"",
            "name=\"restarts\"", "timeFrequency=\"1000000\"",
            "targetExactTimestep=\"0\"", "<Restart", "<SourceFlux",
            "name=\"sourceFlux_source_water\"", "objectPath=\"ElementRegions\"",
            "setNames=\"{ source }\"", "scale=\"-10\"" } )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            absl::StrContains( deck, pattern ), "[Test] ", pattern,
            " missing in the SPE10 reference deck" );
    }
    // Water is the second component, in the initial and boundary conditions
    // and in the source term
    geode::OpenGeodeGeosciencesIOModelException::test(
        count_occurrences( deck, "boundaryComposition_" ) == 2
            && count_occurrences( deck, "component=\"1\"" ) == 3
            && !absl::StrContains( deck, "component=\"2\"" )
            && !absl::StrContains( deck, "pvt_gas" )
            && !absl::StrContains( deck, "isothermal" ),
        "[Test] Wrong components in the SPE10 reference deck" );
    // Perforation boxes of the reference grid_geos_simulation.xml
    for( const auto* pattern : { "name=\"source\"", "name=\"sink1\"",
             "name=\"sink2\"", "name=\"sink3\"", "name=\"sink4\"",
             "xMin=\"{182.8799, 335.2799, -9.999999999999999e-05}\"",
             "xMax=\"{188.9761, 338.32809999999995, 1.2201}\"" } )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            absl::StrContains( deck, pattern ), "[Test] ", pattern,
            " missing in the SPE10 reference deck" );
    }
    geode::OpenGeodeGeosciencesIOModelException::test(
        count_occurrences( deck, "<Box" ) == 5,
        "[Test] Wrong number of wells in the SPE10 reference deck" );
}

void check_export_failure( const geode::BRep& model,
    const geode::PhysicalProblem& problem,
    std::string_view keyword );

void test_toy_model_thermal()
{
    const auto model_filename =
        absl::StrCat( geode::DATA_PATH, "adaptive_brep_perm_and_poro.og_brep" );
    auto model =
        geode::load_one( geode::load_brep( model_filename ), model_filename );
    const auto surfaces = east_surfaces( model );
    add_boundary_condition< geode::ConstantAttribute >( model, surfaces,
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, "bc_pressure", 2e7 );
    add_boundary_condition< geode::ConstantAttribute >( model, surfaces,
        geode::PHYSICAL_PROPERTY_NAME::boundary_temperature, "bc_temperature",
        330. );

    geode::PhysicalProblem problem;
    geode::PhysicalProblemBuilder builder{ problem };
    auto fluid = std::make_shared< geode::SinglePhaseFluid >(
        std::vector< geode::PHASE >{ geode::PHASE::water },
        std::vector< geode::FluidComponent >{ { "water", 18e-3 } }, 1000., 1e-3,
        5e-10, 0., 1e7, geode::FluidThermalProperties{ 4180., 2e-4, 0. } );
    auto flow = std::make_shared< geode::SinglePhaseFlow >();
    flow->set_fluid( fluid );
    builder.set_flow( flow );
    builder.set_thermal( geode::ThermalParameters{ 300. } );
    geode::Material rock;
    rock.name = "rock";
    rock.pore_compressibility = 1e-9;
    rock.reference_pressure = 1e7;
    rock.porosity = 0.2;
    rock.permeability = std::array< double, 3 >{ 1e-13, 1e-13, 1e-14 };
    rock.thermal = geode::RockThermalProperties{ 2e6, { 2.5, 2.5, 2.5 } };
    builder.add_material( rock );
    builder.add_initial_condition(
        std::make_shared< geode::UniformInitialCondition >(
            std::vector< geode::uuid >{}, 1e7, 300. ) );
    // Small first step: the boundary temperature jump is stiff on small cells
    builder.set_schedule( { 0., 1e5, 10., 1e4 } );

    geode::BRepGeosSimulator{}.write_inputs(
        model, problem, "toy_model_thermal" );
    const auto deck =
        read_file( "toy_model_thermal/toy_model_thermal_simulation.xml" );
    for( const auto* pattern : { "<SinglePhaseFVM",
             "<ThermalCompressibleSinglePhaseFluid", "isThermal=\"1\"",
             "<SolidInternalEnergy", "<SinglePhaseThermalConductivity",
             "thermalCond_rock", "boundaryTemperature" } )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            absl::StrContains( deck, pattern ), "[Test] Thermal deck misses ",
            pattern );
    }
    builder.add_heat_source(
        { "canister", ( *model.blocks().begin() ).id(), { { 0., 1000. } } } );
    check_export_failure( model, problem,
        "GEOS has no energy source term: heat sources are not supported" );
}

void check_export_failure( const geode::BRep& model,
    const geode::PhysicalProblem& problem,
    std::string_view keyword )
{
    try
    {
        geode::BRepGeosSimulator{}.write_inputs(
            model, problem, "grid_geos_failure" );
    }
    catch( const geode::OpenGeodeException& exception )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            absl::StrContains( exception.what(), keyword ),
            "[Test] Export error does not mention \"", keyword,
            "\": ", exception.what() );
        return;
    }
    throw geode::OpenGeodeGeosciencesIOModelException{ nullptr,
        geode::OpenGeodeException::TYPE::internal, "[Test] Export with ",
        keyword, " should fail" };
}

class TestFluid final : public geode::FluidModel
{
public:
    TestFluid( std::vector< geode::PHASE > phases,
        std::vector< geode::FluidComponent > components )
        : geode::FluidModel( std::move( phases ), std::move( components ) )
    {
    }

    [[nodiscard]] std::string_view type_name() const final
    {
        return "TestFluid";
    }
};

void test_geos_rules()
{
    const auto model_filename = absl::StrCat(
        geode::DATA_PATH, "grid_geos_with_physical_properties.og_brep" );
    auto model =
        geode::load_one( geode::load_brep( model_filename ), model_filename );
    add_spe10_boundary_conditions( model );
    add_spe10_gas_fraction( model );
    {
        auto problem = spe10_problem( model );
        auto flow = std::make_shared< geode::MultiphaseFlow >();
        auto fluid = std::make_shared< TestFluid >(
            std::vector< geode::PHASE >{
                geode::PHASE::oil, geode::PHASE::gas, geode::PHASE::water },
            std::vector< geode::FluidComponent >{
                { "oil", 0.1 }, { "gas", 0.01 }, { "water", 0.018 } } );
        flow->set_fluid( fluid );
        geode::PhysicalProblemBuilder{ problem }.set_flow( flow );
        check_export_failure( model, problem, "TestFluid is not supported" );
    }
    {
        auto problem = spe10_problem( model );
        auto material = problem.materials().begin()->second;
        material.regions = { geode::uuid{} };
        geode::PhysicalProblemBuilder{ problem }.set_material(
            problem.materials().begin()->first, material );
        check_export_failure( model, problem, "is not a Block" );
    }
    {
        auto problem = spe10_problem( model );
        geode::PhysicalProblemBuilder{ problem }.add_source_term(
            { "missing", "water", { { 0., 1. } } } );
        check_export_failure(
            model, problem, "has no perforations given to the simulator" );
    }
    {
        auto problem = spe10_problem( model );
        geode::PhysicalProblemBuilder builder{ problem };
        builder.set_thermal( geode::ThermalParameters{ 300. } );
        builder.add_source_term( { "missing", "water", { { 0., 1. } } } );
        check_export_failure( model, problem, "carry no energy" );
    }
    {
        // Without its source term, which needs wells given to the simulator
        auto problem = spe10_reference_problem( model );
        geode::PhysicalProblemBuilder{ problem }.remove_source_term(
            problem.source_terms().begin()->first );
        check_export_failure( model, problem, "the fluid has no gas phase" );
    }
}

// The simulator checks the problem with the wells given to it
void test_geos_simulator_check()
{
    const auto model_filename = absl::StrCat(
        geode::DATA_PATH, "grid_geos_with_physical_properties.og_brep" );
    auto model =
        geode::load_one( geode::load_brep( model_filename ), model_filename );
    add_spe10_boundary_conditions( model );
    add_spe10_gas_fraction( model );
    auto problem = spe10_problem( model );
    const geode::BRepGeosSimulator simulator;
    const auto report = simulator.check( model, problem );
    geode::OpenGeodeGeosciencesIOModelException::test(
        report.is_simulable() && report.simulator() == "GEOS",
        "[Test] SPE10 problem should be simulable by GEOS: ", report.string() );
    geode::PhysicalProblemBuilder builder{ problem };
    builder.add_source_term( { "missing", "water", { { 0., 1. } } } );
    const auto missing = simulator.check( model, problem );
    geode::OpenGeodeGeosciencesIOModelException::test(
        !missing.is_simulable()
            && absl::StrContains( missing.string(), "missing" ),
        "[Test] A source term well not given to the simulator should be "
        "reported: ",
        missing.string() );
    auto flow = std::make_shared< geode::MultiphaseFlow >();
    flow->set_fluid( std::make_shared< TestFluid >(
        std::vector< geode::PHASE >{
            geode::PHASE::oil, geode::PHASE::gas, geode::PHASE::water },
        std::vector< geode::FluidComponent >{
            { "oil", 0.1 }, { "gas", 0.01 }, { "water", 0.018 } } ) );
    builder.set_flow( flow );
    const auto unsupported = simulator.check( model, problem );
    const auto simulator_issues =
        unsupported.issues( geode::SIMULATION_CHECK_STAGE::simulator );
    geode::OpenGeodeGeosciencesIOModelException::test(
        !unsupported.is_simulable()
            && absl::c_any_of( simulator_issues,
                []( const geode::SimulationIssue* issue ) {
                    return issue->subject == "Fluid"
                           && absl::StrContains(
                               issue->message, "TestFluid is not supported" );
                } ),
        "[Test] An unsupported fluid is a simulator issue: ",
        unsupported.string() );

    const auto no_gas_model_filename = absl::StrCat(
        geode::DATA_PATH, "grid_geos_with_physical_properties.og_brep" );
    auto no_gas_model = geode::load_one(
        geode::load_brep( no_gas_model_filename ), no_gas_model_filename );
    add_spe10_boundary_conditions( no_gas_model );
    const auto no_gas_problem = spe10_problem( no_gas_model );
    const auto no_gas = simulator.check( no_gas_model, no_gas_problem );
    const auto property_issues =
        no_gas.issues( geode::SIMULATION_CHECK_STAGE::properties );
    geode::OpenGeodeGeosciencesIOModelException::test(
        absl::c_any_of( property_issues,
            []( const geode::SimulationIssue* issue ) {
                return issue->subject == "boundary_gas_fraction"
                       && absl::StrContains( issue->message,
                           "fluid fraction for every component" );
            } ),
        "[Test] A missing boundary fraction is an issue of its property: ",
        no_gas.string() );
}

void test_structural_model_regions()
{
    const auto model_filename = absl::StrCat(
        geode::DATA_PATH, "grid_geos_with_physical_properties.og_brep" );
    geode::StructuralModel model{ geode::load_one(
        geode::load_brep( model_filename ), model_filename ) };
    add_spe10_boundary_conditions( model );
    add_spe10_gas_fraction( model );
    geode::StructuralModelBuilder model_builder{ model };
    const auto& unit_id = model_builder.add_stratigraphic_unit();
    const auto& unit = model.stratigraphic_unit( unit_id );
    std::optional< geode::uuid > unit_block;
    for( const auto& block : model.blocks() )
    {
        model_builder.add_block_in_stratigraphic_unit( block, unit );
        unit_block = block.id();
        break;
    }
    auto problem = spe10_problem( model );
    auto unit_material = spe10_material( "unit", 1e-10 );
    unit_material.regions = { unit_block.value() };
    const auto unit_material_id =
        geode::PhysicalProblemBuilder{ problem }.add_material( unit_material );
    bool has_thrown{ false };
    try
    {
        geode::StructuralModelGeosSimulator{}.write_inputs(
            model, problem, "structural_model_failure" );
    }
    catch( const geode::OpenGeodeException& exception )
    {
        has_thrown = true;
        geode::OpenGeodeGeosciencesIOModelException::test(
            absl::StrContains( exception.what(), "is part of the GEOS region" )
                && absl::StrContains(
                    exception.what(), "instead of its Blocks" ),
            "[Test] A Block merged in a StratigraphicUnit region should be "
            "reported: ",
            exception.what() );
    }
    geode::OpenGeodeGeosciencesIOModelException::test(
        has_thrown, "[Test] Export with a merged Block region should fail" );

    unit_material.regions = { unit_id };
    geode::PhysicalProblemBuilder{ problem }.set_material(
        unit_material_id, unit_material );
    geode::StructuralModelGeosSimulator{}.write_inputs(
        model, problem, "structural_model_regions" );
    const auto deck = read_file(
        "structural_model_regions/structural_model_regions_simulation.xml" );
    geode::OpenGeodeGeosciencesIOModelException::test(
        absl::StrContains( deck, "rock_unit" )
            && absl::StrContains( deck, "rock_reservoir" ),
        "[Test] StructuralModel deck should use both materials" );
}

// Elastic moduli of GEOS solidMechanics/gravity.xml: E = 10 GPa, nu = 0.2
constexpr double BULK_MODULUS{ 5.5556e9 };
constexpr double SHEAR_MODULUS{ 4.16667e9 };
constexpr double ROCK_DENSITY{ 2650. };
constexpr double FREE{ std::numeric_limits< double >::quiet_NaN() };
constexpr double TRACTION{ 1e6 };
// Pa/m: the variable traction grows with the depth
constexpr double TRACTION_GRADIENT{ 1e3 };

geode::BRep elastic_cube()
{
    const auto model_filename =
        absl::StrCat( geode::DATA_PATH, "adaptive_brep_perm_and_poro.og_brep" );
    auto model =
        geode::load_one( geode::load_brep( model_filename ), model_filename );
    add_block_property( model, geode::PHYSICAL_PROPERTY_NAME::bulk_modulus,
        "bulk_modulus", BULK_MODULUS );
    add_block_property( model, geode::PHYSICAL_PROPERTY_NAME::shear_modulus,
        "shear_modulus", SHEAR_MODULUS );
    add_block_property( model, geode::PHYSICAL_PROPERTY_NAME::density,
        "density", ROCK_DENSITY );
    return model;
}

void add_displacement( geode::BRep& model,
    absl::Span< const geode::uuid > surfaces,
    const geode::uuid& attribute_id,
    const std::array< double, 3 >& displacement )
{
    add_boundary_condition< geode::ConstantAttribute >( model, surfaces,
        geode::PHYSICAL_PROPERTY_NAME::boundary_displacement, "displacement",
        attribute_id, displacement );
}

// Lateral faces slide along the box, the bottom one is fixed vertically
void add_roller_displacements( geode::BRep& model, bool with_bottom )
{
    const geode::uuid attribute_id;
    for( const auto is_max : { false, true } )
    {
        add_displacement( model, boundary_surfaces( model, 0, is_max ),
            attribute_id, { 0., FREE, FREE } );
        add_displacement( model, boundary_surfaces( model, 1, is_max ),
            attribute_id, { FREE, 0., FREE } );
    }
    if( with_bottom )
    {
        add_displacement( model, boundary_surfaces( model, 2, false ),
            attribute_id, { FREE, FREE, 0. } );
    }
}

geode::PhysicalProblem mechanics_problem( const geode::BRep& model )
{
    geode::PhysicalProblem problem;
    geode::PhysicalProblemBuilder builder{ problem };
    builder.set_name( "gravity" );
    builder.set_model_id( model.id() );
    builder.set_solid_mechanics( geode::SolidMechanics{} );
    builder.set_schedule( { 0., 1., 1., std::nullopt } );
    geode::OutputSettings output;
    output.frequency = 1.;
    builder.set_output( output );
    return problem;
}

void check_deck_patterns( std::string_view deck,
    absl::Span< const std::string_view > patterns,
    std::string_view context )
{
    for( const auto& pattern : patterns )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            absl::StrContains( deck, pattern ), "[Test] ", context,
            " deck misses ", pattern );
    }
}

// Mirrors GEOS solidMechanics/gravity.xml on a two-layer cube
void test_gravity()
{
    auto model = elastic_cube();
    add_roller_displacements( model, true );
    const auto problem = mechanics_problem( model );
    geode::BRepGeosSimulator{}.write_inputs( model, problem, "gravity" );
    const auto deck = read_file( "gravity/gravity_simulation.xml" );
    check_deck_patterns( deck,
        { "<SolidMechanicsLagrangianFEM", "name=\"mechanics\"",
            "timeIntegrationOption=\"QuasiStatic\"", "<FiniteElementSpace",
            "<ElasticIsotropic", "materialList=\"{ solid }\"",
            "fieldsToImport=\"{ bulk_modulus, shear_modulus, density }\"",
            "fieldNamesInGEOS=\"{ solid_bulkModulus, ",
            "solid_shearModulus, solid_density }\"", "defaultDensity=\"2650\"",
            "objectPath=\"nodeManager\"", "target=\"/Solvers/mechanics\"",
            "gravityVector=\"{ 0, 0, -9.81 }\"" },
        "Gravity" );
    geode::OpenGeodeGeosciencesIOModelException::test(
        count_occurrences( deck, "fieldName=\"totalDisplacement\"" ) == 3,
        "[Test] Gravity deck should impose one displacement per axis" );
    for( const auto* flow_pattern :
        { "TwoPointFluxApproximation", "fluid", "initialPressure" } )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            !absl::StrContains( deck, flow_pattern ),
            "[Test] Gravity deck should not contain ", flow_pattern );
    }
}

void test_tractions()
{
    auto model = elastic_cube();
    add_displacement( model, boundary_surfaces( model, 0, false ),
        geode::uuid{}, { 0., 0., 0. } );
    add_boundary_condition< geode::ConstantAttribute >( model,
        boundary_surfaces( model, 2, true ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_normal_traction,
        "normal_traction", TRACTION );
    const geode::uuid traction_id;
    add_boundary_condition< geode::ConstantAttribute >( model,
        boundary_surfaces( model, 0, true ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_traction, "traction",
        traction_id, std::array< double, 3 >{ 0., TRACTION, 0. } );
    const auto variable_surfaces = boundary_surfaces( model, 1, true );
    add_boundary_condition< geode::VariableAttribute >( model,
        variable_surfaces, geode::PHYSICAL_PROPERTY_NAME::boundary_traction,
        "traction", traction_id, std::array< double, 3 >{ 0., 0., 0. } );
    for( const auto& surface_id : variable_surfaces )
    {
        const auto& mesh = model.surface( surface_id ).mesh();
        auto traction = mesh.polygon_attribute_manager()
                            .find_attribute< geode::VariableAttribute,
                                std::array< double, 3 > >( traction_id );
        for( const auto polygon_id : geode::Range{ mesh.nb_polygons() } )
        {
            traction->set_value( polygon_id,
                { 0.,
                    -TRACTION_GRADIENT
                        * mesh.polygon_barycenter( polygon_id ).value( 2 ),
                    0. } );
        }
    }
    auto problem = mechanics_problem( model );
    geode::PhysicalProblemBuilder{ problem }.set_gravity(
        geode::Vector3D{ { 0., 0., 0. } } );
    geode::BRepGeosSimulator{}.write_inputs( model, problem, "tractions" );
    const auto deck = read_file( "tractions/tractions_simulation.xml" );
    check_deck_patterns( deck,
        { "tractionType=\"normal\"", "scale=\"-1000000\"",
            "tractionType=\"vector\"", "direction=\"{ 0, 1, 0 }\"",
            "scale=\"1000000\"", "boundaryNormalTraction_0",
            "boundaryTraction_0", "boundaryTraction_y_surface" },
        "Tractions" );
    // The variable tractions only have a y component
    geode::OpenGeodeGeosciencesIOModelException::test(
        count_occurrences( deck, "<Traction" ) == 2 + variable_surfaces.size()
            && !absl::StrContains( deck, "boundaryTraction_x_surface" )
            && !absl::StrContains( deck, "boundaryTraction_z_surface" ),
        "[Test] Wrong number of tractions" );
}

// Initial stress of GEOS solidMechanics/KirschProblem_base.xml
constexpr std::array< double, 3 > KIRSCH_STRESS{ 11.25e6, 9e6, 15e6 };

using StressTensor = std::array< double, 6 >;

// Cell values in the raw appended data of a VTU file
template < typename T >
std::vector< T > read_vtu_cell_values(
    const std::string& filename, std::string_view name )
{
    std::ifstream file{ filename, std::ios::binary };
    geode::OpenGeodeGeosciencesIOModelException::test(
        file.good(), "[Test] Cannot open file ", filename );
    const std::string content{ std::istreambuf_iterator< char >{ file },
        std::istreambuf_iterator< char >{} };
    const auto name_position =
        content.find( absl::StrCat( "Name=\"", name, "\"" ) );
    geode::OpenGeodeGeosciencesIOModelException::test(
        name_position != std::string::npos, "[Test] ", filename, " misses ",
        name );
    constexpr std::string_view OFFSET{ "offset=\"" };
    const auto offset_position =
        content.find( OFFSET, name_position ) + OFFSET.size();
    const auto offset = std::stoull( content.substr( offset_position,
        content.find( '"', offset_position ) - offset_position ) );
    const auto data_position =
        content.find( '_', content.find( "<AppendedData" ) ) + 1 + offset;
    std::uint64_t nb_bytes{ 0 };
    std::memcpy( &nb_bytes, content.data() + data_position, sizeof nb_bytes );
    std::vector< T > values( nb_bytes / sizeof( T ) );
    std::memcpy( values.data(),
        content.data() + data_position + sizeof nb_bytes, nb_bytes );
    return values;
}

std::vector< StressTensor > read_vtu_tensors(
    const std::string& filename, std::string_view name )
{
    return read_vtu_cell_values< StressTensor >( filename, name );
}

void check_tensor_exported( absl::Span< const StressTensor > tensors,
    const StressTensor& expected,
    std::string_view context )
{
    geode::OpenGeodeGeosciencesIOModelException::test(
        absl::c_linear_search( tensors, expected ), "[Test] ", context,
        " tensor missing in the exported mesh" );
}

void test_initial_stress()
{
    auto model = elastic_cube();
    add_roller_displacements( model, true );
    add_block_property( model, geode::PHYSICAL_PROPERTY_NAME::initial_stress,
        "initial_stress", KIRSCH_STRESS );
    add_block_property< geode::ConstantAttribute >( model,
        geode::PHYSICAL_PROPERTY_NAME::initial_shear_stress,
        "initial_shear_stress", std::array< double, 3 >{ 0., 0., TRACTION } );
    const auto problem = mechanics_problem( model );
    geode::BRepGeosSimulator{}.write_inputs( model, problem, "initial_stress" );
    check_deck_patterns(
        read_file( "initial_stress/initial_stress_simulation.xml" ),
        { "initial_stress_tensor }\"", "solid_stress }\"" }, "Initial stress" );
    check_deck_patterns( read_file( "initial_stress/initial_stress.vtu" ),
        { "Name=\"initial_stress_tensor\" format=\"appended\" "
          "NumberOfComponents=\"6\"" },
        "Initial stress mesh" );
    // GEOS order (xx, yy, zz, yz, xz, xy), negative compressions
    check_tensor_exported(
        read_vtu_tensors(
            "initial_stress/initial_stress.vtu", "initial_stress_tensor" ),
        { -KIRSCH_STRESS[0], -KIRSCH_STRESS[1], -KIRSCH_STRESS[2], 0., 0.,
            -TRACTION },
        "Initial stress" );
}

// One ConstantAttribute value per Block, as for a layered stress state
void test_layered_initial_stress()
{
    auto model = elastic_cube();
    add_roller_displacements( model, true );
    const geode::uuid attribute_id;
    std::vector< StressTensor > expected;
    double vertical_stress{ KIRSCH_STRESS[2] };
    for( const auto& block : model.blocks() )
    {
        geode::AttributeValues< std::array< double, 3 > > values;
        values.default_value = { 0., 0., vertical_stress };
        block.mesh()
            .polyhedron_attribute_manager()
            .create_attribute< geode::ConstantAttribute,
                std::array< double, 3 > >(
                "initial_stress", attribute_id, values, {} );
        expected.push_back( { 0., 0., -vertical_stress, 0., 0., 0. } );
        vertical_stress += TRACTION;
    }
    geode::BRepBuilder{ model }.set_physical_property(
        geode::PHYSICAL_PROPERTY_NAME::initial_stress,
        geode::Block3D::component_type_static(), attribute_id );
    const auto problem = mechanics_problem( model );
    geode::BRepGeosSimulator{}.write_inputs( model, problem, "layered_stress" );
    const auto tensors = read_vtu_tensors(
        "layered_stress/layered_stress.vtu", "initial_stress_tensor" );
    for( const auto& tensor : expected )
    {
        check_tensor_exported( tensors, tensor, "Layered stress" );
    }
}

// One ConstantAttribute value per Block, as for a layered material
void test_layered_bulk_modulus()
{
    const auto model_filename =
        absl::StrCat( geode::DATA_PATH, "adaptive_brep_perm_and_poro.og_brep" );
    auto model =
        geode::load_one( geode::load_brep( model_filename ), model_filename );
    add_block_property( model, geode::PHYSICAL_PROPERTY_NAME::shear_modulus,
        "shear_modulus", SHEAR_MODULUS );
    add_block_property( model, geode::PHYSICAL_PROPERTY_NAME::density,
        "density", ROCK_DENSITY );
    add_roller_displacements( model, true );
    const geode::uuid attribute_id;
    std::vector< double > expected;
    double bulk_modulus{ BULK_MODULUS };
    for( const auto& block : model.blocks() )
    {
        geode::AttributeValues< double > values;
        values.default_value = bulk_modulus;
        block.mesh()
            .polyhedron_attribute_manager()
            .create_attribute< geode::ConstantAttribute, double >(
                "bulk_modulus", attribute_id, values, {} );
        expected.push_back( bulk_modulus );
        bulk_modulus += SHEAR_MODULUS;
    }
    geode::OpenGeodeGeosciencesIOModelException::test(
        expected.size() > 1, "[Test] Layered bulk modulus needs two Blocks" );
    geode::BRepBuilder{ model }.set_physical_property(
        geode::PHYSICAL_PROPERTY_NAME::bulk_modulus,
        geode::Block3D::component_type_static(), attribute_id );
    const auto problem = mechanics_problem( model );
    geode::BRepGeosSimulator{}.write_inputs(
        model, problem, "layered_bulk_modulus" );
    const auto exported = read_vtu_cell_values< double >(
        "layered_bulk_modulus/layered_bulk_modulus.vtu", "bulk_modulus" );
    for( const auto value : expected )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            absl::c_linear_search( exported, value ), "[Test] Bulk modulus ",
            value, " missing in the exported mesh" );
    }
}

// Model values already follow the GEOS convention: nothing is converted
void test_tension_positive()
{
    auto model = elastic_cube();
    add_displacement( model, boundary_surfaces( model, 0, false ),
        geode::uuid{}, { 0., 0., 0. } );
    add_boundary_condition< geode::ConstantAttribute >( model,
        boundary_surfaces( model, 2, true ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_normal_traction,
        "normal_traction", -TRACTION );
    add_block_property( model, geode::PHYSICAL_PROPERTY_NAME::initial_stress,
        "initial_stress",
        std::array< double, 3 >{
            -KIRSCH_STRESS[0], -KIRSCH_STRESS[1], -KIRSCH_STRESS[2] } );
    auto problem = mechanics_problem( model );
    geode::PhysicalProblemBuilder builder{ problem };
    builder.set_gravity( geode::Vector3D{ { 0., 0., 0. } } );
    builder.set_solid_mechanics(
        { geode::SOLID_MECHANICS_LAW::linear_elastic_isotropic,
            geode::STRESS_SIGN_CONVENTION::tension_positive } );
    geode::BRepGeosSimulator{}.write_inputs(
        model, problem, "tension_positive" );
    check_deck_patterns(
        read_file( "tension_positive/tension_positive_simulation.xml" ),
        { "tractionType=\"normal\"", "scale=\"-1000000\"" },
        "Tension positive" );
    check_tensor_exported(
        read_vtu_tensors(
            "tension_positive/tension_positive.vtu", "initial_stress_tensor" ),
        { -KIRSCH_STRESS[0], -KIRSCH_STRESS[1], -KIRSCH_STRESS[2], 0., 0., 0. },
        "Tension positive" );
}

void test_shear_stress_only()
{
    auto model = elastic_cube();
    add_roller_displacements( model, true );
    add_block_property( model,
        geode::PHYSICAL_PROPERTY_NAME::initial_shear_stress,
        "initial_shear_stress", std::array< double, 3 >{ TRACTION, 0., 0. } );
    const auto problem = mechanics_problem( model );
    geode::BRepGeosSimulator{}.write_inputs( model, problem, "shear_stress" );
    check_deck_patterns(
        read_file( "shear_stress/shear_stress_simulation.xml" ),
        { "solid_stress }\"" }, "Shear stress" );
    check_tensor_exported( read_vtu_tensors( "shear_stress/shear_stress.vtu",
                               "initial_stress_tensor" ),
        { 0., 0., 0., -TRACTION, 0., 0. }, "Shear stress" );
}

void test_mechanics_failures()
{
    {
        auto model = elastic_cube();
        add_roller_displacements( model, true );
        add_block_property( model,
            geode::PHYSICAL_PROPERTY_NAME::initial_stress,
            "scalar_initial_stress", 1e7 );
        check_export_failure( model, mechanics_problem( model ),
            "must store std::array< double, 3 > values" );
    }
    {
        auto model = elastic_cube();
        add_roller_displacements( model, true );
        add_boundary_condition< geode::ConstantAttribute >( model,
            east_surfaces( model ),
            geode::PHYSICAL_PROPERTY_NAME::initial_stress,
            "surface_initial_stress", KIRSCH_STRESS );
        check_export_failure( model, mechanics_problem( model ),
            "registered on Surface components" );
    }
    {
        auto model = elastic_cube();
        add_roller_displacements( model, false );
        check_export_failure( model, mechanics_problem( model ), "along z" );
    }
    {
        auto model = elastic_cube();
        add_roller_displacements( model, true );
        add_block_property( model, geode::PHYSICAL_PROPERTY_NAME::bulk_modulus,
            "negative_bulk_modulus", -1. );
        check_export_failure( model, mechanics_problem( model ),
            "bulk_modulus: values outside (0, +inf)" );
    }
    {
        auto model = elastic_cube();
        add_roller_displacements( model, true );
        add_boundary_condition< geode::ConstantAttribute >( model,
            east_surfaces( model ),
            geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, "pressure", 1e7 );
        check_export_failure( model, mechanics_problem( model ),
            "flow boundary condition without flow model" );
    }
    {
        auto model = elastic_cube();
        add_roller_displacements( model, true );
        add_boundary_condition< geode::ConstantAttribute >( model,
            boundary_surfaces( model, 2, true ),
            geode::PHYSICAL_PROPERTY_NAME::boundary_traction, "nan_traction",
            std::array< double, 3 >{ 0., FREE, TRACTION } );
        check_export_failure( model, mechanics_problem( model ),
            "boundary_traction: non-finite values" );
    }
    {
        auto model = elastic_cube();
        add_boundary_condition< geode::ConstantAttribute >( model,
            east_surfaces( model ),
            geode::PHYSICAL_PROPERTY_NAME::boundary_displacement,
            "scalar_displacement", 0. );
        check_export_failure( model, mechanics_problem( model ),
            "must store std::array< double, 3 > values" );
    }
    {
        auto model = elastic_cube();
        const geode::uuid attribute_id;
        const auto east = east_surfaces( model );
        add_boundary_condition< geode::VariableAttribute >( model, east,
            geode::PHYSICAL_PROPERTY_NAME::boundary_displacement,
            "displacement", attribute_id,
            std::array< double, 3 >{ 0., FREE, FREE } );
        model.surface( east.front() )
            .mesh()
            .polygon_attribute_manager()
            .find_attribute< geode::VariableAttribute,
                std::array< double, 3 > >( attribute_id )
            ->set_value( 0, { 1., FREE, FREE } );
        check_export_failure(
            model, mechanics_problem( model ), "not uniform on 1 Surface" );
    }
}

constexpr double BIOT_COEFFICIENT{ 0.8 };
constexpr double INITIAL_PRESSURE{ 1e7 };
constexpr double THERMAL_EXPANSION{ 1e-5 };

// Elastic cube of poromechanics: grain density and Biot coefficient, roller
// displacements, drained and loaded top
geode::BRep poroelastic_cube()
{
    const auto model_filename =
        absl::StrCat( geode::DATA_PATH, "adaptive_brep_perm_and_poro.og_brep" );
    auto model =
        geode::load_one( geode::load_brep( model_filename ), model_filename );
    add_block_property( model, geode::PHYSICAL_PROPERTY_NAME::bulk_modulus,
        "bulk_modulus", BULK_MODULUS );
    add_block_property( model, geode::PHYSICAL_PROPERTY_NAME::shear_modulus,
        "shear_modulus", SHEAR_MODULUS );
    add_block_property( model, geode::PHYSICAL_PROPERTY_NAME::grain_density,
        "grain_density", ROCK_DENSITY );
    add_block_property( model, geode::PHYSICAL_PROPERTY_NAME::biot_coefficient,
        "biot_coefficient", BIOT_COEFFICIENT );
    add_roller_displacements( model, true );
    const auto top = boundary_surfaces( model, 2, true );
    add_boundary_condition< geode::ConstantAttribute >( model, top,
        geode::PHYSICAL_PROPERTY_NAME::boundary_normal_traction,
        "normal_traction", TRACTION );
    add_boundary_condition< geode::ConstantAttribute >( model, top,
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, "pressure",
        INITIAL_PRESSURE );
    return model;
}

geode::Material poroelastic_material()
{
    geode::Material rock;
    rock.name = "rock";
    rock.porosity = 0.2;
    rock.permeability = std::array< double, 3 >{ 1e-13, 1e-13, 1e-13 };
    return rock;
}

geode::PhysicalProblem poromechanics_problem( const geode::BRep& model )
{
    auto problem = mechanics_problem( model );
    geode::PhysicalProblemBuilder builder{ problem };
    builder.set_name( "poromechanics" );
    auto fluid = std::make_shared< geode::SinglePhaseFluid >(
        std::vector< geode::PHASE >{ geode::PHASE::water },
        std::vector< geode::FluidComponent >{ { "water", 18e-3 } }, 1000., 1e-3,
        4.5e-10, 0., INITIAL_PRESSURE,
        geode::FluidThermalProperties{ 4180., 0., 0. } );
    auto flow = std::make_shared< geode::SinglePhaseFlow >();
    flow->set_fluid( fluid );
    builder.set_flow( flow );
    builder.add_material( poroelastic_material() );
    builder.add_initial_condition(
        std::make_shared< geode::UniformInitialCondition >(
            std::vector< geode::uuid >{}, INITIAL_PRESSURE, 300. ) );
    builder.set_schedule( { 0., 1e5, 1e3, std::nullopt } );
    geode::OutputSettings output;
    output.frequency = 2.5e4;
    builder.set_output( output );
    return problem;
}

void check_absent_patterns( std::string_view deck,
    absl::Span< const std::string_view > patterns,
    std::string_view context )
{
    for( const auto& pattern : patterns )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            !absl::StrContains( deck, pattern ), "[Test] ", context,
            " deck should not contain ", pattern );
    }
}

void test_poromechanics()
{
    const auto model = poroelastic_cube();
    const auto problem = poromechanics_problem( model );
    geode::BRepGeosSimulator{}.write_inputs( model, problem, "poromechanics" );
    const auto deck = read_file( "poromechanics/poromechanics_simulation.xml" );
    check_deck_patterns( deck,
        { "<SinglePhasePoromechanics", "name=\"poromechanics\"",
            "solidSolverName=\"mechanics\"", "flowSolverName=\"flow\"",
            "<SolidMechanicsLagrangianFEM", "<SinglePhaseFVM",
            "<FiniteElementSpace", "<TwoPointFluxApproximation",
            "<PorousElasticIsotropic", "solidModelName=\"solid\"",
            "<BiotPorosity", "defaultGrainBulkModulus=",
            "porosity_0_grainBulkModulus", "solid_density", "solid_stress",
            "preconditionerType=\"mgr\"", "objectPath=\"nodeManager\"",
            "fieldName=\"pressure\"", "target=\"/Solvers/poromechanics\"" },
        "Poromechanics" );
    check_absent_patterns( deck,
        { "PressurePorosity", "nullSolid",
            "CompressibleSolidConstantPermeability", "isThermal" },
        "Poromechanics" );
    const auto vtu = std::string{ "poromechanics/poromechanics.vtu" };
    geode::OpenGeodeGeosciencesIOModelException::test(
        absl::c_linear_search(
            read_vtu_cell_values< double >( vtu, "grain_bulk_modulus" ),
            BULK_MODULUS / ( 1. - BIOT_COEFFICIENT ) ),
        "[Test] Grain bulk modulus missing in the exported mesh" );
    // No initial stress: zero total stress, the solid carries b.p
    const auto shift = BIOT_COEFFICIENT * INITIAL_PRESSURE;
    check_tensor_exported( read_vtu_tensors( vtu, "initial_stress_tensor" ),
        { shift, shift, shift, 0., 0., 0. }, "Poromechanics" );
}

void test_poromechanics_initial_stress()
{
    auto model = poroelastic_cube();
    add_block_property( model, geode::PHYSICAL_PROPERTY_NAME::initial_stress,
        "initial_stress", KIRSCH_STRESS );
    const auto problem = poromechanics_problem( model );
    geode::BRepGeosSimulator{}.write_inputs(
        model, problem, "poro_initial_stress" );
    // Total compressions plus b.p, in GEOS tension positive convention
    const auto shift = BIOT_COEFFICIENT * INITIAL_PRESSURE;
    check_tensor_exported(
        read_vtu_tensors( "poro_initial_stress/poro_initial_stress.vtu",
            "initial_stress_tensor" ),
        { shift - KIRSCH_STRESS[0], shift - KIRSCH_STRESS[1],
            shift - KIRSCH_STRESS[2], 0., 0., 0. },
        "Poromechanics initial stress" );
}

void test_thermal_poromechanics()
{
    auto model = poroelastic_cube();
    add_block_property( model,
        geode::PHYSICAL_PROPERTY_NAME::thermal_expansion_coefficient,
        "thermal_expansion", THERMAL_EXPANSION );
    add_boundary_condition< geode::ConstantAttribute >( model,
        boundary_surfaces( model, 2, true ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_temperature, "temperature",
        330. );
    auto problem = poromechanics_problem( model );
    geode::PhysicalProblemBuilder builder{ problem };
    builder.set_thermal( geode::ThermalParameters{ 300. } );
    auto rock = poroelastic_material();
    rock.thermal = geode::RockThermalProperties{ 2e6, { 2.5, 2.5, 2.5 } };
    builder.set_material( problem.materials().begin()->first, rock );
    geode::BRepGeosSimulator{}.write_inputs(
        model, problem, "thermal_poromechanics" );
    // GEOS imports a VTU array once: the porosity reads a copy
    check_deck_patterns(
        read_file(
            "thermal_poromechanics/thermal_poromechanics_simulation.xml" ),
        { "isThermal=\"1\"", "solidInternalEnergyModelName=\"rockEnergy_rock\"",
            "thermalCond_rock", "defaultDrainedLinearTEC=",
            "defaultPorosityTEC=", "thermal_expansion, ",
            "thermal_expansion_porosity_0_thermalExpansionCoefficient",
            "solid_thermalExpansionCoefficient",
            "porosity_0_thermalExpansionCoefficient" },
        "Thermal poromechanics" );
}

void test_multiphase_poromechanics()
{
    auto model = poroelastic_cube();
    const auto top = boundary_surfaces( model, 2, true );
    for( const auto& [property, name, fraction] :
        { std::tuple{ geode::PHYSICAL_PROPERTY_NAME::boundary_oil_fraction,
              "oil", 0.9995 },
            std::tuple{ geode::PHYSICAL_PROPERTY_NAME::boundary_gas_fraction,
                "gas", 0. },
            std::tuple{ geode::PHYSICAL_PROPERTY_NAME::boundary_water_fraction,
                "water", 0.0005 } } )
    {
        add_boundary_condition< geode::ConstantAttribute >(
            model, top, property, name, fraction );
    }
    auto problem = spe10_problem( model );
    geode::PhysicalProblemBuilder builder{ problem };
    builder.set_solid_mechanics( geode::SolidMechanics{} );
    auto material = spe10_material( "reservoir", 0. );
    material.reference_pressure = 0;
    material.porosity = 0.2;
    material.permeability = std::array< double, 3 >{ 1e-13, 1e-13, 1e-13 };
    builder.set_material( problem.materials().begin()->first, material );
    geode::BRepGeosSimulator{}.write_inputs(
        model, problem, "multiphase_poromechanics" );
    const auto deck = read_file(
        "multiphase_poromechanics/multiphase_poromechanics_simulation.xml" );
    check_deck_patterns( deck,
        { "<MultiphasePoromechanics", "<CompositionalMultiphaseFVM",
            "<PorousElasticIsotropic", "relperm_reservoir", "<BiotPorosity" },
        "Multiphase poromechanics" );
}

void test_poromechanics_failures()
{
    {
        auto model = poroelastic_cube();
        auto problem = poromechanics_problem( model );
        auto rock = poroelastic_material();
        rock.pore_compressibility = 1e-9;
        geode::PhysicalProblemBuilder{ problem }.set_material(
            problem.materials().begin()->first, rock );
        check_export_failure(
            model, problem, "must be 0 with solid mechanics" );
    }
    {
        auto model = poroelastic_cube();
        add_block_property( model,
            geode::PHYSICAL_PROPERTY_NAME::biot_coefficient, "biot_too_high",
            1.5 );
        check_export_failure( model, poromechanics_problem( model ),
            "biot_coefficient: values outside (0, 1]" );
    }
    {
        auto model = poroelastic_cube();
        add_block_property(
            model, geode::PHYSICAL_PROPERTY_NAME::density, "density", 2400. );
        check_export_failure( model, poromechanics_problem( model ),
            "bulk density of solid mechanics" );
    }
    {
        auto model = poroelastic_cube();
        auto problem = poromechanics_problem( model );
        geode::PhysicalProblemBuilder builder{ problem };
        builder.set_thermal( geode::ThermalParameters{ 300. } );
        auto rock = poroelastic_material();
        rock.thermal = geode::RockThermalProperties{ 2e6, { 2.5, 2.5, 2.5 } };
        builder.set_material( problem.materials().begin()->first, rock );
        check_export_failure(
            model, problem, "thermal_expansion_coefficient: missing" );
        add_block_property( model,
            geode::PHYSICAL_PROPERTY_NAME::thermal_expansion_coefficient,
            "thermal_expansion", THERMAL_EXPANSION );
        check_export_failure(
            model, problem, "pressures need a boundary temperature" );
    }
}

geode::BRep tetrahedra_brep(
    geode::index_t nb_blocks, const geode::Point3D& origin )
{
    geode::BRep model;
    geode::BRepBuilder builder{ model };
    builder.create_unique_vertices( 4 * nb_blocks );
    for( const auto block_id : geode::Range{ nb_blocks } )
    {
        const auto& block = model.block( builder.add_block(
            geode::OpenGeodeTetrahedralSolid3D::impl_name_static() ) );
        auto mesh_builder =
            builder.block_mesh_builder< geode::TetrahedralSolid3D >( block );
        auto x = origin.value( 0 ) + 2. * block_id;
        mesh_builder->create_point(
            geode::Point3D{ { x, origin.value( 1 ), origin.value( 2 ) } } );
        mesh_builder->create_point( geode::Point3D{
            { x + 1., origin.value( 1 ), origin.value( 2 ) } } );
        mesh_builder->create_point( geode::Point3D{
            { x, origin.value( 1 ) + 1., origin.value( 2 ) } } );
        mesh_builder->create_point( geode::Point3D{
            { x, origin.value( 1 ), origin.value( 2 ) + 1. } } );
        mesh_builder->create_tetrahedron( { 0, 1, 2, 3 } );
        for( const auto vertex : geode::LRange{ 4 } )
        {
            builder.set_unique_vertex(
                { block.component_id(), vertex }, 4 * block_id + vertex );
        }
    }
    return model;
}

template < template < typename > class Attribute, typename T >
geode::uuid add_block_property( geode::BRep& model,
    geode::PHYSICAL_PROPERTY_NAME property,
    std::string_view name,
    absl::Span< const T > block_values )
{
    const geode::uuid attribute_id;
    geode::index_t block_id{ 0 };
    for( const auto& block : model.blocks() )
    {
        geode::AttributeValues< T > values;
        values.default_value = block_values[block_id++];
        block.mesh()
            .polyhedron_attribute_manager()
            .create_attribute< Attribute, T >( name, attribute_id, values, {} );
    }
    geode::BRepBuilder{ model }.set_physical_property(
        property, geode::Block3D::component_type_static(), attribute_id );
    return attribute_id;
}

template < typename T >
std::vector< T > vtu_cell_values(
    std::string_view filename, std::string_view attribute_name )
{
    const auto solid = geode::load_one(
        geode::load_tetrahedral_solid< 3 >( filename ), filename );
    const auto& manager = solid->polyhedron_attribute_manager();
    const auto ids = manager.attribute_ids_matching_name( attribute_name );
    geode::OpenGeodeGeosciencesIOModelException::test(
        ids.has_value() && ids->size() == 1, "[Test] No attribute ",
        attribute_name, " in ", filename );
    const auto attribute =
        manager.find_read_only_attribute< T >( ids->front() );
    std::vector< T > values;
    for( const auto polyhedron : geode::Range{ solid->nb_polyhedra() } )
    {
        values.push_back( attribute->value( polyhedron ) );
    }
    return values;
}

void test_constant_block_properties()
{
    auto model = tetrahedra_brep( 3, geode::Point3D{ { 0., 0., 0. } } );
    const std::array< double, 3 > porosities{ 0.1, 0.2, 0.3 };
    add_block_property< geode::ConstantAttribute, double >(
        model, geode::PHYSICAL_PROPERTY_NAME::porosity, "poro", porosities );
    geode::BRepGeosSimulator{}.write_inputs(
        model, block_properties_problem( true, false ), "constant_blocks" );
    const auto values = vtu_cell_values< double >(
        "constant_blocks/constant_blocks.vtu", "poro" );
    geode::OpenGeodeGeosciencesIOModelException::test(
        values.size() == porosities.size(),
        "[Test] Wrong number of exported cells" );
    for( const auto block : geode::Indices{ porosities } )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            values[block] == porosities[block],
            "[Test] Wrong porosity exported for Block ", block, ": ",
            values[block] );
    }
}

void test_structural_model_block_without_unit()
{
    geode::StructuralModel model{ tetrahedra_brep(
        3, geode::Point3D{ { 0., 0., 0. } } ) };
    geode::StructuralModelBuilder builder{ model };
    const auto& unit =
        model.stratigraphic_unit( builder.add_stratigraphic_unit() );
    std::vector< geode::uuid > block_ids;
    for( const auto& block : model.blocks() )
    {
        block_ids.push_back( block.id() );
    }
    builder.add_block_in_stratigraphic_unit(
        model.block( block_ids[0] ), unit );
    builder.add_block_in_stratigraphic_unit(
        model.block( block_ids[2] ), unit );
    geode::StructuralModelGeosSimulator{}.write_inputs(
        model, single_phase_problem(), "unit_regions" );
    const auto regions = vtu_cell_values< geode::index_t >(
        "unit_regions/unit_regions.vtu", "attribute" );
    geode::OpenGeodeGeosciencesIOModelException::test(
        regions == std::vector< geode::index_t >{ 0, 1, 0 },
        "[Test] Wrong regions for a StructuralModel Block in no "
        "StratigraphicUnit" );
}

void test_structural_model_block_in_two_units()
{
    geode::StructuralModel model{ tetrahedra_brep(
        2, geode::Point3D{ { 0., 0., 0. } } ) };
    geode::StructuralModelBuilder builder{ model };
    const auto& first_unit =
        model.stratigraphic_unit( builder.add_stratigraphic_unit() );
    const auto& second_unit =
        model.stratigraphic_unit( builder.add_stratigraphic_unit() );
    std::vector< geode::uuid > block_ids;
    for( const auto& block : model.blocks() )
    {
        block_ids.push_back( block.id() );
    }
    builder.add_block_in_stratigraphic_unit(
        model.block( block_ids[0] ), first_unit );
    builder.add_block_in_stratigraphic_unit(
        model.block( block_ids[0] ), second_unit );
    builder.add_block_in_stratigraphic_unit(
        model.block( block_ids[1] ), second_unit );
    std::vector< geode::uuid > unit_ids;
    for( const auto& unit : model.stratigraphic_units() )
    {
        unit_ids.push_back( unit.id() );
    }
    geode::StructuralModelGeosSimulator{}.write_inputs(
        model, single_phase_problem(), "two_units" );
    const auto regions = vtu_cell_values< geode::index_t >(
        "two_units/two_units.vtu", "attribute" );
    const auto first_region = unit_ids.front() == first_unit.id() ? 0u : 1u;
    geode::OpenGeodeGeosciencesIOModelException::test(
        regions.size() == 2 && regions[1] == ( first_region == 0 ? 1u : 0u )
            && ( regions[0] == 0 || regions[0] == 1 ),
        "[Test] Wrong regions for a Block in two StratigraphicUnits" );
}

std::unique_ptr< geode::PointSet3D > well_points(
    absl::Span< const geode::Point3D > points )
{
    auto point_set = geode::PointSet3D::create(
        geode::OpenGeodePointSet3D::impl_name_static() );
    auto builder = geode::PointSetBuilder3D::create( *point_set );
    for( const auto& point : points )
    {
        builder->create_point( point );
    }
    return point_set;
}

std::array< double, 3 > box_corner(
    std::string_view xml, std::string_view well, std::string_view corner )
{
    const auto box = xml.find( absl::StrCat( "name=\"", well, "\"" ) );
    geode::OpenGeodeGeosciencesIOModelException::test(
        box != std::string_view::npos, "[Test] No Box for well ", well );
    const auto start =
        xml.find( absl::StrCat( corner, "=\"{" ), box ) + corner.size() + 3;
    std::string values{ xml.substr( start, xml.find( '}', start ) - start ) };
    absl::c_replace( values, ',', ' ' );
    std::istringstream stream{ values };
    std::array< double, 3 > coordinates;
    for( auto& coordinate : coordinates )
    {
        stream >> coordinate;
    }
    return coordinates;
}

void test_well_perforation_boxes()
{
    static constexpr double BOX_TOLERANCE{ 1e-3 };
    const geode::Point3D origin{ { 512345.67, 6234567.89, -2000. } };
    auto model = tetrahedra_brep( 2, origin );
    const auto inside =
        well_points( { origin + geode::Point3D{ { 2.2, 0.2, 0.2 } } } );
    // In the bounding box of the first tetrahedron but outside of it
    const auto outside =
        well_points( { origin + geode::Point3D{ { 0.9, 0.9, 0.9 } } } );
    geode::BRepGeosSimulator simulator;
    simulator.add_well_perforations( *inside, "inside" );
    simulator.add_well_perforations( *outside, "outside" );
    {
        const geode::test::EveryOperationEvent every_event;
        {
            geode::ProgressLogger operation{ geode::ProgressLogger::root,
                geode::Logger::LEVEL::info, "Test operation", 1 };
            simulator.write_inputs(
                model, single_phase_problem(), "large_coordinates" );
            operation.increment();
        }
        // The well files are written after the last cancellation point of
        // the export: no logger may be opened for them.
        for( const auto& operation : geode::test::RecordingClient::take() )
        {
            geode::OpenGeodeGeosciencesIOModelException::test(
                absl::c_none_of( operation.loggers,
                    []( const geode::ProgressNode& logger ) {
                        return absl::StartsWith( logger.message, "Saving " );
                    } ),
                "[Test] Well files should be written without progress "
                "logger" );
        }
    }
    const auto xml =
        read_file( "large_coordinates/large_coordinates_simulation.xml" );
    geode::OpenGeodeGeosciencesIOModelException::test(
        count_occurrences( xml, "<Box" ) == 1,
        "[Test] Only the well inside the model should have a Box" );
    const auto min = box_corner( xml, "inside", "xMin" );
    const auto max = box_corner( xml, "inside", "xMax" );
    const std::array< double, 3 > expected_min{ origin.value( 0 ) + 2.,
        origin.value( 1 ), origin.value( 2 ) };
    for( const auto axis : geode::LRange{ 3 } )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            std::fabs( min[axis] - expected_min[axis] ) < BOX_TOLERANCE
                && std::fabs( max[axis] - expected_min[axis] - 1. )
                       < BOX_TOLERANCE,
            "[Test] Wrong well Box coordinate along axis ", axis, ": ",
            min[axis], " ", max[axis] );
    }
}

void add_triangle_surface( geode::BRep& model,
    const std::array< std::pair< geode::index_t, geode::index_t >, 3 >&
        block_vertices )
{
    std::vector< geode::uuid > block_ids;
    for( const auto& block : model.blocks() )
    {
        block_ids.push_back( block.id() );
    }
    geode::BRepBuilder builder{ model };
    const auto& surface = model.surface( builder.add_surface(
        geode::OpenGeodeTriangulatedSurface3D::impl_name_static() ) );
    auto mesh_builder =
        builder.surface_mesh_builder< geode::TriangulatedSurface3D >( surface );
    for( const auto vertex : geode::LRange{ 3 } )
    {
        const auto& [block, block_vertex] = block_vertices[vertex];
        const auto& block_mesh = model.block( block_ids[block] ).mesh();
        mesh_builder->create_point( block_mesh.point( block_vertex ) );
        builder.set_unique_vertex( { surface.component_id(), vertex },
            model.unique_vertex(
                { model.block( block_ids[block] ).component_id(),
                    block_vertex } ) );
    }
    mesh_builder->create_triangle( { 0, 1, 2 } );
}

void test_boundary_condition_scale_precision()
{
    auto model = tetrahedra_brep( 1, geode::Point3D{ { 0., 0., 0. } } );
    add_triangle_surface( model, { { { 0, 0 }, { 0, 1 }, { 0, 2 } } } );
    std::vector< geode::uuid > surfaces;
    for( const auto& surface : model.surfaces() )
    {
        surfaces.push_back( surface.id() );
    }
    const auto pressure = 1e7 / 3.;
    add_boundary_condition< geode::ConstantAttribute >( model, surfaces,
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, "pressure",
        pressure );
    geode::BRepGeosSimulator{}.write_inputs(
        model, single_phase_problem(), "scale_precision" );
    const auto xml =
        read_file( "scale_precision/scale_precision_simulation.xml" );
    const auto start =
        xml.find( "scale=\"", xml.find( "name=\"boundaryPressure" ) ) + 7;
    const auto scale = std::stod( xml.substr( start ) );
    geode::OpenGeodeGeosciencesIOModelException::test( scale == pressure,
        "[Test] Boundary condition scale is not exact: ", scale );
}

void test_regular_grid_blocks()
{
    geode::BRep model;
    geode::BRepBuilder builder{ model };
    const auto& block = model.block( builder.add_block(
        geode::OpenGeodeRegularGrid3D::impl_name_static() ) );
    builder.block_mesh_builder< geode::RegularGrid3D >( block )
        ->initialize_grid( geode::Point3D{ { 0., 0., 0. } }, { 1, 1, 1 }, 1. );
    const auto nb_vertices = block.mesh().nb_vertices();
    builder.create_unique_vertices( nb_vertices );
    for( const auto vertex : geode::Range{ nb_vertices } )
    {
        builder.set_unique_vertex( { block.component_id(), vertex }, vertex );
    }
    try
    {
        geode::BRepGeosSimulator{}.write_inputs(
            model, single_phase_problem(), "regular_grid" );
    }
    catch( const geode::OpenGeodeException& exception )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            absl::StrContains( exception.what(),
                "all Blocks are RegularGrids, GEOS needs an unstructured "
                "mesh" ),
            "[Test] Wrong exception for RegularGrid Blocks: ",
            exception.what() );
        return;
    }
    geode::OpenGeodeGeosciencesIOModelException::test(
        false, "[Test] Export of RegularGrid Blocks should throw" );
}

std::vector< std::string > xml_list(
    std::string_view xml, std::string_view attribute )
{
    const auto start = xml.find( absl::StrCat( attribute, "=\"{ " ) );
    geode::OpenGeodeGeosciencesIOModelException::test(
        start != std::string_view::npos, "[Test] No ", attribute, " in XML" );
    const auto first = start + attribute.size() + 4;
    return absl::StrSplit(
        xml.substr( first, xml.find( " }", first ) - first ), ", " );
}

void test_property_names_clash()
{
    auto model = tetrahedra_brep( 2, geode::Point3D{ { 0., 0., 0. } } );
    const std::array< double, 2 > porosities{ 0.1, 0.2 };
    const std::array< double, 2 > permeabilities{ 10., 20. };
    add_block_property< geode::VariableAttribute, double >( model,
        geode::PHYSICAL_PROPERTY_NAME::porosity, "attribute", porosities );
    add_block_property< geode::VariableAttribute, double >( model,
        geode::PHYSICAL_PROPERTY_NAME::permeability, "attribute",
        permeabilities );
    geode::BRepGeosSimulator{}.write_inputs(
        model, block_properties_problem( true, true ), "names_clash" );
    const auto xml = read_file( "names_clash/names_clash_simulation.xml" );
    const auto vtu_names = xml_list( xml, "fieldsToImport" );
    const auto geos_names = xml_list( xml, "fieldNamesInGEOS" );
    geode::OpenGeodeGeosciencesIOModelException::test(
        vtu_names.size() == 2 && geos_names.size() == 2,
        "[Test] Wrong number of imported fields" );
    for( const auto field : geode::LRange{ 2 } )
    {
        const auto values = vtu_cell_values< double >(
            "names_clash/names_clash.vtu", vtu_names[field] );
        const auto& expected =
            absl::EndsWith( geos_names[field], "_referencePorosity" )
                ? porosities
                : permeabilities;
        geode::OpenGeodeGeosciencesIOModelException::test(
            values.size() == 2 && values[0] == expected[0]
                && values[1] == expected[1],
            "[Test] Wrong values for field ", vtu_names[field] );
    }
}

void check_nb_vtu_cells(
    const geode::BRep& model, std::string_view name, geode::index_t nb_cells )
{
    geode::BRepGeosSimulator{}.write_inputs(
        model, single_phase_problem(), name );
    const auto vtu = read_file( absl::StrCat( name, "/", name, ".vtu" ) );
    geode::OpenGeodeGeosciencesIOModelException::test(
        count_occurrences(
            vtu, absl::StrCat( "NumberOfCells=\"", nb_cells, "\"" ) )
            == 1,
        "[Test] Wrong number of cells in ", name, ".vtu" );
}

void test_surface_polygons_not_on_solid_facets()
{
    auto model = tetrahedra_brep( 2, geode::Point3D{ { 0., 0., 0. } } );
    add_triangle_surface( model, { { { 0, 0 }, { 0, 1 }, { 0, 2 } } } );
    check_nb_vtu_cells( model, "surface_facet", 3 );
    add_triangle_surface( model, { { { 0, 1 }, { 0, 2 }, { 1, 0 } } } );
    // Only the Surface polygons on solid facets should be exported
    check_nb_vtu_cells( model, "surface_not_facet", 3 );
}

void test_run_twice()
{
    auto model = tetrahedra_brep( 2, geode::Point3D{ { 0., 0., 0. } } );
    add_triangle_surface( model, { { { 0, 0 }, { 0, 1 }, { 0, 2 } } } );
    const std::array< double, 2 > porosities{ 0.1, 0.2 };
    add_block_property< geode::ConstantAttribute, double >(
        model, geode::PHYSICAL_PROPERTY_NAME::porosity, "poro", porosities );
    std::vector< geode::uuid > surfaces;
    for( const auto& surface : model.surfaces() )
    {
        surfaces.push_back( surface.id() );
    }
    add_boundary_condition< geode::ConstantAttribute >( model, surfaces,
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, "pressure", 1e7 );
    const auto problem = block_properties_problem( true, false );
    const geode::BRepGeosSimulator simulator;
    simulator.write_inputs( model, problem, "run_twice" );
    simulator.write_inputs( model, problem, "run_twice" );
    const auto xml = read_file( "run_twice/run_twice_simulation.xml" );
    const auto vtu = read_file( "run_twice/run_twice.vtu" );
    geode::OpenGeodeGeosciencesIOModelException::test(
        count_occurrences( xml, "objectPath=\"faceManager\"" ) == 1
            && xml_list( xml, "fieldsToImport" ).size() == 1
            && count_occurrences( vtu, "NumberOfCells=\"3\"" ) == 1,
        "[Test] Writing the inputs twice should give the same files" );
}

void test_output_directories()
{
    const auto model = tetrahedra_brep( 1, geode::Point3D{ { 0., 0., 0. } } );
    const auto problem = single_phase_problem();
    const geode::BRepGeosSimulator simulator;
    simulator.write_inputs( model, problem, "trailing_slash/" );
    simulator.write_inputs( model, problem, "nested/./directory" );
    for( const auto& file : { "trailing_slash/trailing_slash_simulation.xml",
             "trailing_slash/trailing_slash.vtu",
             "nested/directory/directory_simulation.xml",
             "nested/directory/directory.vtu" } )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            std::filesystem::exists( file ), "[Test] Missing file ", file );
    }
}

geode::BRep hexahedra_brep()
{
    geode::BRep model;
    geode::BRepBuilder builder{ model };
    const std::array< geode::Point3D, 6 > bottom_points{
        geode::Point3D{ { 0., 0., 0. } }, geode::Point3D{ { 1., 0., 0. } },
        geode::Point3D{ { 1., 1., 0. } }, geode::Point3D{ { 0., 1., 0. } },
        geode::Point3D{ { 9., 0., 0. } }, geode::Point3D{ { 9., 0.01, 0. } }
    };
    builder.create_unique_vertices( 12 );
    const auto& block = model.block( builder.add_block(
        geode::OpenGeodeHybridSolid3D::impl_name_static() ) );
    auto block_builder =
        builder.block_mesh_builder< geode::HybridSolid3D >( block );
    for( const auto z : { 0., 1. } )
    {
        for( const auto& point : bottom_points )
        {
            block_builder->create_point(
                geode::Point3D{ { point.value( 0 ), point.value( 1 ), z } } );
        }
    }
    block_builder->create_hexahedron( { 0, 1, 2, 3, 6, 7, 8, 9 } );
    block_builder->create_hexahedron( { 1, 4, 5, 2, 7, 10, 11, 8 } );
    for( const auto vertex : geode::Range{ 12 } )
    {
        builder.set_unique_vertex( { block.component_id(), vertex }, vertex );
    }
    const auto& surface = model.surface( builder.add_surface(
        geode::OpenGeodePolygonalSurface3D::impl_name_static() ) );
    auto surface_builder =
        builder.surface_mesh_builder< geode::PolygonalSurface3D >( surface );
    for( const auto vertex : geode::Indices{ bottom_points } )
    {
        surface_builder->create_point( bottom_points[vertex] );
        builder.set_unique_vertex( { surface.component_id(), vertex }, vertex );
    }
    surface_builder->create_polygon( { 0, 1, 2, 3 } );
    surface_builder->create_polygon( { 1, 4, 5, 2 } );
    return model;
}

void test_boundary_table_face_centers()
{
    auto model = hexahedra_brep();
    std::vector< geode::uuid > surfaces;
    for( const auto& surface : model.surfaces() )
    {
        surfaces.push_back( surface.id() );
    }
    const auto attribute_id =
        add_boundary_condition< geode::VariableAttribute >( model, surfaces,
            geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, "pressure", 1e7 );
    model.surface( surfaces.front() )
        .mesh()
        .polygon_attribute_manager()
        .find_attribute< geode::VariableAttribute, double >( attribute_id )
        ->set_value( 1, 2e7 );
    geode::BRepGeosSimulator{}.write_inputs(
        model, single_phase_problem(), "face_centers" );
    const auto x_coordinates =
        read_table_values( absl::StrCat( "face_centers/boundary_tables/surface",
            model.nb_blocks(), "_xlin.geos" ) );
    // GEOS faceCenter is the area weighted centroid of the face
    static constexpr double FIRST_AREA{ 0.08 };
    static constexpr double SECOND_AREA{ 8. };
    const auto quad_center = ( FIRST_AREA * 19. / 3. + SECOND_AREA * 11. / 3. )
                             / ( FIRST_AREA + SECOND_AREA );
    static constexpr double CENTER_TOLERANCE{ 1e-9 };
    geode::OpenGeodeGeosciencesIOModelException::test(
        x_coordinates.size() == 2 && x_coordinates[0] == 0.5
            && std::fabs( x_coordinates[1] - quad_center ) < CENTER_TOLERANCE,
        "[Test] Boundary table coordinates are not the face centers" );
}

void test_property_missing_on_block()
{
    auto model = tetrahedra_brep( 2, geode::Point3D{ { 0., 0., 0. } } );
    const geode::uuid attribute_id;
    geode::AttributeValues< double > values;
    values.default_value = 0.1;
    for( const auto& block : model.blocks() )
    {
        block.mesh()
            .polyhedron_attribute_manager()
            .create_attribute< geode::VariableAttribute, double >(
                "poro", attribute_id, values, {} );
        break;
    }
    geode::BRepBuilder{ model }.set_physical_property(
        geode::PHYSICAL_PROPERTY_NAME::porosity,
        geode::Block3D::component_type_static(), attribute_id );
    const auto report = geode::BRepGeosSimulator{}.check(
        model, block_properties_problem( true, false ) );
    geode::OpenGeodeGeosciencesIOModelException::test(
        absl::c_any_of( report.issues(),
            []( const geode::SimulationIssue& issue ) {
                return issue.is_error() && issue.subject == "porosity";
            } ),
        "[Test] A property missing on a Block should be refused: ",
        report.string() );
}

void test_names_in_geos_lists()
{
    auto model = tetrahedra_brep( 1, geode::Point3D{ { 0., 0., 0. } } );
    const std::array< double, 1 > porosities{ 0.1 };
    add_block_property< geode::ConstantAttribute, double >( model,
        geode::PHYSICAL_PROPERTY_NAME::porosity, "rock {poro, eff}",
        porosities );
    const auto well = well_points( { geode::Point3D{ { 0.1, 0.1, 0.1 } } } );
    geode::BRepGeosSimulator simulator;
    try
    {
        simulator.add_well_perforations( *well, "well, 1" );
        geode::OpenGeodeGeosciencesIOModelException::test(
            false, "[Test] A well name with a comma should be rejected" );
    }
    catch( const geode::OpenGeodeException& exception )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            std::string_view{ exception.what() }.find( "[GeosSimulator]" )
                != std::string_view::npos,
            "[Test] Wrong exception for a well name with a comma: ",
            exception.what() );
    }
    simulator.write_inputs(
        model, block_properties_problem( true, false ), "list_names" );
    const auto xml = read_file( "list_names/list_names_simulation.xml" );
    const auto fields = xml_list( xml, "fieldsToImport" );
    geode::OpenGeodeGeosciencesIOModelException::test(
        fields.size() == 1 && fields.front() == "rock__poro__eff_",
        "[Test] Wrong exported name for a property with separators" );
    const auto values = vtu_cell_values< double >(
        "list_names/list_names.vtu", fields.front() );
    geode::OpenGeodeGeosciencesIOModelException::test(
        values.size() == 1 && values.front() == porosities.front(),
        "[Test] Wrong values for a property with separators" );
}

void test_source_well_outside_model()
{
    const auto model_filename = absl::StrCat(
        geode::DATA_PATH, "grid_geos_with_physical_properties.og_brep" );
    auto model =
        geode::load_one( geode::load_brep( model_filename ), model_filename );
    add_spe10_reference_boundary_conditions( model );
    const auto problem = spe10_reference_problem( model );
    // The source term well has no perforation inside the model
    const auto source = vertical_well( -1000., -1000. );
    const auto sink = vertical_well( 3.048, 1.524 );
    geode::BRepGeosSimulator simulator;
    simulator.add_well_perforations( *source, "source" );
    simulator.add_well_perforations( *sink, "sink1" );
    simulator.write_inputs( model, problem, "source_outside" );
    const auto deck =
        read_file( "source_outside/source_outside_simulation.xml" );
    geode::OpenGeodeGeosciencesIOModelException::test(
        !absl::StrContains( deck, "{ source }" )
            && !absl::StrContains( deck, "<SourceFlux" )
            && count_occurrences( deck, "<Box" ) == 1,
        "[Test] The source term of a well outside the model should be "
        "skipped" );
}

pugi::xml_document load_deck( const std::string& filename )
{
    pugi::xml_document deck;
    geode::OpenGeodeGeosciencesIOModelException::test(
        deck.load_file( filename.c_str() ), "[Test] Cannot read ", filename );
    return deck;
}

pugi::xml_node deck_node( const pugi::xml_document& deck,
    std::string_view element,
    std::string_view name )
{
    return deck
        .select_node(
            absl::StrCat( "//", element, "[@name='", name, "']" ).c_str() )
        .node();
}

std::vector< double > deck_list( const pugi::xml_attribute& attribute )
{
    std::vector< double > values;
    for( const auto token : absl::StrSplit(
             attribute.value(), absl::ByAnyChar( "{}, " ), absl::SkipEmpty() ) )
    {
        values.push_back( std::stod( std::string{ token } ) );
    }
    return values;
}

bool are_close(
    absl::Span< const double > values, absl::Span< const double > expected )
{
    return values.size() == expected.size()
           && std::equal( values.begin(), values.end(), expected.begin(),
               []( double value, double reference ) {
                   return std::fabs( value - reference )
                          <= 1e-9 * std::fabs( reference );
               } );
}

pugi::xml_document export_rate_schedule( std::string_view name,
    const geode::Schedule& schedule,
    absl::Span< const geode::SourceTerm > sources )
{
    const auto model_filename = absl::StrCat(
        geode::DATA_PATH, "grid_geos_with_physical_properties.og_brep" );
    auto model =
        geode::load_one( geode::load_brep( model_filename ), model_filename );
    add_spe10_reference_boundary_conditions( model );
    auto problem = spe10_reference_problem( model );
    geode::PhysicalProblemBuilder builder{ problem };
    builder.remove_source_term( problem.source_terms().begin()->first );
    builder.set_schedule( schedule );
    builder.set_output( geode::OutputSettings{} );
    for( const auto& source : sources )
    {
        builder.add_source_term( source );
    }
    const auto source = vertical_well( 185.93, 336.8 );
    const auto sink1 = vertical_well( 3.048, 1.524 );
    const auto sink2 = vertical_well( 3.048, 669.036 );
    const auto sink3 = vertical_well( 362.712, 1.524 );
    const auto sink4 = vertical_well( 362.712, 669.036 );
    const auto outside = vertical_well( -1000., -1000. );
    geode::BRepGeosSimulator simulator;
    simulator.add_well_perforations( *source, "source" );
    simulator.add_well_perforations( *sink1, "sink1" );
    simulator.add_well_perforations( *sink2, "sink2" );
    simulator.add_well_perforations( *sink3, "sink3" );
    simulator.add_well_perforations( *sink4, "sink4" );
    simulator.add_well_perforations( *outside, "outside" );
    simulator.write_inputs( model, problem, name );
    return load_deck( absl::StrCat( name, "/", name, "_simulation.xml" ) );
}

void test_source_rate_schedule()
{
    const std::array< geode::SourceTerm, 5 > sources{
        geode::SourceTerm{ "source", "water",
            { { 0., 10. }, { 3e5, 0. }, { 7.5e5, 5. }, { 3e6, 7. } } },
        geode::SourceTerm{ "sink1", "oil", { { 0., -1. }, { 3e5, -2. } } },
        geode::SourceTerm{ "sink2", "oil", { { 0., -4. } } },
        // No rate change, and no cell perforated
        geode::SourceTerm{ "sink3", "oil", { { 0., -3. }, { 1e5, -3. } } },
        geode::SourceTerm{ "outside", "oil", { { 0., -1. }, { 2e5, -2. } } }
    };
    const auto deck = export_rate_schedule(
        "source_schedule", { 0., 2e6, 1e3, 5e5 }, sources );
    const auto check = []( bool condition, std::string_view message ) {
        geode::OpenGeodeGeosciencesIOModelException::test(
            condition, "[Test] Source rate schedule: ", message );
    };
    const auto flux =
        deck_node( deck, "SourceFlux", "sourceFlux_source_water" );
    check(
        flux.attribute( "scale" ).as_double() == -1.
            && std::string_view{ flux.attribute( "component" ).value() } == "1"
            && std::string_view{ flux.attribute( "functionName" ).value() }
                   == "sourceRate_source_water",
        "the flux is the opposite of the rate table" );
    const auto table =
        deck_node( deck, "TableFunction", "sourceRate_source_water" );
    check( std::string_view{ table.attribute( "inputVarNames" ).value() }
                   == "{ time }"
               && std::string_view{ table.attribute( "interpolation" ).value() }
                      == "lower",
        "the table holds each rate until the next time" );
    check( are_close(
               deck_list( table.attribute( "values" ) ), { 10., 0., 5., 7. } ),
        "wrong table rates" );
    check( are_close( deck_list( table.attribute( "coordinates" ) ),
               { 0., 300000.3, 750000.45, 3000001. } ),
        "each rate starts just after its time" );
    const auto constant =
        deck_node( deck, "SourceFlux", "sourceFlux_sink2_oil" );
    check( constant.attribute( "scale" ).as_double() == 4.
               && !constant.attribute( "functionName" )
               && !deck_node( deck, "TableFunction", "sourceRate_sink2_oil" ),
        "a single rate is constant" );

    // Both wells change at 3e5 s, and the change at 3e6 s is after the end
    std::vector< double > event_times;
    for( const auto& event :
        deck.select_nodes( "//Events/SoloEvent[starts-with(@name, "
                           "'rateChange_')][not(@target)]"
                           "[following-sibling::PeriodicEvent[@name="
                           "'solverApplications']]" ) )
    {
        event_times.push_back(
            event.node().attribute( "targetTime" ).as_double() );
    }
    check( event_times == std::vector< double >{ 3e5, 7.5e5 },
        "a time step ends at each rate change of the simulation" );
    check( deck.select_nodes( "//Events/SoloEvent" ).size() == 2,
        "no other event" );
}

// 1e-6 s is lost by rounding at these times
void test_source_rate_large_times()
{
    const std::array< geode::SourceTerm, 1 > sources{ geode::SourceTerm{
        "source", "water", { { 0., 10. }, { 3e10, 0. }, { 3.1e10, 5. } } } };
    const auto deck = export_rate_schedule(
        "source_large_times", { 0., 1e11, 1e6, 1e9 }, sources );
    const auto times =
        deck_list( deck_node( deck, "TableFunction", "sourceRate_source_water" )
                .attribute( "coordinates" ) );
    geode::OpenGeodeGeosciencesIOModelException::test(
        times.size() == 3 && times[1] > 3e10 && times[2] > 3.1e10
            && times[1] < times[2],
        "[Test] The rates should start after large times" );
}

std::vector< geode::RateStep > unit_rates( const std::vector< double >& times )
{
    std::vector< geode::RateStep > rates;
    for( const auto time : times )
    {
        rates.push_back( { time, 1. } );
    }
    return rates;
}

std::vector< double > exported_rate_times( std::string_view name,
    const geode::Schedule& schedule,
    const std::vector< double >& times )
{
    const std::array< geode::SourceTerm, 1 > sources{ geode::SourceTerm{
        "source", "water", unit_rates( times ) } };
    const auto deck = export_rate_schedule( name, schedule, sources );
    return deck_list(
        deck_node( deck, "TableFunction", "sourceRate_source_water" )
            .attribute( "coordinates" ) );
}

// The rate must start well before the end of a stage much shorter than the
// previous one, or than the history before the simulation
void test_source_rate_short_stages()
{
    const auto last = exported_rate_times(
        "source_short_last", { 0., 1e10 + 5000., 1e6, 1e9 }, { 0., 1e10 } );
    geode::OpenGeodeGeosciencesIOModelException::test(
        last.size() == 2 && last[1] > 1e10 && last[1] < 1e10 + 1.,
        "[Test] A short last stage should keep its rate" );
    const auto history = exported_rate_times(
        "source_long_history", { 0., 1e5, 1e3, 1e4 }, { -1e10, -10., 100. } );
    geode::OpenGeodeGeosciencesIOModelException::test(
        history.size() == 3 && history[1] > -10. && history[1] < 0.
            && history[2] > 100. && history[2] < 101.,
        "[Test] A long history should not delay the rates" );
    // Stages of 20 minutes after one million years
    constexpr double START{ 3.15576e13 };
    const auto late = exported_rate_times( "source_late_stages",
        { START, START + 3600., 100., 400. },
        { START, START + 1200., START + 2400. } );
    geode::OpenGeodeGeosciencesIOModelException::test(
        late.size() == 3 && late[1] > START + 1200. && late[1] < START + 1201.
            && late[2] > START + 2400. && late[2] < START + 2401.,
        "[Test] Short stages should be kept at large times" );
}

geode::BRep picasso_with_boundary_pressure()
{
    const auto model_filename =
        absl::StrCat( geode::DATA_PATH, "picasso.og_brep" );
    auto model =
        geode::load_one( geode::load_brep( model_filename ), model_filename );
    add_boundary_condition< geode::ConstantAttribute >( model,
        east_surfaces( model ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, "pressure", 1e7 );
    return model;
}

void test_geos_simulator()
{
    const auto model = picasso_with_boundary_pressure();
    const auto problem = single_phase_problem();
    const geode::BRepGeosSimulator simulator;
    geode::OpenGeodeGeosciencesIOModelException::test(
        absl::c_linear_search(
            simulator.supported_simulations(), "single_phase_flow" ),
        "[Test] The GEOS simulator should support single_phase_flow" );
    const auto report = simulator.check( model, problem );
    geode::OpenGeodeGeosciencesIOModelException::test( report.is_simulable(),
        "[Test] Picasso single-phase should be simulable by GEOS: ",
        report.string() );
    std::filesystem::remove_all( "geos_simulator" );
    simulator.write_inputs( model, problem, "geos_simulator/./picasso_geos/" );
    for( const auto* file : { "geos_simulator/picasso_geos/"
                              "picasso_geos_simulation.xml",
             "geos_simulator/picasso_geos/picasso_geos.vtu" } )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            std::filesystem::exists( file ), "[Test] Missing file ", file );
    }
    const auto deck =
        read_file( "geos_simulator/picasso_geos/picasso_geos_simulation.xml" );
    geode::OpenGeodeGeosciencesIOModelException::test(
        absl::StrContains( deck, "<SinglePhaseFVM" ),
        "[Test] The GEOS simulator should write the problem deck" );
}

void test_geos_simulator_structural_model()
{
    const auto model_filename = absl::StrCat(
        geode::DATA_PATH, "grid_geos_with_physical_properties.og_brep" );
    geode::StructuralModel model{ geode::load_one(
        geode::load_brep( model_filename ), model_filename ) };
    add_spe10_boundary_conditions( model );
    add_spe10_gas_fraction( model );
    geode::StructuralModelBuilder model_builder{ model };
    const auto& unit_id = model_builder.add_stratigraphic_unit();
    const auto& unit = model.stratigraphic_unit( unit_id );
    const auto& unit_block = *model.blocks().begin();
    model_builder.add_block_in_stratigraphic_unit( unit_block, unit );
    auto problem = spe10_problem( model );
    auto unit_material = spe10_material( "unit", 1e-10 );
    unit_material.regions = { unit_block.id() };
    const auto unit_material_id =
        geode::PhysicalProblemBuilder{ problem }.add_material( unit_material );
    const geode::StructuralModelGeosSimulator simulator;
    const auto refused = simulator.check( model, problem );
    geode::OpenGeodeGeosciencesIOModelException::test(
        !refused.is_simulable()
            && absl::StrContains( refused.string(), "instead of its Blocks" ),
        "[Test] A material on a Block merged in a StratigraphicUnit region "
        "should be reported: ",
        refused.string() );
    std::filesystem::remove_all( "geos_simulator_merged" );
    bool has_thrown{ false };
    try
    {
        simulator.write_inputs( model, problem, "geos_simulator_merged" );
    }
    catch( const geode::OpenGeodeException& exception )
    {
        has_thrown =
            absl::StrContains( exception.what(), "instead of its Blocks" );
    }
    geode::OpenGeodeGeosciencesIOModelException::test(
        has_thrown && !std::filesystem::exists( "geos_simulator_merged" ),
        "[Test] A refused StructuralModel problem should not be written" );

    unit_material.regions = { unit_id };
    geode::PhysicalProblemBuilder{ problem }.set_material(
        unit_material_id, unit_material );
    const auto accepted = simulator.check( model, problem );
    geode::OpenGeodeGeosciencesIOModelException::test( accepted.is_simulable(),
        "[Test] A material on the StratigraphicUnit should be simulable: ",
        accepted.string() );
}

void test_geos_simulator_refused()
{
    const auto model = picasso_with_boundary_pressure();
    auto problem = single_phase_problem();
    geode::PhysicalProblemBuilder{ problem }.add_source_term(
        { "W1", "water", { { 0., 1. } } } );
    geode::BRepGeosSimulator simulator;
    const auto report = simulator.check( model, problem );
    geode::OpenGeodeGeosciencesIOModelException::test(
        !report.is_simulable()
            && absl::StrContains(
                report.string(), "Source term on well \"W1\"" ),
        "[Test] A source term on a well not given should be an error: ",
        report.string() );
    std::filesystem::remove_all( "geos_refused" );
    bool has_thrown{ false };
    try
    {
        simulator.write_inputs( model, problem, "geos_refused" );
    }
    catch( const geode::OpenGeodeException& exception )
    {
        has_thrown = exception.type() == geode::OpenGeodeException::TYPE::data
                     && absl::StrContains( exception.what(),
                         "[GeosSimulator] Cannot write the GEOS simulation "
                         "deck." )
                     && absl::StrContains( exception.what(), "W1" );
    }
    geode::OpenGeodeGeosciencesIOModelException::test( has_thrown,
        "[Test] write_inputs should throw a data error with the report" );
    geode::OpenGeodeGeosciencesIOModelException::test(
        !std::filesystem::exists( "geos_refused" ),
        "[Test] A refused problem should create no directory" );

    const auto perforations =
        well_points( { geode::Point3D{ { 1., 1., 1. } } } );
    simulator.add_well_perforations( *perforations, "W1" );
    const auto accepted = simulator.check( model, problem );
    geode::OpenGeodeGeosciencesIOModelException::test( accepted.is_simulable(),
        "[Test] A source term on a given well should be simulable: ",
        accepted.string() );
}

void check_refused_well_name( geode::BRepGeosSimulator& simulator,
    const geode::PointSet3D& points,
    std::string_view name )
{
    bool has_thrown{ false };
    try
    {
        simulator.add_well_perforations( points, name );
    }
    catch( const geode::OpenGeodeException& exception )
    {
        has_thrown =
            exception.type() == geode::OpenGeodeException::TYPE::data
            && absl::StrContains( exception.what(), "[GeosSimulator]" );
    }
    geode::OpenGeodeGeosciencesIOModelException::test(
        has_thrown, "[Test] Well name \"", name, "\" should be refused" );
}

void test_geos_simulator_well_names()
{
    const auto perforations =
        well_points( { geode::Point3D{ { 1., 1., 1. } } } );
    geode::BRepGeosSimulator simulator;
    check_refused_well_name( simulator, *perforations, "" );
    simulator.add_well_perforations( *perforations, "W1" );
    check_refused_well_name( simulator, *perforations, "W1" );
    check_refused_well_name( simulator, *perforations, "well 1" );
    check_refused_well_name( simulator, *perforations, "well,1" );
    check_refused_well_name( simulator, *perforations, "well{1}" );
    simulator.add_well_perforations( *perforations, "W2" );
}

int main()
{
    try
    {
        geode::OpenGeodeGeosciencesIOModelLibrary::initialize();
        geode::test::RecordingClient::register_client();
        test_well_perforation_boxes();
        test_constant_block_properties();
        test_structural_model_block_without_unit();
        test_structural_model_block_in_two_units();
        test_boundary_condition_scale_precision();
        test_regular_grid_blocks();
        test_property_names_clash();
        test_surface_polygons_not_on_solid_facets();
        test_run_twice();
        test_output_directories();
        test_boundary_table_face_centers();
        test_property_missing_on_block();
        test_names_in_geos_lists();
        test_source_well_outside_model();
        test_source_rate_schedule();
        test_source_rate_large_times();
        test_source_rate_short_stages();
        test_uniform_variable_boundary_condition();
        test_variable_boundary_condition();
        test_spe10_reference();
        test_toy_model_thermal();
        test_geos_rules();
        test_geos_simulator_check();
        test_structural_model_regions();
        test_gravity();
        test_tractions();
        test_initial_stress();
        test_shear_stress_only();
        test_layered_initial_stress();
        test_layered_bulk_modulus();
        test_tension_positive();
        test_mechanics_failures();
        test_poromechanics();
        test_poromechanics_initial_stress();
        test_thermal_poromechanics();
        test_multiphase_poromechanics();
        test_poromechanics_failures();
        test_geos_simulator();
        test_geos_simulator_structural_model();
        test_geos_simulator_refused();
        test_geos_simulator_well_names();
        geode::Logger::info( "TEST SUCCESS" );

        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
