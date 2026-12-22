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
#include <functional>
#include <iterator>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <vector>

#include <pugixml.hpp>

#include <absl/algorithm/container.h>
#include <absl/container/flat_hash_set.h>
#include <absl/strings/match.h>
#include <absl/strings/str_cat.h>
#include <absl/strings/str_split.h>

#include <geode/basic/attribute_manager.hpp>
#include <geode/basic/constant_attribute.hpp>
#include <geode/basic/logger.hpp>
#include <geode/basic/range.hpp>
#include <geode/basic/types.hpp>
#include <geode/basic/variable_attribute.hpp>
#include <geode/tests_config.hpp>

#include <geode/geometry/bounding_box.hpp>
#include <geode/geometry/point.hpp>
#include <geode/geometry/vector.hpp>

#include <geode/mesh/builder/hybrid_solid_builder.hpp>
#include <geode/mesh/builder/point_set_builder.hpp>
#include <geode/mesh/builder/polygonal_surface_builder.hpp>
#include <geode/mesh/builder/polyhedral_solid_builder.hpp>
#include <geode/mesh/builder/regular_grid_solid_builder.hpp>
#include <geode/mesh/core/geode/geode_hybrid_solid.hpp>
#include <geode/mesh/core/geode/geode_point_set.hpp>
#include <geode/mesh/core/geode/geode_polygonal_surface.hpp>
#include <geode/mesh/core/geode/geode_polyhedral_solid.hpp>
#include <geode/mesh/core/geode/geode_regular_grid_solid.hpp>
#include <geode/mesh/core/point_set.hpp>
#include <geode/mesh/core/solid_mesh.hpp>
#include <geode/mesh/core/surface_mesh.hpp>

#include <geode/model/helpers/component_mesh_polygons.hpp>
#include <geode/model/helpers/convert_to_mesh.hpp>
#include <geode/model/mixin/core/block.hpp>
#include <geode/model/mixin/core/physical_properties.hpp>
#include <geode/model/mixin/core/surface.hpp>
#include <geode/model/representation/builder/brep_builder.hpp>
#include <geode/model/representation/io/brep_input.hpp>

#include <geode/io/mesh/detail/vtk_crs.hpp>

#include <geode/geosciences/explicit/mixin/core/stratigraphic_unit.hpp>
#include <geode/geosciences/explicit/representation/builder/structural_model_builder.hpp>
#include <geode/geosciences/explicit/representation/core/structural_model.hpp>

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
#include <geode/geosciences/simulation/core/thermal_parameters.hpp>
#include <geode/geosciences/simulation/helpers/simulation_checker.hpp>

#include <geode/geosciences_io/model/common.hpp>
#include <geode/geosciences_io/model/helpers/ogs_simulator.hpp>
#include <geode/geosciences_io/model/internal/ogs_simulation_rules.hpp>
#include <geode/geosciences_io/model/internal/ogs_vtu.hpp>
#include <geode/geosciences_io/model/internal/simulation_regions.hpp>

#include "../progress_operation_recorder.hpp"

namespace
{
    pugi::xml_document load_xml( const std::string& filename )
    {
        pugi::xml_document document;
        const auto result = document.load_file( filename.c_str() );
        geode::OpenGeodeGeosciencesIOModelException::test(
            static_cast< bool >( result ), "[Test] Cannot parse ", filename );
        return document;
    }

    pugi::xml_node data_array( const pugi::xml_document& document,
        std::string_view section,
        std::string_view name )
    {
        const auto xpath =
            absl::StrCat( "//", section, "/DataArray[@Name='", name, "']" );
        return document.select_node( xpath.c_str() ).node();
    }

    std::string text( const pugi::xml_node& node )
    {
        return node.text().as_string();
    }

    void check( bool condition, std::string_view message )
    {
        geode::OpenGeodeGeosciencesIOModelException::test(
            condition, "[Test] ", message );
    }
} // namespace

void test_ogs_mesh_file()
{
    geode::internal::OgsMeshFile mesh;
    mesh.points = { geode::Point3D{ { 0, 0, 0 } },
        geode::Point3D{ { 1, 0, 0 } }, geode::Point3D{ { 1, 1, 0 } },
        geode::Point3D{ { 0, 1, 0 } } };
    mesh.cells = { { 0, 1, 2 }, { 0, 2, 3 } };
    mesh.bulk_node_ids = { 7, 3, 9, 4 };
    mesh.point_arrays.emplace_back(
        "values", std::vector< double >{ 1.5, 2.5, 3.5, 4.5 } );
    geode::internal::save_ogs_mesh_file( "ogs_mesh_file.vtu", mesh );
    const auto document = load_xml( "ogs_mesh_file.vtu" );
    const auto piece = document.select_node( "//Piece" ).node();
    check( piece.attribute( "NumberOfPoints" ).as_uint() == 4,
        "Wrong number of points" );
    check( piece.attribute( "NumberOfCells" ).as_uint() == 2,
        "Wrong number of cells" );
    const auto ids = data_array( document, "PointData", "bulk_node_ids" );
    check( std::string{ ids.attribute( "type" ).value() } == "UInt64",
        "bulk_node_ids must be UInt64" );
    check( text( ids ) == "7 3 9 4", "Wrong bulk_node_ids" );
    const auto values = data_array( document, "PointData", "values" );
    check( std::string{ values.attribute( "type" ).value() } == "Float64",
        "Point arrays must be Float64" );
    check( text( data_array( document, "Cells", "types" ) ) == "5 5",
        "Triangles must be VTK type 5" );
    check( !data_array( document, "CellData", "bulk_element_ids" ),
        "Empty cell id arrays must not be written" );

    geode::internal::OgsMeshFile vertices;
    vertices.points = { geode::Point3D{ { 0.5, 0.5, 0.5 } } };
    vertices.cells = { { 0 } };
    vertices.bulk_node_ids = { 12 };
    geode::internal::save_ogs_mesh_file( "ogs_vertex_file.vtu", vertices );
    const auto vertex_document = load_xml( "ogs_vertex_file.vtu" );
    check( text( data_array( vertex_document, "Cells", "types" ) ) == "1",
        "Single-vertex cells must be VTK type 1" );
}

void test_ogs_structural_model_regions()
{
    const auto model_filename =
        absl::StrCat( geode::DATA_PATH, "picasso.og_brep" );
    geode::StructuralModel model{ geode::load_one(
        geode::load_brep( model_filename ), model_filename ) };
    check( model.nb_blocks() >= 3, "picasso should have 3 Blocks or more" );
    geode::StructuralModelBuilder builder{ model };
    const auto& first_id = builder.add_stratigraphic_unit();
    const auto& second_id = builder.add_stratigraphic_unit();
    std::vector< geode::uuid > first_blocks;
    std::vector< geode::uuid > second_blocks;
    for( const auto& block : model.blocks() )
    {
        if( first_blocks.size() < 2 )
        {
            builder.add_block_in_stratigraphic_unit(
                block, model.stratigraphic_unit( first_id ) );
            first_blocks.push_back( block.id() );
        }
        else if( second_blocks.empty() )
        {
            builder.add_block_in_stratigraphic_unit(
                block, model.stratigraphic_unit( second_id ) );
            second_blocks.push_back( block.id() );
        }
    }
    const auto regions =
        geode::internal::structural_model_block_regions( model );
    check( regions.solid_regions.size() == model.nb_blocks(),
        "One region per Block expected" );
    check( regions.merged_blocks.empty(), "No Block should be merged" );
    const auto check_unit = [&regions]( const geode::uuid& unit,
                                absl::Span< const geode::uuid > blocks ) {
        std::vector< geode::index_t > expected;
        for( const auto& block : blocks )
        {
            expected.push_back( regions.block_regions.at( block ) );
        }
        check( regions.regions_by_uuid.at( unit ) == expected,
            "A unit should map to the regions of its Blocks" );
    };
    check_unit( first_id, first_blocks );
    check_unit( second_id, second_blocks );
}

std::shared_ptr< geode::SinglePhaseFluid > water_fluid( double compressibility )
{
    return std::make_shared< geode::SinglePhaseFluid >(
        std::vector< geode::PHASE >{ geode::PHASE::water },
        std::vector< geode::FluidComponent >{ { "water", 0.018 } }, 1000., 1e-3,
        compressibility, 0., 1e5 );
}

std::shared_ptr< geode::DeadOilFluid > water_oil_fluid(
    std::vector< geode::PHASE > phases )
{
    std::vector< geode::FluidComponent > components;
    std::vector< double > densities;
    std::vector< geode::HydrocarbonPvtTable > tables;
    std::optional< geode::WaterPvt > water;
    for( const auto phase : phases )
    {
        components.push_back(
            { std::string{ geode::phase_name( phase ) }, 0.1 } );
        densities.push_back( 1000. );
        if( phase == geode::PHASE::water )
        {
            water = geode::WaterPvt{ 1e5, 1., 0., 1e-3 };
            continue;
        }
        geode::HydrocarbonPvtTable table;
        table.phase = phase;
        table.pressures = { 1e5, 1e7 };
        table.formation_volume_factors = { 1., 1. };
        table.viscosities = { 1e-3, 1e-3 };
        tables.push_back( std::move( table ) );
    }
    return std::make_shared< geode::DeadOilFluid >( std::move( phases ),
        std::move( components ), std::move( densities ), std::move( tables ),
        water );
}

geode::PhysicalProblem flow_problem( std::shared_ptr< geode::FlowModel > flow,
    std::shared_ptr< geode::FluidModel > fluid )
{
    geode::PhysicalProblem problem;
    geode::PhysicalProblemBuilder builder{ problem };
    flow->set_fluid( std::move( fluid ) );
    builder.set_flow( std::move( flow ) );
    return problem;
}

void test_ogs_rules_process()
{
    using geode::internal::OGS_PROCESS;
    auto single = flow_problem(
        std::make_shared< geode::SinglePhaseFlow >(), water_fluid( 0. ) );
    check( geode::internal::ogs_process( single ) == OGS_PROCESS::liquid_flow,
        "Single-phase flow is LIQUID_FLOW" );
    geode::PhysicalProblemBuilder{ single }.set_thermal(
        geode::ThermalParameters{ 300. } );
    check( geode::internal::ogs_process( single ) == OGS_PROCESS::ht,
        "Thermal single-phase flow is HT" );
    auto two_phase = flow_problem( std::make_shared< geode::MultiphaseFlow >(),
        water_oil_fluid( { geode::PHASE::water, geode::PHASE::oil } ) );
    check( geode::internal::ogs_process( two_phase )
               == OGS_PROCESS::two_phase_flow_pp,
        "Water-oil dead oil is TWOPHASE_FLOW_PP" );
    geode::PhysicalProblemBuilder{ two_phase }.set_thermal(
        geode::ThermalParameters{ 300. } );
    check( !geode::internal::ogs_process( two_phase ),
        "Thermal two-phase flow is not supported" );
    const auto three_phase = flow_problem(
        std::make_shared< geode::MultiphaseFlow >(),
        water_oil_fluid(
            { geode::PHASE::water, geode::PHASE::oil, geode::PHASE::gas } ) );
    check( !geode::internal::ogs_process( three_phase ),
        "Three-phase dead oil is not supported" );
}

void test_ogs_rules_mechanics_process()
{
    using geode::internal::OGS_PROCESS;
    geode::PhysicalProblem mechanics;
    geode::PhysicalProblemBuilder{ mechanics }.set_solid_mechanics(
        geode::SolidMechanics{} );
    check( geode::internal::ogs_process( mechanics )
               == OGS_PROCESS::small_deformation,
        "Mechanics without flow is SMALL_DEFORMATION" );
    auto poromechanics = flow_problem(
        std::make_shared< geode::SinglePhaseFlow >(), water_fluid( 0. ) );
    geode::PhysicalProblemBuilder poromechanics_builder{ poromechanics };
    poromechanics_builder.set_solid_mechanics( geode::SolidMechanics{} );
    check( geode::internal::ogs_process( poromechanics )
               == OGS_PROCESS::hydro_mechanics,
        "Mechanics with single-phase flow is HYDRO_MECHANICS" );
    poromechanics_builder.set_thermal( geode::ThermalParameters{ 300. } );
    check( geode::internal::ogs_process( poromechanics )
               == OGS_PROCESS::thermo_hydro_mechanics,
        "Thermal mechanics with single-phase flow is THERMO_HYDRO_MECHANICS" );
    auto multiphase = flow_problem( std::make_shared< geode::MultiphaseFlow >(),
        water_oil_fluid( { geode::PHASE::water, geode::PHASE::oil } ) );
    geode::PhysicalProblemBuilder{ multiphase }.set_solid_mechanics(
        geode::SolidMechanics{} );
    check( !geode::internal::ogs_process( multiphase ),
        "Mechanics with multiphase flow has no OGS process" );
    check(
        geode::internal::has_temperature( OGS_PROCESS::ht )
            && geode::internal::has_temperature(
                OGS_PROCESS::thermo_hydro_mechanics )
            && !geode::internal::has_temperature( OGS_PROCESS::hydro_mechanics )
            && !geode::internal::has_temperature(
                OGS_PROCESS::small_deformation )
            && !geode::internal::has_temperature( OGS_PROCESS::liquid_flow ),
        "HT and THERMO_HYDRO_MECHANICS have a temperature" );
    check(
        geode::internal::has_displacement( OGS_PROCESS::small_deformation )
            && geode::internal::has_displacement( OGS_PROCESS::hydro_mechanics )
            && geode::internal::has_displacement(
                OGS_PROCESS::thermo_hydro_mechanics )
            && !geode::internal::has_displacement( OGS_PROCESS::ht ),
        "The mechanics processes have a displacement" );
}

void test_ogs_rules_elasticity()
{
    const auto elasticity = geode::internal::ogs_elasticity( { 5e8, 3e8 } );
    check( elasticity.youngs_modulus == 7.5e8,
        "E = 9KG / (3K + G) = 7.5e8 for K 5e8, G 3e8" );
    check( elasticity.poissons_ratio == 0.25,
        "nu = (3K - 2G) / (2 (3K + G)) = 0.25 for K 5e8, G 3e8" );
}

void test_ogs_rules_stress_order()
{
    const auto tensor = geode::internal::ogs_stress_tensor(
        geode::internal::StressTensor{ 1., 2., 3., 4., 5., 6. }, -1. );
    check( tensor == std::array< double, 6 >{ -1., -2., -3., -6., -4., -5. },
        "Our xx yy zz yz xz xy become OGS xx yy zz xy yz xz, times the "
        "factor" );
}

// Volume of the single polyhedron of a HybridSolid
double single_cell_volume( absl::Span< const geode::Point3D > points,
    geode::local_index_t nb_vertices )
{
    auto solid = geode::HybridSolid3D::create();
    auto builder = geode::HybridSolidBuilder3D::create( *solid );
    for( const auto& point : points )
    {
        builder->create_point( point );
    }
    std::vector< geode::index_t > vertices( nb_vertices );
    absl::c_iota( vertices, 0 );
    if( nb_vertices == 8 )
    {
        builder->create_hexahedron( { vertices[0], vertices[1], vertices[2],
            vertices[3], vertices[4], vertices[5], vertices[6], vertices[7] } );
    }
    else if( nb_vertices == 6 )
    {
        builder->create_prism( { vertices[0], vertices[1], vertices[2],
            vertices[3], vertices[4], vertices[5] } );
    }
    else if( nb_vertices == 5 )
    {
        builder->create_pyramid( { vertices[0], vertices[1], vertices[2],
            vertices[3], vertices[4] } );
    }
    else
    {
        builder->create_tetrahedron(
            { vertices[0], vertices[1], vertices[2], vertices[3] } );
    }
    return geode::internal::ogs_cell_volume( *solid, 0 );
}

void test_ogs_rules_cell_volume()
{
    // Planar hexahedron on a quadrilateral of area 1.5, extruded by 1
    std::vector< geode::Point3D > hexahedron;
    for( const double z : { 0., 1. } )
    {
        for( const auto& [x, y] : std::array< std::pair< double, double >, 4 >{
                 { { 1., 0. }, { 1., 1. }, { 0., 2. }, { 0., 0. } } } )
        {
            hexahedron.push_back( geode::Point3D{ { x, y, z } } );
        }
    }
    check( std::fabs( single_cell_volume( hexahedron, 8 ) - 1.5 ) < 1e-12,
        "Skewed hexahedron volume is the trilinear one: 1.5" );
    // Trilinear hexahedron: unit cube with the top corner 6 raised by 1
    std::vector< geode::Point3D > raised;
    for( const double z : { 0., 1. } )
    {
        for( const auto& [x, y] : std::array< std::pair< double, double >, 4 >{
                 { { 0., 0. }, { 1., 0. }, { 1., 1. }, { 0., 1. } } } )
        {
            raised.push_back( geode::Point3D{ { x, y, z } } );
        }
    }
    raised[6] = geode::Point3D{ { 1., 1., 2. } };
    // z(top) = 1 + xi.eta bilinear: mean height 1.25
    check( std::fabs( single_cell_volume( raised, 8 ) - 1.25 ) < 1e-12,
        "Trilinear hexahedron volume" );
    const std::vector< geode::Point3D > prism{ geode::Point3D{ { 0., 0., 0. } },
        geode::Point3D{ { 1., 0., 0. } }, geode::Point3D{ { 0., 1., 0. } },
        geode::Point3D{ { 0., 0., 2. } }, geode::Point3D{ { 1., 0., 2. } },
        geode::Point3D{ { 0., 1., 2. } } };
    check( std::fabs( single_cell_volume( prism, 6 ) - 1. ) < 1e-12,
        "Prism volume" );
    const std::vector< geode::Point3D > pyramid{ geode::Point3D{
                                                     { 0., 0., 0. } },
        geode::Point3D{ { 1., 0., 0. } }, geode::Point3D{ { 1., 1., 0. } },
        geode::Point3D{ { 0., 1., 0. } }, geode::Point3D{ { 0.5, 0.5, 3. } } };
    check( std::fabs( single_cell_volume( pyramid, 5 ) - 1. ) < 1e-12,
        "Pyramid volume" );
    const std::vector< geode::Point3D > tetrahedron{
        geode::Point3D{ { 0., 0., 0. } }, geode::Point3D{ { 1., 0., 0. } },
        geode::Point3D{ { 0., 1., 0. } }, geode::Point3D{ { 0., 0., 6. } }
    };
    check( std::fabs( single_cell_volume( tetrahedron, 4 ) - 1. ) < 1e-12,
        "Tetrahedron volume" );
}

void test_ogs_rules_storage_and_temperature()
{
    check(
        std::fabs( geode::internal::ogs_storage( 0.2, 1e-9 ) - 2e-10 ) < 1e-25,
        "Storage is porosity times pore compressibility" );
    auto problem = flow_problem(
        std::make_shared< geode::SinglePhaseFlow >(), water_fluid( 0. ) );
    geode::PhysicalProblemBuilder builder{ problem };
    builder.add_initial_condition(
        std::make_shared< geode::UniformInitialCondition >(
            std::vector< geode::uuid >{}, 1e5 ) );
    check( geode::internal::ogs_reference_temperature( problem ) == 293.15,
        "Default reference temperature is 293.15 K" );
    auto with_temperature = flow_problem(
        std::make_shared< geode::SinglePhaseFlow >(), water_fluid( 0. ) );
    geode::PhysicalProblemBuilder temperature_builder{ with_temperature };
    temperature_builder.add_initial_condition(
        std::make_shared< geode::UniformInitialCondition >(
            std::vector< geode::uuid >{ geode::uuid{} }, 1e5, 350. ) );
    temperature_builder.add_initial_condition(
        std::make_shared< geode::UniformInitialCondition >(
            std::vector< geode::uuid >{ geode::uuid{} }, 2e5, 350. ) );
    check(
        geode::internal::ogs_reference_temperature( with_temperature ) == 350.,
        "Shared initial temperature is the reference temperature" );
    auto thermal = flow_problem(
        std::make_shared< geode::SinglePhaseFlow >(), water_fluid( 0. ) );
    geode::PhysicalProblemBuilder thermal_builder{ thermal };
    for( const auto pressure : { 1e5, 2e5 } )
    {
        thermal_builder.add_initial_condition(
            std::make_shared< geode::UniformInitialCondition >(
                std::vector< geode::uuid >{ geode::uuid{} }, pressure, 320. ) );
    }
    thermal_builder.set_thermal( geode::ThermalParameters{ 300. } );
    check( geode::internal::ogs_reference_temperature( thermal ) == 300.,
        "The thermal reference temperature wins over a shared initial one" );
}

std::shared_ptr< geode::SinglePhaseFluid > thermal_water_fluid()
{
    return std::make_shared< geode::SinglePhaseFluid >(
        std::vector< geode::PHASE >{ geode::PHASE::water },
        std::vector< geode::FluidComponent >{ { "water", 0.018 } }, 1000., 1e-3,
        4.5e-10, 1e-9, 1e5,
        geode::FluidThermalProperties{ 4180., 3e-4, 0.02 } );
}

bool law_value_is( const geode::internal::OgsExponentialLaw& law,
    const geode::internal::OgsFluidState& state,
    double expected )
{
    const auto value = geode::internal::ogs_law_value( law, state );
    return std::fabs( value - expected ) <= 1e-12 * std::fabs( expected );
}

template < typename Function >
bool throws( const Function& function )
{
    try
    {
        function();
    }
    catch( const geode::OpenGeodeException& )
    {
        return true;
    }
    return false;
}

void test_ogs_rules_thermal_laws()
{
    auto thermal = flow_problem(
        std::make_shared< geode::SinglePhaseFlow >(), thermal_water_fluid() );
    geode::PhysicalProblemBuilder{ thermal }.set_thermal(
        geode::ThermalParameters{ 300. } );
    check( geode::internal::ogs_reference_temperature( thermal ) == 300.,
        "The thermal reference temperature is the OGS one" );
    const auto density = geode::internal::ogs_density_law( thermal );
    check( density.reference_value == 1000.
               && density.pressure_factor == 4.5e-10
               && density.reference_pressure == 1e5
               && density.reference_temperature == 300.,
        "Density law: reference density, compressibility, references" );
    check( density.temperature_factor == -3e-4,
        "Density temperature factor is minus the thermal expansion" );
    const auto viscosity = geode::internal::ogs_viscosity_law( thermal );
    check( viscosity.reference_value == 1e-3
               && viscosity.pressure_factor == 1e-9
               && viscosity.reference_pressure == 1e5
               && viscosity.reference_temperature == 300.,
        "Viscosity law: reference viscosity, viscosibility, references" );
    check( viscosity.temperature_factor == -0.02,
        "Viscosity temperature factor is minus its temperature coefficient" );
    const geode::internal::OgsFluidState state{ 2e5, 310. };
    check( law_value_is(
               density, state, 1000. * std::exp( 4.5e-10 * 1e5 - 3e-4 * 10. ) ),
        "Density law value is the GEOS exponential" );
    check( law_value_is(
               viscosity, state, 1e-3 * std::exp( 1e-9 * 1e5 - 0.02 * 10. ) ),
        "Viscosity law value is the GEOS exponential" );
    check( geode::internal::ogs_law_value( density, { 1e5, 300. } ) == 1000.,
        "Law value at the references is the reference value" );

    const auto isothermal = flow_problem(
        std::make_shared< geode::SinglePhaseFlow >(), thermal_water_fluid() );
    const auto isothermal_density =
        geode::internal::ogs_density_law( isothermal );
    check( isothermal_density.temperature_factor == 0.
               && isothermal_density.pressure_factor == 4.5e-10,
        "Isothermal density law does not depend on the temperature" );
    check( geode::internal::ogs_viscosity_law( isothermal ).temperature_factor
               == 0.,
        "Isothermal viscosity law does not depend on the temperature" );
    check( isothermal_density.reference_temperature
               == geode::internal::ogs_reference_temperature( isothermal ),
        "Isothermal law reference temperature is the OGS one" );

    auto no_fluid_thermal = flow_problem(
        std::make_shared< geode::SinglePhaseFlow >(), water_fluid( 0. ) );
    geode::PhysicalProblemBuilder{ no_fluid_thermal }.set_thermal(
        geode::ThermalParameters{ 300. } );
    check( throws( [&no_fluid_thermal] {
        geode_unused( geode::internal::ogs_density_law( no_fluid_thermal ) );
    } ),
        "A thermal problem needs the fluid thermal properties" );
    const auto two_phase =
        flow_problem( std::make_shared< geode::MultiphaseFlow >(),
            water_oil_fluid( { geode::PHASE::water, geode::PHASE::oil } ) );
    check( throws( [&two_phase] {
        geode_unused( geode::internal::ogs_density_law( two_phase ) );
    } ),
        "A density law needs a single-phase fluid" );
    check( throws( [&two_phase] {
        geode_unused( geode::internal::ogs_viscosity_law( two_phase ) );
    } ),
        "A viscosity law needs a single-phase fluid" );
}

void test_ogs_rules_output_times()
{
    const geode::Schedule schedule{ 0., 100., 1., std::nullopt };
    geode::OutputSettings frequency;
    frequency.frequency = 25.;
    check( geode::internal::ogs_output_times( schedule, frequency )
               == std::vector< double >{ 25., 50., 75., 100. },
        "Frequency output times" );
    geode::OutputSettings times;
    times.times = { 10., 30. };
    check( geode::internal::ogs_output_times( schedule, times )
               == std::vector< double >{ 10., 30. },
        "Explicit output times" );
}

double interpolate( const geode::internal::OgsCurve& curve, double coord )
{
    for( const auto index : geode::Range{ 1, curve.coords.size() } )
    {
        if( coord <= curve.coords[index] )
        {
            const auto ratio =
                ( coord - curve.coords[index - 1] )
                / ( curve.coords[index] - curve.coords[index - 1] );
            return curve.values[index - 1]
                   + ratio * ( curve.values[index] - curve.values[index - 1] );
        }
    }
    return curve.values.back();
}

void test_ogs_rules_saturation()
{
    const auto fluid =
        water_oil_fluid( { geode::PHASE::water, geode::PHASE::oil } );
    const std::array< double, 2 > composition{ 0.3, 0.7 };
    check( std::fabs( geode::internal::water_saturation( *fluid,
                          geode::COMPOSITION_BASIS::mass, composition, 1e6 )
                      - 0.3 )
               < 1e-12,
        "Equal densities: Sw is the water mass fraction" );

    const geode::BrooksCoreyCapillaryPressure brooks_corey{
        { geode::PHASE::water, geode::PHASE::oil }, { 0.1, 0.2 }, { 5000., 0. },
        { 2., 2. }
    };
    const auto curve = geode::internal::saturation_curve( brooks_corey );
    check(
        curve.coords.size() == curve.values.size(), "Saturation curve sizes" );
    check( curve.coords.front() == 0. && curve.values.front() == 0.8,
        "Saturation curve starts at (0, 1 - Snr)" );
    for( const auto index : geode::Range{ 1, curve.coords.size() } )
    {
        check( curve.coords[index] > curve.coords[index - 1],
            "Capillary pressures must strictly increase" );
        check( curve.values[index] <= curve.values[index - 1],
            "Saturations must not increase" );
    }
    const auto expected = 0.1 + ( 1. - 0.1 - 0.2 ) * std::pow( 4., -2. );
    check( std::fabs( interpolate( curve, 4. * 5000. ) - expected ) < 1e-3,
        "Brooks-Corey saturation at 4 entry pressures" );
    check( geode::internal::capillary_pressure( brooks_corey, 0.8 ) == 5000.,
        "The maximum water saturation has the entry pressure, as "
        "Pc(Se = 1) = entry pressure" );
    check(
        std::fabs( geode::internal::capillary_pressure( brooks_corey, expected )
                   - 4. * 5000. )
            < 1e-4 * 4. * 5000.,
        "Capillary pressure inverts the saturation curve" );

    geode::TwoPhaseCapillaryPressureTable table;
    table.pressure.saturations = { 0.2, 0.5, 0.9 };
    table.pressure.values = { 1e4, 2e4, 0. };
    const geode::TableCapillaryPressure non_monotone{
        { geode::PHASE::water, geode::PHASE::oil }, { table }
    };
    bool has_thrown{ false };
    try
    {
        geode_unused( geode::internal::saturation_curve( non_monotone ) );
    }
    catch( const geode::OpenGeodeException& )
    {
        has_thrown = true;
    }
    check( has_thrown, "A non-monotone capillary table must throw" );
}

void test_ogs_rules_relperm()
{
    const geode::BrooksCoreyRelativePermeability brooks_corey{
        { geode::PHASE::water, geode::PHASE::oil }, { 0.1, 0.2 }, { 2., 3. },
        { 0.8, 0.9 }
    };
    const auto curves =
        geode::internal::relative_permeability_curves( brooks_corey );
    const auto normalized_water = ( 0.5 - 0.1 ) / 0.7;
    const auto normalized_oil = ( 0.5 - 0.2 ) / 0.7;
    check( std::fabs( interpolate( curves[0], 0.5 )
                      - 0.8 * std::pow( normalized_water, 2. ) )
               < 1e-6,
        "Brooks-Corey wetting relative permeability" );
    check( std::fabs( interpolate( curves[1], 0.5 )
                      - 0.9 * std::pow( normalized_oil, 3. ) )
               < 1e-6,
        "Brooks-Corey non-wetting relative permeability" );

    geode::TwoPhaseRelativePermeabilityTable table;
    table.wetting_kr.saturations = { 0.1, 0.5, 1. };
    table.wetting_kr.values = { 0., 0.2, 1. };
    table.non_wetting_kr.saturations = { 0., 0.4, 0.9 };
    table.non_wetting_kr.values = { 0., 0.3, 1. };
    const geode::TableRelativePermeability tabulated{
        { geode::PHASE::water, geode::PHASE::oil }, { table }
    };
    const auto table_curves =
        geode::internal::relative_permeability_curves( tabulated );
    check( table_curves[0].coords == table.wetting_kr.saturations
               && table_curves[0].values == table.wetting_kr.values,
        "Wetting table written as given" );
    check( table_curves[1].values == std::vector< double >{ 1., 0.3, 0. },
        "Non-wetting table values versus the water saturation" );
    check( std::fabs( table_curves[1].coords[0] - 0.1 ) < 1e-12
               && std::fabs( table_curves[1].coords[1] - 0.6 ) < 1e-12
               && table_curves[1].coords[2] == 1.,
        "Non-wetting table coordinates are 1 - So" );
}

geode::BRep load_picasso()
{
    const auto model_filename =
        absl::StrCat( geode::DATA_PATH, "picasso.og_brep" );
    return geode::load_one(
        geode::load_brep( model_filename ), model_filename );
}

// Surfaces lying on the maximum x face of the model box
std::vector< geode::uuid > east_surfaces( const geode::BRep& model )
{
    static constexpr double TOLERANCE{ 1e-3 };
    const auto side = model.bounding_box().max().value( 0 );
    std::vector< geode::uuid > surfaces;
    for( const auto& surface : model.surfaces() )
    {
        const auto box = surface.mesh().bounding_box();
        if( std::fabs( box.min().value( 0 ) - side ) < TOLERANCE
            && std::fabs( box.max().value( 0 ) - side ) < TOLERANCE )
        {
            surfaces.push_back( surface.id() );
        }
    }
    return surfaces;
}

void add_constant_boundary( geode::BRep& model,
    absl::Span< const geode::uuid > surfaces,
    geode::PHYSICAL_PROPERTY_NAME property,
    double value )
{
    const geode::uuid attribute_id;
    geode::AttributeValues< double > values;
    values.default_value = value;
    const auto name = geode::physical_property_string( property );
    for( const auto& surface_id : surfaces )
    {
        model.surface( surface_id )
            .mesh()
            .polygon_attribute_manager()
            .template create_attribute< geode::ConstantAttribute, double >(
                name, attribute_id, values, {} );
    }
    geode::BRepBuilder{ model }.set_physical_property(
        property, geode::Surface3D::component_type_static(), attribute_id );
}

geode::Material rock_material( std::string name )
{
    geode::Material rock;
    rock.name = std::move( name );
    rock.pore_compressibility = 1e-9;
    rock.reference_pressure = 1e7;
    rock.porosity = 0.2;
    rock.permeability = std::array< double, 3 >{ 1e-13, 1e-13, 1e-14 };
    return rock;
}

geode::PhysicalProblem single_phase_problem( double compressibility )
{
    auto problem = flow_problem( std::make_shared< geode::SinglePhaseFlow >(),
        water_fluid( compressibility ) );
    geode::PhysicalProblemBuilder builder{ problem };
    builder.add_material( rock_material( "rock" ) );
    builder.add_initial_condition(
        std::make_shared< geode::UniformInitialCondition >(
            std::vector< geode::uuid >{}, 1e7 ) );
    builder.set_schedule( { 0., 1e5, 1e3, 1e4 } );
    geode::OutputSettings output;
    output.frequency = 5e4;
    builder.set_output( output );
    return problem;
}

// Factors of the water of a thermal problem
struct FluidFactors
{
    double compressibility{ 0 };
    double viscosibility{ 0 };
    geode::FluidThermalProperties thermal{ 4182., 0., 0. };
};

// Thermal single-phase problem (OGS HT) whose water has these factors, rock
// with thermal properties, 300 K
geode::PhysicalProblem thermal_fluid_problem( const FluidFactors& factors )
{
    auto problem = flow_problem( std::make_shared< geode::SinglePhaseFlow >(),
        std::make_shared< geode::SinglePhaseFluid >(
            std::vector< geode::PHASE >{ geode::PHASE::water },
            std::vector< geode::FluidComponent >{ { "water", 0.018 } }, 1000.,
            1e-3, factors.compressibility, factors.viscosibility, 1e5,
            factors.thermal ) );
    geode::PhysicalProblemBuilder builder{ problem };
    auto rock = rock_material( "rock" );
    rock.thermal = geode::RockThermalProperties{ 2e6, { 2., 2., 3. } };
    builder.add_material( rock );
    builder.add_initial_condition(
        std::make_shared< geode::UniformInitialCondition >(
            std::vector< geode::uuid >{}, 1e7, 300. ) );
    builder.set_thermal( geode::ThermalParameters{ 300. } );
    builder.set_schedule( { 0., 1e5, 1e3, 1e4 } );
    geode::OutputSettings output;
    output.frequency = 5e4;
    builder.set_output( output );
    return problem;
}

// Incompressible water with a heat capacity and no thermal factors
geode::PhysicalProblem thermal_problem()
{
    return thermal_fluid_problem( FluidFactors{} );
}

std::shared_ptr< geode::BrooksCoreyCapillaryPressure > brooks_corey_pc()
{
    return std::make_shared< geode::BrooksCoreyCapillaryPressure >(
        std::vector< geode::PHASE >{ geode::PHASE::water, geode::PHASE::oil },
        std::vector< double >{ 0.1, 0.2 }, std::vector< double >{ 5000., 0. },
        std::vector< double >{ 2., 2. } );
}

geode::PhysicalProblem two_phase_problem()
{
    auto problem = flow_problem( std::make_shared< geode::MultiphaseFlow >(
                                     geode::COMPOSITION_BASIS::mass ),
        water_oil_fluid( { geode::PHASE::water, geode::PHASE::oil } ) );
    geode::PhysicalProblemBuilder builder{ problem };
    auto rock = rock_material( "rock" );
    rock.permeability = std::array< double, 3 >{ 1e-13, 1e-13, 1e-13 };
    rock.relative_permeability =
        std::make_shared< geode::BrooksCoreyRelativePermeability >(
            std::vector< geode::PHASE >{
                geode::PHASE::water, geode::PHASE::oil },
            std::vector< double >{ 0.1, 0.2 }, std::vector< double >{ 2., 2. },
            std::vector< double >{ 1., 1. } );
    rock.capillary_pressure = brooks_corey_pc();
    builder.add_material( rock );
    builder.add_initial_condition(
        std::make_shared< geode::UniformInitialCondition >(
            std::vector< geode::uuid >{}, 1e7, std::nullopt,
            std::vector< double >{ 0.3, 0.7 } ) );
    builder.set_schedule( { 0., 1e3, 10., 100. } );
    return problem;
}

geode::SimulationReport ogs_report(
    const geode::PhysicalProblem& problem, const geode::BRep& model )
{
    return geode::BRepOgsSimulator{}.check( model, problem );
}

void check_refused( const geode::PhysicalProblem& problem,
    const geode::BRep& model,
    std::string_view expected )
{
    const auto report = ogs_report( problem, model );
    check( !report.is_simulable(),
        absl::StrCat( "The problem should be refused: ", expected ) );
    check( absl::StrContains( report.string(), expected ),
        absl::StrCat(
            "Missing issue \"", expected, "\" in\n", report.string() ) );
}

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

template < typename T >
void add_surface_property( geode::BRep& model,
    absl::Span< const geode::uuid > surfaces,
    geode::PHYSICAL_PROPERTY_NAME property,
    const geode::uuid& attribute_id,
    T value )
{
    geode::AttributeValues< T > values;
    values.default_value = value;
    const auto name = geode::physical_property_string( property );
    for( const auto& surface_id : surfaces )
    {
        model.surface( surface_id )
            .mesh()
            .polygon_attribute_manager()
            .template create_attribute< geode::ConstantAttribute, T >(
                name, attribute_id, values, {} );
    }
    geode::BRepBuilder{ model }.set_physical_property(
        property, geode::Surface3D::component_type_static(), attribute_id );
}

void add_block_property(
    geode::BRep& model, geode::PHYSICAL_PROPERTY_NAME property, double value )
{
    const geode::uuid attribute_id;
    geode::AttributeValues< double > values;
    values.default_value = value;
    const auto name = geode::physical_property_string( property );
    for( const auto& block : model.blocks() )
    {
        block.mesh()
            .polyhedron_attribute_manager()
            .create_attribute< geode::ConstantAttribute, double >(
                name, attribute_id, values, {} );
    }
    geode::BRepBuilder{ model }.set_physical_property(
        property, geode::Block3D::component_type_static(), attribute_id );
}

constexpr double FREE{ std::numeric_limits< double >::quiet_NaN() };

// Lateral faces slide along the box, the bottom one is fixed vertically
void add_rollers( geode::BRep& model, const geode::uuid& attribute_id )
{
    for( const auto is_max : { false, true } )
    {
        add_surface_property( model, boundary_surfaces( model, 0, is_max ),
            geode::PHYSICAL_PROPERTY_NAME::boundary_displacement, attribute_id,
            std::array< double, 3 >{ 0., FREE, FREE } );
        add_surface_property( model, boundary_surfaces( model, 1, is_max ),
            geode::PHYSICAL_PROPERTY_NAME::boundary_displacement, attribute_id,
            std::array< double, 3 >{ FREE, 0., FREE } );
    }
    add_surface_property( model, boundary_surfaces( model, 2, false ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_displacement, attribute_id,
        std::array< double, 3 >{ FREE, FREE, 0. } );
}

// Picasso with elastic, poromechanical and thermal rock properties and
// rollers, and the east boundary pressure for flow
geode::BRep mechanics_picasso( bool with_flow )
{
    auto model = load_picasso();
    if( with_flow )
    {
        add_constant_boundary( model, east_surfaces( model ),
            geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, 1e7 );
    }
    add_block_property(
        model, geode::PHYSICAL_PROPERTY_NAME::bulk_modulus, 5e9 );
    add_block_property(
        model, geode::PHYSICAL_PROPERTY_NAME::shear_modulus, 3e9 );
    if( !with_flow )
    {
        add_block_property(
            model, geode::PHYSICAL_PROPERTY_NAME::density, 2500. );
    }
    else
    {
        add_block_property(
            model, geode::PHYSICAL_PROPERTY_NAME::grain_density, 2650. );
        add_block_property(
            model, geode::PHYSICAL_PROPERTY_NAME::biot_coefficient, 0.8 );
        add_block_property( model,
            geode::PHYSICAL_PROPERTY_NAME::thermal_expansion_coefficient,
            1e-5 );
    }
    add_rollers( model, geode::uuid{} );
    return model;
}

geode::PhysicalProblem small_deformation_problem()
{
    geode::PhysicalProblem problem;
    geode::PhysicalProblemBuilder builder{ problem };
    builder.set_solid_mechanics( geode::SolidMechanics{} );
    builder.set_schedule( { 0., 1., 1., std::nullopt } );
    return problem;
}

// The Biot coefficient gives the pore compressibility
void add_mechanics( geode::PhysicalProblem& problem )
{
    geode::PhysicalProblemBuilder builder{ problem };
    builder.set_solid_mechanics( geode::SolidMechanics{} );
    const auto materials = problem.materials();
    for( auto [material_id, material] : materials )
    {
        material.pore_compressibility = 0.;
        material.reference_pressure = 0.;
        builder.set_material( material_id, std::move( material ) );
    }
}

geode::PhysicalProblem hydro_mechanics_problem()
{
    auto problem = single_phase_problem( 4.5e-10 );
    add_mechanics( problem );
    return problem;
}

geode::PhysicalProblem thermo_hydro_mechanics_problem()
{
    auto problem = thermal_problem();
    add_mechanics( problem );
    return problem;
}

void check_simulable( const geode::PhysicalProblem& problem,
    const geode::BRep& model,
    std::string_view name )
{
    const auto report = ogs_report( problem, model );
    check( report.is_simulable(),
        absl::StrCat( name, " should be simulable:\n", report.string() ) );
}

// First Surface between two Blocks
geode::uuid internal_surface( const geode::BRep& model )
{
    for( const auto& surface : model.surfaces() )
    {
        if( model.nb_incidences( surface.id() ) == 2 )
        {
            return surface.id();
        }
    }
    check( false, "Picasso should have an internal Surface" );
    return {};
}

void test_ogs_mechanics_checks()
{
    check_simulable( small_deformation_problem(), mechanics_picasso( false ),
        "SMALL_DEFORMATION" );
    const auto model = mechanics_picasso( true );
    check_simulable( hydro_mechanics_problem(), model, "HYDRO_MECHANICS" );
    check_simulable(
        thermo_hydro_mechanics_problem(), model, "THERMO_HYDRO_MECHANICS" );
    {
        auto problem = two_phase_problem();
        add_mechanics( problem );
        check_refused(
            problem, model, "OGS has no multiphase poromechanics process" );
    }
    for( const auto property :
        { geode::PHYSICAL_PROPERTY_NAME::boundary_normal_traction,
            geode::PHYSICAL_PROPERTY_NAME::boundary_traction } )
    {
        auto traction_model = mechanics_picasso( false );
        const std::array< geode::uuid, 1 > surfaces{ internal_surface(
            traction_model ) };
        if( property == geode::PHYSICAL_PROPERTY_NAME::boundary_traction )
        {
            add_surface_property( traction_model, surfaces, property,
                geode::uuid{}, std::array< double, 3 >{ 0., 0., 1e6 } );
        }
        else
        {
            add_surface_property(
                traction_model, surfaces, property, geode::uuid{}, 1e6 );
        }
        check_refused( small_deformation_problem(), traction_model,
            "is between two Blocks: OGS loads a traction on the outer side "
            "of a model boundary" );
    }
    {
        auto no_grain_model = mechanics_picasso( true );
        add_block_property(
            no_grain_model, geode::PHYSICAL_PROPERTY_NAME::grain_density, 0. );
        check_refused( thermo_hydro_mechanics_problem(), no_grain_model,
            "OGS needs a positive grain_density to carry the rock heat "
            "capacity" );
        check_simulable(
            hydro_mechanics_problem(), no_grain_model, "HM without grain" );
    }
}

// Warning whose subject is the given one and whose message contains the text
bool has_warning( const geode::SimulationReport& report,
    std::string_view subject,
    std::string_view text )
{
    return absl::c_any_of( report.issues(),
        [&subject, &text]( const geode::SimulationIssue& issue ) {
            return !issue.is_error() && issue.subject == subject
                   && absl::StrContains( issue.message, text );
        } );
}

void test_ogs_ignored_heat_source_points()
{
    auto model = load_picasso();
    add_constant_boundary( model, east_surfaces( model ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, 1e7 );
    auto problem = thermal_problem();
    geode::PhysicalProblemBuilder builder{ problem };
    builder.add_heat_source(
        { "canister", ( *model.blocks().begin() ).id(), { { 0., 1000. } } } );
    builder.add_heat_source( { "probe", std::nullopt, { { 0., 150. } } } );
    const geode::OpenGeodePointSet3D points;
    geode::BRepOgsSimulator simulator;
    simulator.add_heat_source_points( points, "probe" );
    simulator.add_heat_source_points( points, "canister" );
    simulator.add_heat_source_points( points, "other" );
    const auto report = simulator.check( model, problem );
    check( report.is_simulable(),
        absl::StrCat(
            "Ignored heat source points are not errors:\n", report.string() ) );
    check( has_warning( report, "Heat source \"canister\"",
               "the points given to the simulator under its name are ignored" ),
        absl::StrCat( "Points given to a Block heat source are ignored:\n",
            report.string() ) );
    check( has_warning( report, "Heat source points \"other\"",
               "no heat source of the problem has this name" ),
        absl::StrCat( "Points matching no heat source are ignored:\n",
            report.string() ) );
    check( !has_warning( report, "Heat source \"probe\"", "" )
               && !has_warning( report, "Heat source points \"probe\"", "" ),
        absl::StrCat(
            "No warning on a point heat source:\n", report.string() ) );
    const auto without_sources = simulator.check( model, thermal_problem() );
    check( has_warning( without_sources, "Heat source points \"probe\"",
               "no heat source of the problem has this name" ),
        absl::StrCat( "Points given to a problem without heat source:\n",
            without_sources.string() ) );
}

void test_ogs_heat_source_checks()
{
    auto model = load_picasso();
    add_constant_boundary( model, east_surfaces( model ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, 1e7 );
    auto problem = thermal_problem();
    geode::PhysicalProblemBuilder builder{ problem };
    builder.add_heat_source(
        { "canister", ( *model.blocks().begin() ).id(), { { 0., 1000. } } } );
    builder.add_heat_source( { "probe", std::nullopt, { { 0., 150. } } } );
    const geode::OpenGeodePointSet3D points;
    geode::BRepOgsSimulator simulator;
    simulator.add_heat_source_points( points, "other" );
    const auto missing = simulator.check( model, problem );
    check( !missing.is_simulable()
               && absl::StrContains( missing.string(),
                   "the heat source has no points given to the simulator" ),
        absl::StrCat(
            "A point heat source needs its points:\n", missing.string() ) );
    simulator.add_heat_source_points( points, "probe" );
    const auto given = simulator.check( model, problem );
    check( given.is_simulable(),
        absl::StrCat( "Given heat source points:\n", given.string() ) );
    auto invalid = thermal_problem();
    geode::PhysicalProblemBuilder{ invalid }.add_heat_source(
        { "bad name", std::nullopt, { { 0., 150. } } } );
    check_refused( invalid, model, "Heat source \"bad name\"" );
}

void test_ogs_checker_refusals()
{
    auto model = load_picasso();
    add_constant_boundary( model, east_surfaces( model ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, 1e7 );
    {
        const auto report = ogs_report( thermal_problem(), model );
        check( report.is_simulable(),
            absl::StrCat( "Thermal single-phase flow should be simulable:\n",
                report.string() ) );
    }
    {
        auto problem = two_phase_problem();
        geode::PhysicalProblemBuilder{ problem }.set_thermal(
            geode::ThermalParameters{ 300. } );
        check_refused(
            problem, model, "OGS thermal two-phase flow is not supported" );
        check( !absl::StrContains( ogs_report( problem, model ).string(),
                   "needs a MultiphaseFlow of water and oil" ),
            "A thermal water-oil flow is not an unsupported fluid" );
    }
    {
        auto problem = two_phase_problem();
        auto& fluid = const_cast< geode::FlowModel& >( problem.flow() );
        fluid.set_fluid( water_oil_fluid(
            { geode::PHASE::water, geode::PHASE::oil, geode::PHASE::gas } ) );
        check_refused( problem, model, "gas phase" );
    }
    {
        auto problem = two_phase_problem();
        auto material = problem.materials().begin()->second;
        material.capillary_pressure.reset();
        geode::PhysicalProblemBuilder{ problem }.set_material(
            problem.materials().begin()->first, material );
        check_refused( problem, model, "needs a capillary pressure" );
    }
    {
        auto problem = two_phase_problem();
        geode::PhysicalProblemBuilder{ problem }.add_source_term(
            { "well", "water", { { 0., 1. } } } );
        check_refused( problem, model, "source terms" );
    }
    {
        auto problem = two_phase_problem();
        auto material = problem.materials().begin()->second;
        geode::TwoPhaseCapillaryPressureTable table;
        table.pressure.saturations = { 0.2, 0.5, 0.9 };
        table.pressure.values = { 1e4, 2e4, 0. };
        material.capillary_pressure =
            std::make_shared< geode::TableCapillaryPressure >(
                std::vector< geode::PHASE >{
                    geode::PHASE::water, geode::PHASE::oil },
                std::vector< geode::TwoPhaseCapillaryPressureTable >{ table } );
        geode::PhysicalProblemBuilder{ problem }.set_material(
            problem.materials().begin()->first, material );
        check_refused( problem, model, "must strictly decrease" );
    }
    {
        auto problem = single_phase_problem( 0. );
        geode::PhysicalProblemBuilder{ problem }.set_solver_option(
            "ogs", "unknown/solver_type", "BiCGSTAB" );
        check_refused( problem, model, "unknown" );
    }
    auto gas_model = load_picasso();
    add_constant_boundary( gas_model, east_surfaces( gas_model ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, 1e7 );
    add_constant_boundary( gas_model, east_surfaces( gas_model ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_gas_fraction, 0.1 );
    check_refused( two_phase_problem(), gas_model, "boundary_gas_fraction" );
}

void test_ogs_unsupported_cells()
{
    geode::BRep model;
    geode::BRepBuilder builder{ model };
    const auto& block = model.block( builder.add_block(
        geode::OpenGeodePolyhedralSolid3D::impl_name_static() ) );
    builder.set_block_name( block, "pentagonal_prism" );
    auto mesh_builder =
        builder.block_mesh_builder< geode::PolyhedralSolid3D >( block );
    constexpr geode::index_t NB_SIDES{ 5 };
    for( const auto level : geode::Range{ 2 } )
    {
        for( const auto side : geode::Range{ NB_SIDES } )
        {
            const auto angle = 2. * M_PI * side / NB_SIDES;
            mesh_builder->create_point( geode::Point3D{
                { std::cos( angle ), std::sin( angle ), 1. * level } } );
        }
    }
    std::vector< std::vector< geode::local_index_t > > facets{
        { 4, 3, 2, 1, 0 }, { 5, 6, 7, 8, 9 }
    };
    for( const auto side : geode::LRange{ NB_SIDES } )
    {
        const auto next =
            static_cast< geode::local_index_t >( ( side + 1 ) % NB_SIDES );
        facets.push_back( { side, next,
            static_cast< geode::local_index_t >( next + NB_SIDES ),
            static_cast< geode::local_index_t >( side + NB_SIDES ) } );
    }
    mesh_builder->create_polyhedron( { 0, 1, 2, 3, 4, 5, 6, 7, 8, 9 }, facets );
    builder.create_unique_vertices( 2 * NB_SIDES );
    for( const auto vertex : geode::Range{ 2 * NB_SIDES } )
    {
        builder.set_unique_vertex( { block.component_id(), vertex }, vertex );
    }
    auto problem = single_phase_problem( 0. );
    check_refused( problem, model, "pentagonal_prism" );
    check_refused(
        problem, model, "tetrahedra, hexahedra, prisms or pyramids" );
}

void test_ogs_invalid_names()
{
    auto model = load_picasso();
    add_constant_boundary( model, east_surfaces( model ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, 1e7 );
    auto problem = single_phase_problem( 0. );
    geode::PhysicalProblemBuilder builder{ problem };
    auto material = problem.materials().begin()->second;
    material.name = "a b";
    builder.set_material( problem.materials().begin()->first, material );
    check_refused( problem, model, "a b" );
    material.name = "rock";
    builder.set_material( problem.materials().begin()->first, material );
    builder.add_source_term( { "w/1", "water", { { 0., 1. } } } );
    check_refused( problem, model, "w/1" );
}

std::string read_file( const std::string& filename )
{
    std::ifstream file{ filename, std::ios::binary };
    check( file.good(), absl::StrCat( "Cannot open file ", filename ) );
    return { std::istreambuf_iterator< char >{ file },
        std::istreambuf_iterator< char >{} };
}

// DataArray tag of the named array in a VTU file
std::string vtu_array_tag( const std::string& filename, std::string_view name )
{
    const auto content = read_file( filename );
    const auto name_position =
        content.find( absl::StrCat( "Name=\"", name, "\"" ) );
    check( name_position != std::string::npos,
        absl::StrCat( filename, " misses ", name ) );
    const auto start = content.rfind( '<', name_position );
    return content.substr( start, content.find( '>', name_position ) - start );
}

// Values of a named array of a VTU file in appended raw format
template < typename T >
std::vector< T > read_vtu_values(
    const std::string& filename, std::string_view name )
{
    const auto content = read_file( filename );
    const auto name_position =
        content.find( absl::StrCat( "Name=\"", name, "\"" ) );
    check( name_position != std::string::npos,
        absl::StrCat( filename, " misses ", name ) );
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

template < typename T >
std::vector< T > ascii_values( const pugi::xml_node& array )
{
    std::istringstream stream{ text( array ) };
    std::vector< T > values;
    T value{};
    while( stream >> value )
    {
        values.push_back( value );
    }
    return values;
}

std::vector< geode::Point3D > ascii_points( const pugi::xml_document& mesh )
{
    const auto coordinates = ascii_values< double >(
        mesh.select_node( "//Points/DataArray" ).node() );
    std::vector< geode::Point3D > points;
    for( geode::index_t index = 0; index + 2 < coordinates.size(); index += 3 )
    {
        points.push_back( geode::Point3D{ { coordinates[index],
            coordinates[index + 1], coordinates[index + 2] } } );
    }
    return points;
}

std::vector< std::string > boundary_files(
    std::string_view directory, std::string_view property )
{
    std::vector< std::string > files;
    for( const auto& entry :
        std::filesystem::directory_iterator{ std::string{ directory } } )
    {
        const auto name = entry.path().filename().string();
        if( absl::StrContains( name, property ) )
        {
            files.push_back( entry.path().string() );
        }
    }
    std::sort( files.begin(), files.end() );
    return files;
}

void test_ogs_bulk_mesh()
{
    auto model = load_picasso();
    add_constant_boundary( model, east_surfaces( model ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, 1e7 );
    std::filesystem::remove_all( "ogs_bulk_mesh" );
    geode::test::check_export_progress( "Exporting OGS project", [&] {
        geode::BRepOgsSimulator{}.write_inputs(
            model, single_phase_problem( 0. ), "ogs_bulk_mesh" );
    } );
    const std::string bulk{ "ogs_bulk_mesh/ogs_bulk_mesh.vtu" };
    check( absl::StrContains(
               vtu_array_tag( bulk, "MaterialIDs" ), "type=\"Int32\"" ),
        "MaterialIDs must be Int32" );
    const auto material_ids =
        read_vtu_values< std::int32_t >( bulk, "MaterialIDs" );
    check( absl::c_all_of( material_ids,
               []( std::int32_t material_id ) {
                   return material_id == 0;
               } ),
        "One material gives one MaterialID" );
    check( boundary_files( "ogs_bulk_mesh", "boundary_pressure" ).size() == 1,
        "One boundary mesh per uniform boundary_pressure group" );
}

// OGS crashes on the FieldData arrays which are not numeric
void test_ogs_crs_field_data()
{
    auto model = load_picasso();
    add_constant_boundary( model, east_surfaces( model ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, 1e7 );
    std::filesystem::remove_all( "ogs_crs" );
    geode::BRepOgsSimulator{}.write_inputs(
        model, single_phase_problem( 0. ), "ogs_crs" );
    auto content = read_file( "ogs_crs/ogs_crs.vtu" );
    // The raw AppendedData is not XML: parse only what is before it
    content.resize( content.find( "<AppendedData" ) );
    content.append( "</VTKFile>" );
    pugi::xml_document document;
    check( static_cast< bool >(
               document.load_buffer( content.data(), content.size() ) ),
        "The bulk mesh header must be valid XML" );
    const auto field_data =
        document.select_node( "//UnstructuredGrid/FieldData" ).node();
    const auto arrays = field_data.children();
    check( std::distance( arrays.begin(), arrays.end() ) == 1,
        "The bulk mesh must keep its active CRS only" );
    const auto active_crs = *arrays.begin();
    check( std::string_view{ active_crs.name() } == "DataArray"
               && std::string_view{ active_crs.attribute( "type" ).value() }
                      == "UInt8",
        "The active CRS must be stored as bytes" );
    check( active_crs.attribute( "Name" ).value()
               == geode::detail::ACTIVE_CRS_FIELD_DATA,
        "The active CRS array must keep its name" );
    check( active_crs.attribute( "NumberOfTuples" ).as_uint()
               == ascii_values< int >( active_crs ).size(),
        "The active CRS must have one tuple per byte" );
    check( geode::detail::read_ascii_string_array( active_crs )
               == std::vector< std::string >{ "CRS3D_points" },
        "OpenGeode-IO must read the active CRS" );
}

void test_ogs_boundary_meshes()
{
    auto model = load_picasso();
    add_constant_boundary( model, east_surfaces( model ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, 1e7 );
    const auto& property_info = model.physical_property_info(
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure );
    // A west Surface with one value per polygon
    std::optional< geode::uuid > west;
    const auto side = model.bounding_box().min().value( 0 );
    for( const auto& surface : model.surfaces() )
    {
        const auto box = surface.mesh().bounding_box();
        if( std::fabs( box.max().value( 0 ) - side ) < 1e-3 )
        {
            west = surface.id();
            break;
        }
    }
    check( west.has_value(), "picasso should have a west Surface" );
    const auto& west_surface = model.surface( west.value() );
    {
        geode::AttributeValues< double > values;
        values.default_value = 0.;
        auto& manager = west_surface.mesh().polygon_attribute_manager();
        manager.create_attribute< geode::VariableAttribute, double >(
            geode::physical_property_string(
                geode::PHYSICAL_PROPERTY_NAME::boundary_pressure ),
            property_info.attribute_id, values, {} );
        auto attribute =
            manager.find_attribute< geode::VariableAttribute, double >(
                property_info.attribute_id );
        for( const auto polygon :
            geode::Range{ west_surface.mesh().nb_polygons() } )
        {
            attribute->set_value( polygon, 1e6 + 10. * polygon );
        }
    }
    std::filesystem::remove_all( "ogs_boundaries" );
    geode::BRepOgsSimulator{}.write_inputs(
        model, single_phase_problem( 0. ), "ogs_boundaries" );
    auto [solid, mappings] = geode::convert_brep_into_solid( model );
    const auto files = boundary_files( "ogs_boundaries", "boundary_pressure" );
    check( files.size() == 2, "One uniform and one variable boundary mesh" );
    bool has_variable{ false };
    for( const auto& file : files )
    {
        const auto mesh = load_xml( file );
        const auto ids = ascii_values< std::uint64_t >(
            data_array( mesh, "PointData", "bulk_node_ids" ) );
        const auto points = ascii_points( mesh );
        check( ids.size() == points.size(), "One bulk node id per point" );
        for( const auto index : geode::Indices{ ids } )
        {
            check( solid->point( ids[index] ) == points[index],
                "bulk_node_ids must point to the same bulk vertex" );
        }
        const auto values_node = data_array( mesh, "PointData", "values" );
        if( !values_node )
        {
            for( const auto& point : points )
            {
                check( std::fabs( point.value( 0 )
                                  - model.bounding_box().max().value( 0 ) )
                           < 1e-3,
                    "Uniform group points lie on the east Surfaces" );
            }
            continue;
        }
        has_variable = true;
        check(
            std::string{ values_node.attribute( "type" ).value() } == "Float64",
            "Variable values must be Float64" );
        const auto values = ascii_values< double >( values_node );
        const auto& surface_mesh = west_surface.mesh();
        for( const auto vertex : geode::Range{ surface_mesh.nb_vertices() } )
        {
            const auto& polygons =
                surface_mesh.polygons_around_vertex( vertex );
            double sum{ 0 };
            for( const auto& polygon : polygons )
            {
                sum += 1e6 + 10. * polygon.polygon_id;
            }
            const auto expected = sum / polygons.size();
            const auto position = std::find(
                points.begin(), points.end(), surface_mesh.point( vertex ) );
            check( position != points.end(),
                "Every west Surface vertex is in its boundary mesh" );
            check( std::fabs( values[position - points.begin()] - expected )
                       < 1e-6,
                "A vertex value is the mean of its polygon values" );
        }
    }
    check( has_variable, "The west Surface should have a values array" );
}

void test_ogs_well_mesh()
{
    auto model = load_picasso();
    auto [solid, mappings] = geode::convert_brep_into_solid( model );
    geode::OpenGeodePointSet3D well;
    auto builder = geode::PointSetBuilder3D::create( well );
    std::vector< std::uint64_t > expected;
    for( const geode::index_t polyhedron : { 0, 100, 200 } )
    {
        const auto vertex = solid->polyhedron_vertex( { polyhedron, 0 } );
        const auto& point = solid->point( vertex );
        const auto center = solid->polyhedron_barycenter( polyhedron );
        builder->create_point( point + ( center - point ) * 0.01 );
        expected.push_back( vertex );
    }
    std::filesystem::remove_all( "ogs_well" );
    geode::BRepOgsSimulator simulator;
    simulator.add_well_perforations( well, "producer" );
    simulator.write_inputs( model, single_phase_problem( 0. ), "ogs_well" );
    const auto mesh = load_xml( "ogs_well/ogs_well_well_producer.vtu" );
    check( ascii_values< std::uint64_t >(
               data_array( mesh, "PointData", "bulk_node_ids" ) )
               == expected,
        "Well vertices are the nearest vertices of the containing cells" );
    check( text( data_array( mesh, "Cells", "types" ) ) == "1 1 1",
        "Well cells are VTK vertices" );
}

void test_ogs_regular_grid()
{
    geode::BRep model;
    geode::BRepBuilder builder{ model };
    const auto& block = model.block( builder.add_block(
        geode::OpenGeodeRegularGrid3D::impl_name_static() ) );
    builder.block_mesh_builder< geode::RegularGrid3D >( block )
        ->initialize_grid( geode::Point3D{ { 0., 0., 0. } }, { 2, 2, 2 }, 1. );
    const auto nb_vertices = block.mesh().nb_vertices();
    builder.create_unique_vertices( nb_vertices );
    for( const auto vertex : geode::Range{ nb_vertices } )
    {
        builder.set_unique_vertex( { block.component_id(), vertex }, vertex );
    }
    std::filesystem::remove_all( "ogs_grid" );
    geode::BRepOgsSimulator{}.write_inputs(
        model, single_phase_problem( 0. ), "ogs_grid" );
    const auto types =
        read_vtu_values< std::uint8_t >( "ogs_grid/ogs_grid.vtu", "types" );
    check( types == std::vector< std::uint8_t >( 8, 12 ),
        "RegularGrid Blocks are exported as hexahedra" );
}

void test_ogs_output_directories()
{
    const auto model = load_picasso();
    const auto problem = single_phase_problem( 0. );
    bool has_thrown{ false };
    try
    {
        geode::BRepOgsSimulator{}.write_inputs( model, problem, "" );
    }
    catch( const geode::OpenGeodeException& )
    {
        has_thrown = true;
    }
    check( has_thrown, "An empty directory must throw" );
    std::filesystem::remove_all( "ogs_nested" );
    geode::BRepOgsSimulator{}.write_inputs(
        model, problem, "ogs_nested/./directory/" );
    check( std::filesystem::exists( "ogs_nested/directory/directory.vtu" ),
        "Nested directories must be created" );
}

pugi::xml_node select(
    const pugi::xml_document& document, std::string_view xpath )
{
    return document.select_node( std::string{ xpath }.c_str() ).node();
}

std::string select_text(
    const pugi::xml_document& document, std::string_view xpath )
{
    return text( select( document, xpath ) );
}

// Parameter node of the named parameter
pugi::xml_node parameter(
    const pugi::xml_document& project, std::string_view name )
{
    return select(
        project, absl::StrCat( "/OpenGeoSysProject/parameters/parameter[name='",
                     name, "']" ) );
}

geode::BRep picasso_with_boundary()
{
    auto model = load_picasso();
    add_constant_boundary( model, east_surfaces( model ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, 1e7 );
    return model;
}

pugi::xml_document export_project( const geode::BRep& model,
    const geode::PhysicalProblem& problem,
    std::string_view name )
{
    std::filesystem::remove_all( std::string{ name } );
    geode::BRepOgsSimulator{}.write_inputs( model, problem, name );
    return load_xml( absl::StrCat( name, "/", name, ".prj" ) );
}

void test_ogs_liquid_flow_picasso()
{
    const auto model = picasso_with_boundary();
    auto problem = single_phase_problem( 4.5e-10 );
    geode::PhysicalProblemBuilder builder{ problem };
    auto other = rock_material( "other" );
    other.regions = { ( *model.blocks().begin() ).id() };
    builder.add_material( other );
    const auto project = export_project( model, problem, "ogs_picasso" );
    check( select_text( project, "/OpenGeoSysProject/meshes/mesh[1]" )
               == "ogs_picasso.vtu",
        "The bulk mesh comes first" );
    check( select_text( project, "//processes/process/type" ) == "LIQUID_FLOW",
        "LIQUID_FLOW process" );
    check( select_text( project, "//processes/process/equation_balance_type" )
               == "mass",
        "Mass balance" );
    check( project.select_nodes( "//media/medium" ).size() == 2,
        "One medium per material" );
    const auto permeability = select( project,
        "//media/medium[@id='0']/properties/property[name='permeability']" );
    check( text( permeability.child( "type" ) ) == "Constant"
               || text( permeability.child( "type" ) ) == "Parameter",
        "Permeability property" );
    for( const auto& mesh_node :
        project.select_nodes( "//boundary_condition/mesh" ) )
    {
        const auto stem = text( mesh_node.node() );
        check( std::filesystem::exists(
                   absl::StrCat( "ogs_picasso/", stem, ".vtu" ) ),
            absl::StrCat( "Boundary mesh ", stem, " must exist" ) );
        check( static_cast< bool >( select( project,
                   absl::StrCat( "/OpenGeoSysProject/meshes/mesh[text()='",
                       stem, ".vtu']" ) ) ),
            "Boundary meshes are listed in <meshes>" );
    }
    check( project.select_nodes( "//boundary_condition" ).size() == 1,
        "One Dirichlet condition for the east Surfaces" );
}

void test_ogs_permeability_field()
{
    auto model = picasso_with_boundary();
    const geode::uuid attribute_id;
    geode::AttributeValues< std::array< double, 3 > > values;
    values.default_value = { 1e-12, 2e-12, 3e-12 };
    for( const auto& block : model.blocks() )
    {
        block.mesh()
            .polyhedron_attribute_manager()
            .create_attribute< geode::VariableAttribute,
                std::array< double, 3 > >( "perm", attribute_id, values, {} );
    }
    geode::BRepBuilder{ model }.set_physical_property(
        geode::PHYSICAL_PROPERTY_NAME::permeability,
        geode::Block3D::component_type_static(), attribute_id );
    const auto project = export_project(
        model, single_phase_problem( 0. ), "ogs_permeability_field" );
    const auto property = select(
        project, "//media/medium/properties/property[name='permeability']" );
    check( text( property.child( "type" ) ) == "Parameter",
        "A permeability field is a Parameter property" );
    const auto field =
        parameter( project, text( property.child( "parameter_name" ) ) );
    check( text( field.child( "type" ) ) == "MeshElement"
               && text( field.child( "field_name" ) ) == "permeability",
        "The permeability parameter is MeshElement on the permeability "
        "array" );
    const auto cells = read_vtu_values< double >(
        "ogs_permeability_field/ogs_permeability_field.vtu", "permeability" );
    check( cells.size() >= 3 && cells[0] == 1e-12 && cells[1] == 2e-12
               && cells[2] == 3e-12,
        "The permeability array carries the Block values" );
}

void test_ogs_compressible_fluid()
{
    const auto model = picasso_with_boundary();
    const auto project = export_project(
        model, single_phase_problem( 4.5e-10 ), "ogs_compressible" );
    const auto density =
        select( project, "//phase[type='AqueousLiquid']/properties/"
                         "property[name='density']" );
    check( text( density.child( "type" ) ) == "Exponential",
        "A compressible fluid has an Exponential density" );
    check( std::stod( text( density.child( "exponent" ).child( "factor" ) ) )
               == 4.5e-10,
        "The density factor is the fluid compressibility" );
    const auto storage =
        select( project, "//medium/properties/property[name='storage']" );
    check( text( storage.child( "type" ) ) == "Constant"
               && std::fabs(
                      std::stod( text( storage.child( "value" ) ) ) - 2e-10 )
                      < 1e-24,
        "Storage is porosity times pore compressibility" );
    const auto incompressible = export_project(
        model, single_phase_problem( 0. ), "ogs_incompressible" );
    check( select_text( incompressible, "//phase[type='AqueousLiquid']/"
                                        "properties/property[name='density']/"
                                        "type" )
               == "Constant",
        "An incompressible fluid has a Constant density" );
}

void test_ogs_wells_rates()
{
    const auto model = picasso_with_boundary();
    auto [solid, mappings] = geode::convert_brep_into_solid( model );
    geode::OpenGeodePointSet3D well;
    auto builder = geode::PointSetBuilder3D::create( well );
    for( const geode::index_t polyhedron : { 0, 100, 200 } )
    {
        const auto vertex = solid->polyhedron_vertex( { polyhedron, 0 } );
        const auto& point = solid->point( vertex );
        builder->create_point(
            point
            + ( solid->polyhedron_barycenter( polyhedron ) - point ) * 0.01 );
    }
    auto problem = single_phase_problem( 0. );
    geode::PhysicalProblemBuilder{ problem }.add_source_term(
        { "injector", "water", { { 0., 3. } } } );
    std::filesystem::remove_all( "ogs_wells" );
    geode::BRepOgsSimulator simulator;
    simulator.add_well_perforations( well, "injector" );
    simulator.write_inputs( model, problem, "ogs_wells" );
    const auto project = load_xml( "ogs_wells/ogs_wells.prj" );
    const auto source = select( project, "//source_terms/source_term" );
    check( text( source.child( "type" ) ) == "Nodal"
               && text( source.child( "mesh" ) ) == "ogs_wells_well_injector",
        "A Nodal source term on the well mesh" );
    const auto rate = parameter( project, text( source.child( "parameter" ) ) );
    check( text( rate.child( "type" ) ) == "Constant"
               && std::stod( text( rate.child( "value" ) ) ) == 1.,
        "The rate is split evenly over the well vertices" );
}

bool has_project_file( const std::filesystem::path& directory )
{
    if( !std::filesystem::exists( directory ) )
    {
        return false;
    }
    return absl::c_any_of( std::filesystem::directory_iterator{ directory },
        []( const std::filesystem::directory_entry& entry ) {
            return entry.path().extension() == ".prj";
        } );
}

void test_ogs_ht_missing_thermal()
{
    const auto model = picasso_with_boundary();
    auto problem = thermal_problem();
    auto rock = problem.materials().begin()->second;
    rock.thermal.reset();
    geode::PhysicalProblemBuilder{ problem }.set_material(
        problem.materials().begin()->first, rock );
    std::string message;
    std::optional< geode::OpenGeodeException::TYPE > type;
    try
    {
        geode_unused(
            export_project( model, problem, "ogs_ht_missing_thermal" ) );
    }
    catch( const geode::OpenGeodeException& exception )
    {
        message = exception.what();
        type = exception.type();
    }
    check( type == geode::OpenGeodeException::TYPE::data,
        "A material without thermal properties is a data error" );
    check( absl::StrContains(
               message, "needs thermal properties for a thermal problem" ),
        absl::StrCat( "A material without thermal properties must be "
                      "refused in HT, got: ",
            message ) );
    check( !has_project_file( "ogs_ht_missing_thermal" ),
        "No .prj must be written for a refused thermal problem" );
}

// Points near the first vertex of each given polyhedron of the model
std::unique_ptr< geode::PointSet3D > well_perforations(
    const geode::BRep& model, absl::Span< const geode::index_t > polyhedra )
{
    const auto [solid, mappings] = geode::convert_brep_into_solid( model );
    auto well = geode::PointSet3D::create();
    auto builder = geode::PointSetBuilder3D::create( *well );
    for( const auto polyhedron : polyhedra )
    {
        const auto& point =
            solid->point( solid->polyhedron_vertex( { polyhedron, 0 } ) );
        builder->create_point(
            point
            + ( solid->polyhedron_barycenter( polyhedron ) - point ) * 0.01 );
    }
    return well;
}

// A 3 vertex injector and a 1 vertex producer
pugi::xml_document export_rate_schedule( std::string_view name,
    const geode::Schedule& schedule,
    absl::Span< const geode::SourceTerm > sources )
{
    const auto model = picasso_with_boundary();
    auto problem = single_phase_problem( 0. );
    geode::PhysicalProblemBuilder builder{ problem };
    builder.set_schedule( schedule );
    for( const auto& source : sources )
    {
        builder.add_source_term( source );
    }
    std::filesystem::remove_all( name );
    geode::BRepOgsSimulator simulator;
    const auto injector = well_perforations( model, { 0, 100, 200 } );
    const auto producer = well_perforations( model, { 50 } );
    simulator.add_well_perforations( *injector, "injector" );
    simulator.add_well_perforations( *producer, "producer" );
    simulator.add_well_perforations( *producer, "steady" );
    const auto outside = geode::PointSet3D::create();
    geode::PointSetBuilder3D::create( *outside )
        ->create_point( geode::Point3D{ { 1e6, 1e6, 1e6 } } );
    simulator.add_well_perforations( *outside, "outside" );
    simulator.write_inputs( model, problem, name );
    return load_xml( absl::StrCat( name, "/", name, ".prj" ) );
}

std::vector< double > real_list( const pugi::xml_node& node )
{
    std::vector< double > values;
    for( const auto token :
        absl::StrSplit( node.text().get(), ' ', absl::SkipEmpty() ) )
    {
        values.push_back( std::stod( std::string{ token } ) );
    }
    return values;
}

pugi::xml_node source_rate(
    const pugi::xml_document& project, std::string_view well_mesh )
{
    return parameter(
        project, select_text( project, absl::StrCat( "//source_term[mesh='",
                                           well_mesh, "']/parameter" ) ) );
}

void test_ogs_source_rate_schedule()
{
    const std::array< geode::SourceTerm, 4 > sources{
        geode::SourceTerm{ "injector", "water",
            { { 0., 9. }, { 3e4, 0. }, { 7e4, 3. }, { 2e5, 6. } } },
        geode::SourceTerm{ "producer", "water", { { 0., -1. }, { 3e4, -2. } } },
        // No rate change, and no vertex in the model
        geode::SourceTerm{ "steady", "water", { { 0., -3. }, { 1e4, -3. } } },
        geode::SourceTerm{ "outside", "water", { { 0., -1. }, { 2e4, -2. } } }
    };
    auto project = export_rate_schedule(
        "ogs_source_schedule", { 0., 1e5, 1e3, 1e4 }, sources );
    const auto rate =
        source_rate( project, "ogs_source_schedule_well_injector" );
    check( text( rate.child( "type" ) ) == "CurveScaled",
        "A rate schedule is a CurveScaled parameter" );
    const auto scale = parameter( project, text( rate.child( "parameter" ) ) );
    check( text( scale.child( "type" ) ) == "Constant"
               && std::fabs(
                      std::stod( text( scale.child( "value" ) ) ) - 1. / 3. )
                      <= 1e-12,
        "The rates are split evenly over the well vertices" );
    const auto curve =
        select( project, absl::StrCat( "//curves/curve[name='",
                             text( rate.child( "curve" ) ), "']" ) );
    check( real_list( curve.child( "values" ) )
               == std::vector< double >{ 9., 9., 0., 0., 3., 3., 6. },
        "The curve holds each rate until the next time" );
    const auto coords = real_list( curve.child( "coords" ) );
    const std::vector< double > expected{ 0., 30000.03, 30000.06, 70000.03,
        70000.06, 200000.1, 200000.2 };
    check( absl::c_equal( coords, expected,
               []( double value, double reference ) {
                   return std::fabs( value - reference ) <= 1e-9 * reference;
               } ),
        "Each rate starts just after its time" );
    check( project.select_nodes( "//curves/curve" ).size() == 3,
        "One curve per exported source" );
    // Both wells change at 3e4 s, and the change at 2e5 s is after the end
    check( real_list( select( project, "//output/fixed_output_times" ) )
               == std::vector< double >{ 3e4, 5e4, 7e4, 1e5 },
        "A time step ends at each rate change of the simulation" );
}

void test_ogs_source_single_time()
{
    const std::array< geode::SourceTerm, 1 > sources{ geode::SourceTerm{
        "injector", "water", { { 0., 3. } } } };
    auto project = export_rate_schedule(
        "ogs_source_single", { 0., 1e5, 1e3, 1e4 }, sources );
    const auto rate = source_rate( project, "ogs_source_single_well_injector" );
    check( text( rate.child( "type" ) ) == "Constant"
               && std::stod( text( rate.child( "value" ) ) ) == 1.
               && project.select_nodes( "//curves" ).empty(),
        "A single rate is constant" );
}

// 1e-6 s is lost by rounding at these times
void test_ogs_source_large_times()
{
    const std::array< geode::SourceTerm, 1 > sources{ geode::SourceTerm{
        "injector", "water", { { 0., 9. }, { 3e10, 0. }, { 3.1e10, 3. } } } };
    const auto project = export_rate_schedule(
        "ogs_source_large", { 0., 1e11, 1e6, 1e9 }, sources );
    const auto coords = real_list( select( project, "//curves/curve/coords" ) );
    check( coords.size() == 5 && coords[1] > 3e10 && coords[3] > 3.1e10
               && std::adjacent_find(
                      coords.begin(), coords.end(), std::greater_equal<>{} )
                      == coords.end(),
        "The rates should start after large times" );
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

void check_short_stages( std::string_view name,
    const geode::Schedule& schedule,
    const std::vector< double >& times )
{
    const std::array< geode::SourceTerm, 1 > sources{ geode::SourceTerm{
        "injector", "water", unit_rates( times ) } };
    const auto project = export_rate_schedule( name, schedule, sources );
    const auto coords = real_list( select( project, "//curves/curve/coords" ) );
    check( coords.size() == 2 * times.size() - 1
               && std::adjacent_find(
                      coords.begin(), coords.end(), std::greater_equal<>{} )
                      == coords.end(),
        absl::StrCat( name, ": the curve times should increase" ) );
    for( const auto change : geode::Range{ 1, times.size() } )
    {
        check( coords[2 * change - 1] > times[change]
                   && coords[2 * change] < times[change] + 1.,
            absl::StrCat( name, ": each rate starts just after its time" ) );
    }
}

void test_ogs_source_short_stages()
{
    check_short_stages(
        "ogs_source_short_last", { 0., 1e10 + 5000., 1e6, 1e9 }, { 0., 1e10 } );
    check_short_stages( "ogs_source_long_history", { 0., 1e5, 1e3, 1e4 },
        { -1e10, -10., 100. } );
    // Stages of 20 minutes after one million years
    constexpr double START{ 3.15576e13 };
    check_short_stages( "ogs_source_late_stages",
        { START, START + 3600., 100., 400. },
        { START, START + 1200., START + 2400. } );
}

void test_ogs_ht_source_terms()
{
    const auto model = picasso_with_boundary();
    auto problem = thermal_problem();
    geode::PhysicalProblemBuilder builder{ problem };
    builder.add_source_term(
        { "injector", "water", { { 0., -1. }, { 10., 2. } } } );
    builder.add_source_term(
        { "producer", "water", { { 0., -1. }, { 10., -2. } } } );
    const auto injector = well_perforations( model, { 0, 100 } );
    const auto producer = well_perforations( model, { 200 } );
    geode::BRepOgsSimulator simulator;
    simulator.add_well_perforations( *injector, "injector" );
    simulator.add_well_perforations( *producer, "producer" );
    const auto report = simulator.check( model, problem );
    std::vector< std::string > subjects;
    for( const auto& issue : report.issues() )
    {
        if( !issue.is_error()
            && absl::StrContains( issue.message, "local temperature" ) )
        {
            subjects.push_back( issue.subject );
        }
    }
    check( report.is_simulable() && subjects.size() == 1
               && subjects.front() == "Source term on well \"injector\"",
        absl::StrCat( "One local temperature warning, on the injector:\n",
            report.string() ) );
    std::filesystem::remove_all( "ogs_ht_wells" );
    simulator.write_inputs( model, problem, "ogs_ht_wells" );
    check( has_project_file( "ogs_ht_wells" ),
        "A thermal problem with an injecting well is exported" );
}

// Two hexahedra Blocks sharing the face x = 1, top face first if mirrored
geode::BRep two_hexahedra_brep( bool mirrored = false )
{
    geode::BRep model;
    geode::BRepBuilder builder{ model };
    builder.create_unique_vertices( 12 );
    const auto unique_vertex = []( geode::index_t x, geode::index_t y,
                                   geode::index_t z ) {
        return x + 3 * ( y + 2 * z );
    };
    for( const geode::index_t block_x : { 0, 1 } )
    {
        const auto& block = model.block( builder.add_block(
            geode::OpenGeodeHybridSolid3D::impl_name_static() ) );
        auto mesh_builder =
            builder.block_mesh_builder< geode::HybridSolid3D >( block );
        geode::index_t vertex{ 0 };
        for( const geode::index_t z : { 0, 1 } )
        {
            for( const auto& [dx, y] :
                std::array< std::pair< geode::index_t, geode::index_t >, 4 >{
                    { { 0, 0 }, { 1, 0 }, { 1, 1 }, { 0, 1 } } } )
            {
                mesh_builder->create_point( geode::Point3D{
                    { 1. * ( block_x + dx ), 1. * y, 1. * z } } );
                builder.set_unique_vertex( { block.component_id(), vertex++ },
                    unique_vertex( block_x + dx, y, z ) );
            }
        }
        if( mirrored )
        {
            mesh_builder->create_hexahedron( { 4, 5, 6, 7, 0, 1, 2, 3 } );
        }
        else
        {
            mesh_builder->create_hexahedron( { 0, 1, 2, 3, 4, 5, 6, 7 } );
        }
    }
    return model;
}

void test_ogs_initial_pressure()
{
    const auto model = two_hexahedra_brep();
    auto problem = single_phase_problem( 0. );
    const auto uniform = export_project( model, problem, "ogs_uniform_p0" );
    const auto initial = select_text(
        uniform, "//process_variables/process_variable/initial_condition" );
    check( text( parameter( uniform, initial ).child( "type" ) ) == "Constant",
        "One initial pressure gives a Constant parameter" );
    geode::PhysicalProblemBuilder{ problem }.add_initial_condition(
        std::make_shared< geode::UniformInitialCondition >(
            std::vector< geode::uuid >{ ( *model.blocks().begin() ).id() },
            2e7 ) );
    const auto varying = export_project( model, problem, "ogs_varying_p0" );
    const auto field = parameter( varying,
        select_text( varying,
            "//process_variables/process_variable/initial_condition" ) );
    check( text( field.child( "type" ) ) == "MeshNode"
               && text( field.child( "field_name" ) ) == "initial_pressure",
        "Several initial pressures give a MeshNode parameter" );
    const auto values = read_vtu_values< double >(
        "ogs_varying_p0/ogs_varying_p0.vtu", "initial_pressure" );
    check( values.size() == 12, "One initial pressure per vertex" );
    check( values[0] == 2e7 && values[1] == 1.5e7 && values[2] == 1e7,
        "Shared vertices get the mean of their cells" );
}

// Warning of the checker that OGS ignores the property
bool has_ignored_warning(
    const geode::SimulationReport& report, std::string_view property )
{
    return absl::c_any_of(
        report.issues(), [&property]( const geode::SimulationIssue& issue ) {
            return !issue.is_error() && issue.subject == property
                   && absl::StrContains( issue.message, "ignored by OGS" );
        } );
}

// Error whose subject or message names the text
bool has_error_about(
    const geode::SimulationReport& report, std::string_view about )
{
    return absl::c_any_of(
        report.issues(), [&about]( const geode::SimulationIssue& issue ) {
            return issue.is_error()
                   && ( absl::StrContains( issue.subject, about )
                        || absl::StrContains( issue.message, about ) );
        } );
}

void test_ogs_boundary_temperature_values()
{
    {
        auto model = picasso_with_boundary();
        add_constant_boundary( model, east_surfaces( model ),
            geode::PHYSICAL_PROPERTY_NAME::boundary_temperature, -10. );
        const auto report = ogs_report( thermal_problem(), model );
        check( !report.is_simulable()
                   && has_error_about( report, "boundary_temperature" ),
            absl::StrCat( "A negative boundary temperature is refused in "
                          "HT:\n",
                report.string() ) );
    }
    auto model = picasso_with_boundary();
    const geode::uuid attribute_id;
    geode::AttributeValues< double > values;
    values.default_value = 350.;
    for( const auto& block : model.blocks() )
    {
        block.mesh()
            .polyhedron_attribute_manager()
            .create_attribute< geode::ConstantAttribute, double >(
                "temperature", attribute_id, values, {} );
    }
    geode::BRepBuilder{ model }.set_physical_property(
        geode::PHYSICAL_PROPERTY_NAME::boundary_temperature,
        geode::Block3D::component_type_static(), attribute_id );
    const auto report = ogs_report( thermal_problem(), model );
    check( !report.is_simulable()
               && has_error_about( report, "boundary_temperature" ),
        absl::StrCat( "A boundary temperature on Blocks is refused in HT:\n",
            report.string() ) );
}

// Warnings that OGS lets the temperature evolve on pressure boundaries
geode::index_t nb_free_temperature_warnings(
    const geode::SimulationReport& report )
{
    return static_cast< geode::index_t >( absl::c_count_if(
        report.issues(), []( const geode::SimulationIssue& issue ) {
            return !issue.is_error() && issue.subject == "Boundary conditions"
                   && absl::StrContains( issue.message,
                       "pressure boundaries without boundary_temperature" );
        } ) );
}

void test_ogs_pressure_boundary_without_temperature()
{
    auto model = picasso_with_boundary();
    const auto pressure_only = ogs_report( thermal_problem(), model );
    check( pressure_only.is_simulable()
               && nb_free_temperature_warnings( pressure_only ) == 1,
        absl::StrCat( "One warning for pressure boundaries without "
                      "temperature in HT:\n",
            pressure_only.string() ) );
    const auto isothermal = ogs_report( single_phase_problem( 0. ), model );
    check( nb_free_temperature_warnings( isothermal ) == 0,
        "No free temperature warning without HT" );
    add_constant_boundary( model, east_surfaces( model ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_temperature, 350. );
    const auto with_temperature = ogs_report( thermal_problem(), model );
    check( nb_free_temperature_warnings( with_temperature ) == 0,
        absl::StrCat( "No free temperature warning when every pressure "
                      "Surface has a temperature:\n",
            with_temperature.string() ) );
}

void test_ogs_boundary_temperature()
{
    auto model = picasso_with_boundary();
    add_constant_boundary( model, east_surfaces( model ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_temperature, 350. );
    const auto project =
        export_project( model, thermal_problem(), "ogs_ht_boundary" );
    const auto temperature_files =
        boundary_files( "ogs_ht_boundary", "boundary_temperature" );
    check( temperature_files.size() == 1,
        "A thermal problem gets one boundary_temperature mesh" );
    check( boundary_files( "ogs_ht_boundary", "boundary_pressure" ).size() == 1,
        "A thermal problem keeps its boundary_pressure mesh" );
    const auto conditions = project.select_nodes(
        "//process_variable[name='temperature']/boundary_conditions/"
        "boundary_condition" );
    check( conditions.size() == 1,
        "One Dirichlet condition on temperature for the east Surfaces" );
    const auto condition = conditions.first().node();
    check( text( condition.child( "type" ) ) == "Dirichlet"
               && text( condition.child( "mesh" ) )
                      == std::filesystem::path{ temperature_files.front() }
                          .stem()
                          .string(),
        "The temperature Dirichlet is on the boundary_temperature mesh" );
    const auto value =
        parameter( project, text( condition.child( "parameter" ) ) );
    check( text( value.child( "type" ) ) == "Constant"
               && std::stod( text( value.child( "value" ) ) ) == 350.,
        "The temperature Dirichlet value is the Surface value" );
    const auto isothermal = export_project(
        model, single_phase_problem( 0. ), "ogs_isothermal_boundary" );
    check( boundary_files( "ogs_isothermal_boundary", "boundary_temperature" )
               .empty(),
        "An isothermal problem gets no boundary_temperature mesh" );
    check( !select( isothermal, "//process_variable[name='temperature']" ),
        "An isothermal problem has no temperature process variable" );
    check(
        select_text( isothermal, "//processes/process/type" ) == "LIQUID_FLOW",
        "An isothermal problem with boundary_temperature stays LIQUID_FLOW" );
    const auto isothermal_report =
        ogs_report( single_phase_problem( 0. ), model );
    check( has_ignored_warning( isothermal_report, "boundary_temperature" ),
        absl::StrCat( "An isothermal problem warns that boundary_temperature "
                      "is ignored:\n",
            isothermal_report.string() ) );
    const auto two_phase_report = ogs_report( two_phase_problem(), model );
    check( has_ignored_warning( two_phase_report, "boundary_temperature" ),
        absl::StrCat( "Two-phase flow warns that boundary_temperature is "
                      "ignored:\n",
            two_phase_report.string() ) );
    const auto thermal_report = ogs_report( thermal_problem(), model );
    check( !has_ignored_warning( thermal_report, "boundary_temperature" ),
        "HT reads boundary_temperature" );
}

void test_ogs_initial_temperature()
{
    const auto model = two_hexahedra_brep();
    auto problem = thermal_problem();
    const auto uniform = export_project( model, problem, "ogs_uniform_t0" );
    check( !absl::StrContains( read_file( "ogs_uniform_t0/ogs_uniform_t0.vtu" ),
               "Name=\"initial_temperature\"" ),
        "One initial temperature gives no initial_temperature array" );
    const auto uniform_initial = parameter( uniform,
        select_text( uniform,
            "//process_variable[name='temperature']/initial_condition" ) );
    check( text( uniform_initial.child( "type" ) ) == "Constant"
               && std::stod( text( uniform_initial.child( "value" ) ) ) == 300.,
        "One initial temperature gives a Constant parameter" );
    geode::PhysicalProblemBuilder{ problem }.add_initial_condition(
        std::make_shared< geode::UniformInitialCondition >(
            std::vector< geode::uuid >{ ( *model.blocks().begin() ).id() }, 1e7,
            320. ) );
    const auto varying = export_project( model, problem, "ogs_varying_t0" );
    const auto field = parameter( varying,
        select_text( varying,
            "//process_variable[name='temperature']/initial_condition" ) );
    check( text( field.child( "type" ) ) == "MeshNode"
               && text( field.child( "mesh" ) ) == "ogs_varying_t0"
               && text( field.child( "field_name" ) ) == "initial_temperature",
        "Several initial temperatures give a MeshNode parameter" );
    const std::string bulk{ "ogs_varying_t0/ogs_varying_t0.vtu" };
    check( absl::StrContains( vtu_array_tag( bulk, "initial_temperature" ),
               "type=\"Float64\"" ),
        "initial_temperature must be Float64" );
    const auto values =
        read_vtu_values< double >( bulk, "initial_temperature" );
    check( values.size() == 12, "One initial temperature per vertex" );
    check( values[0] == 320. && values[1] == 310. && values[2] == 300.,
        "Shared vertices get the mean of their cell temperatures" );
    check( !absl::StrContains( read_file( bulk ), "Name=\"initial_pressure\"" ),
        "A uniform initial pressure gives no initial_pressure array" );
}

// XPath of a named property below its owner
std::string property_path( std::string_view name )
{
    return absl::StrCat( "/properties/property[name='", name, "']" );
}

pugi::xml_node medium_property(
    const pugi::xml_document& project, std::string_view name )
{
    return select( project, absl::StrCat( "//medium", property_path( name ) ) );
}

pugi::xml_node solid_property(
    const pugi::xml_document& project, std::string_view name )
{
    return select( project,
        absl::StrCat( "//phase[type='Solid']", property_path( name ) ) );
}

pugi::xml_node liquid_property(
    const pugi::xml_document& project, std::string_view name )
{
    return select( project, absl::StrCat( "//phase[type='AqueousLiquid']",
                                property_path( name ) ) );
}

bool is_constant(
    const pugi::xml_node& property, std::string_view expected_value )
{
    return text( property.child( "type" ) ) == "Constant"
           && text( property.child( "value" ) ) == expected_value;
}

// Constant whose value reads back exactly to expected_value
bool is_constant( const pugi::xml_node& property, double expected_value )
{
    return text( property.child( "type" ) ) == "Constant"
           && std::stod( text( property.child( "value" ) ) ) == expected_value;
}

void test_ogs_ht_project()
{
    const auto model = picasso_with_boundary();
    const auto project =
        export_project( model, thermal_problem(), "ogs_ht_project" );
    check( select_text( project, "//processes/process/type" ) == "HT",
        "HT process" );
    const auto variables =
        select( project, "//processes/process/process_variables" );
    check( std::string{ variables.first_child().name() } == "temperature"
               && text( variables.first_child() ) == "temperature"
               && text( variables.child( "pressure" ) ) == "pressure",
        "HT process variables: temperature first, then pressure" );
    check( select_text( project, "//processes/process/equation_balance_type" )
               == "mass",
        "HT mass balance" );
    check( is_constant(
               medium_property( project, "thermal_conductivity" ), "2 2 3" ),
        "The medium conductivity is the diagonal rock conductivity" );
    for( const auto* const name : { "thermal_longitudinal_dispersivity",
             "thermal_transversal_dispersivity" } )
    {
        check( is_constant( medium_property( project, name ), "0" ),
            absl::StrCat( name, " is 0" ) );
    }
    check( is_constant( solid_property( project, "storage" ),
               geode::internal::ogs_storage( 0.2, 1e-9 ) ),
        "The Solid storage is porosity times pore compressibility" );
    check( is_constant( solid_property( project, "density" ), "1" ),
        "The Solid density is 1" );
    check( is_constant(
               solid_property( project, "specific_heat_capacity" ), "2000000" ),
        "The Solid heat capacity is the rock volumetric heat capacity" );
    check(
        is_constant( solid_property( project, "thermal_conductivity" ), "0" ),
        "The Solid conductivity is 0" );
    check( !medium_property( project, "storage" )
               && !medium_property( project, "reference_temperature" ),
        "The HT medium has no storage nor reference_temperature" );
    check( is_constant(
               liquid_property( project, "specific_heat_capacity" ), "4182" ),
        "The liquid heat capacity is the fluid one" );
    check(
        is_constant( liquid_property( project, "thermal_conductivity" ), "0" ),
        "The liquid conductivity is 0" );
    const auto convergence = select( project, "//convergence_criterion" );
    check( text( convergence.child( "type" ) ) == "PerComponentDeltaX"
               && text( convergence.child( "norm_type" ) ) == "NORM2"
               && text( convergence.child( "reltols" ) ) == "1e-10 1e-10",
        "HT convergence is PerComponentDeltaX on temperature and pressure" );
    const auto nonlinear =
        select( project, "//nonlinear_solvers/nonlinear_solver" );
    check( text( nonlinear.child( "type" ) ) == "Picard"
               && text( nonlinear.child( "max_iter" ) ) == "50",
        "HT Picard with 50 iterations" );
    std::vector< std::string > outputs;
    for( const auto& variable :
        project.select_nodes( "//output/variables/variable" ) )
    {
        outputs.push_back( text( variable.node() ) );
    }
    check( outputs == std::vector< std::string >{ "temperature", "pressure" },
        "HT outputs temperature and pressure" );
}

// Exponent of an Exponential law
struct ExpectedExponent
{
    std::string_view variable;
    double factor;
    double reference_condition;
};

void check_exponential( const pugi::xml_node& law,
    const ExpectedExponent& expected,
    std::string_view message )
{
    const auto exponent = law.child( "exponent" );
    check( text( law.child( "type" ) ) == "Exponential"
               && text( law.child( "offset" ) ) == "0"
               && text( exponent.child( "variable_name" ) ) == expected.variable
               && std::stod( text( exponent.child( "factor" ) ) )
                      == expected.factor
               && std::stod( text( exponent.child( "reference_condition" ) ) )
                      == expected.reference_condition,
        message );
}

// Exponential law on the temperature with this factor, reference 300 K
void check_temperature_exponential(
    const pugi::xml_node& law, double factor, std::string_view message )
{
    check_exponential( law, { "temperature", factor, 300. }, message );
}

// Function law of pressure and temperature, with a dvalue for each
void check_function_law( const pugi::xml_node& law, std::string_view message )
{
    std::vector< std::string > variables;
    for( const auto& dvalue : law.children( "dvalue" ) )
    {
        variables.emplace_back( text( dvalue.child( "variable_name" ) ) );
    }
    check( text( law.child( "type" ) ) == "Function"
               && !text( law.child( "value" ).child( "expression" ) ).empty()
               && variables
                      == std::vector< std::string >{ "liquid_phase_pressure",
                          "temperature" },
        absl::StrCat( message, ": Function with a pressure and a "
                               "temperature dvalue" ) );
}

void test_ogs_ht_fluid_laws()
{
    const auto model = picasso_with_boundary();
    FluidFactors expansion;
    expansion.thermal.thermal_expansion = 3e-4;
    const auto expanding = export_project(
        model, thermal_fluid_problem( expansion ), "ogs_ht_expansion" );
    check_temperature_exponential( liquid_property( expanding, "density" ),
        -3e-4, "A thermal expansion alone gives an Exponential density on T" );
    check( is_constant( liquid_property( expanding, "viscosity" ), "0.001" ),
        "No viscosity factor gives a Constant viscosity" );

    FluidFactors compressibility;
    compressibility.compressibility = 4.5e-10;
    const auto compressible_only = export_project( model,
        thermal_fluid_problem( compressibility ), "ogs_ht_compressibility" );
    check_exponential( liquid_property( compressible_only, "density" ),
        { "liquid_phase_pressure", 4.5e-10, 1e5 },
        "A compressibility alone gives an Exponential density on the "
        "pressure, at the fluid reference pressure" );

    FluidFactors both = expansion;
    both.compressibility = 4.5e-10;
    const auto both_problem = thermal_fluid_problem( both );
    const auto compressible =
        export_project( model, both_problem, "ogs_ht_density_function" );
    check_function_law( liquid_property( compressible, "density" ),
        "Compressibility and expansion" );

    FluidFactors viscous;
    viscous.thermal.viscosity_temperature_coefficient = 0.02;
    const auto viscous_project = export_project(
        model, thermal_fluid_problem( viscous ), "ogs_ht_viscosity" );
    check_temperature_exponential(
        liquid_property( viscous_project, "viscosity" ), -0.02,
        "A viscosity temperature coefficient alone gives an Exponential "
        "viscosity on T" );
    check( is_constant( liquid_property( viscous_project, "density" ), "1000" ),
        "No density factor gives a Constant density" );

    viscous.viscosibility = 1e-9;
    const auto viscous_problem = thermal_fluid_problem( viscous );
    const auto function_viscosity =
        export_project( model, viscous_problem, "ogs_ht_viscosity_function" );
    check_function_law( liquid_property( function_viscosity, "viscosity" ),
        "Viscosibility and viscosity temperature coefficient" );
}

void test_ogs_ht_porosity_field()
{
    auto model = picasso_with_boundary();
    const geode::uuid attribute_id;
    geode::AttributeValues< double > values;
    values.default_value = 0.25;
    for( const auto& block : model.blocks() )
    {
        block.mesh()
            .polyhedron_attribute_manager()
            .create_attribute< geode::VariableAttribute, double >(
                "poro", attribute_id, values, {} );
    }
    geode::BRepBuilder{ model }.set_physical_property(
        geode::PHYSICAL_PROPERTY_NAME::porosity,
        geode::Block3D::component_type_static(), attribute_id );
    const auto project =
        export_project( model, thermal_problem(), "ogs_ht_porosity_field" );
    const auto storage = solid_property( project, "storage" );
    check( text( storage.child( "type" ) ) == "Parameter"
               && text( storage.child( "parameter_name" ) ) == "storage",
        "A porosity field gives a Parameter Solid storage" );
    const auto field = parameter( project, "storage" );
    check( text( field.child( "type" ) ) == "MeshElement"
               && text( field.child( "field_name" ) ) == "storage",
        "The storage parameter is MeshElement on the storage array" );
    check( !medium_property( project, "storage" ),
        "The HT medium has no storage" );
}

void test_ogs_solver_options()
{
    const auto model = picasso_with_boundary();
    auto problem = single_phase_problem( 0. );
    geode::PhysicalProblemBuilder{ problem }.set_solver_option(
        "ogs", "linear/solver_type", "BiCGSTAB" );
    geode::PhysicalProblemBuilder{ problem }.set_solver_option(
        "ogs", "nonlinear/max_iter", "7" );
    const auto project = export_project( model, problem, "ogs_options" );
    check( select_text( project, "//linear_solvers/linear_solver/eigen/"
                                 "solver_type" )
               == "BiCGSTAB",
        "A linear option sets the element text" );
    check(
        select_text( project, "//nonlinear_solvers/nonlinear_solver/max_iter" )
            == "7",
        "A nonlinear option sets the element text" );
}

// Unique vertices of a Surface
absl::flat_hash_set< geode::index_t > surface_unique_vertices(
    const geode::BRep& model, const geode::Surface3D& surface )
{
    absl::flat_hash_set< geode::index_t > vertices;
    for( const auto vertex : geode::Range{ surface.mesh().nb_vertices() } )
    {
        vertices.insert(
            model.unique_vertex( { surface.component_id(), vertex } ) );
    }
    return vertices;
}

// The first Surface of the model and a Surface sharing vertices with it
std::array< geode::uuid, 2 > touching_surfaces( const geode::BRep& model )
{
    const auto& first = *model.surfaces().begin();
    const auto first_vertices = surface_unique_vertices( model, first );
    for( const auto& surface : model.surfaces() )
    {
        if( surface.id() == first.id() )
        {
            continue;
        }
        if( absl::c_any_of( surface_unique_vertices( model, surface ),
                [&first_vertices]( geode::index_t vertex ) {
                    return first_vertices.contains( vertex );
                } ) )
        {
            return { first.id(), surface.id() };
        }
    }
    check( false, "A Surface should touch the first one" );
    return {};
}

// The two touching Surfaces get a different constant value of the property
void add_conflicting_boundary( geode::BRep& model,
    geode::PHYSICAL_PROPERTY_NAME property,
    const std::array< double, 2 >& values )
{
    const auto surfaces = touching_surfaces( model );
    const geode::uuid attribute_id;
    for( const auto index : geode::LRange{ 2 } )
    {
        geode::AttributeValues< double > attribute_values;
        attribute_values.default_value = values[index];
        model.surface( surfaces[index] )
            .mesh()
            .polygon_attribute_manager()
            .create_attribute< geode::ConstantAttribute, double >(
                geode::physical_property_string( property ), attribute_id,
                attribute_values, {} );
    }
    geode::BRepBuilder{ model }.set_physical_property(
        property, geode::Surface3D::component_type_static(), attribute_id );
}

// Warnings on Surfaces sharing vertices with different values of a property
geode::index_t nb_conflicts(
    const geode::SimulationReport& report, std::string_view property )
{
    geode::index_t count{ 0 };
    for( const auto& issue : report.issues() )
    {
        if( !issue.is_error() && issue.subject == property
            && absl::StrContains( issue.message, "share vertices" ) )
        {
            count++;
        }
    }
    return count;
}

void test_ogs_conflicting_dirichlet()
{
    auto model = load_picasso();
    add_conflicting_boundary(
        model, geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, { 1e5, 2e5 } );
    const auto report = ogs_report( single_phase_problem( 0. ), model );
    check( report.is_simulable()
               && nb_conflicts( report, "boundary_pressure" ) == 1,
        absl::StrCat( "One warning per pair of conflicting Surfaces:\n",
            report.string() ) );
}

void test_ogs_conflicting_temperature()
{
    auto model = picasso_with_boundary();
    add_conflicting_boundary( model,
        geode::PHYSICAL_PROPERTY_NAME::boundary_temperature, { 300., 350. } );
    const auto report = ogs_report( thermal_problem(), model );
    check( report.is_simulable()
               && nb_conflicts( report, "boundary_temperature" ) == 1,
        absl::StrCat( "One temperature warning per pair of conflicting "
                      "Surfaces in HT:\n",
            report.string() ) );
    const auto isothermal = ogs_report( single_phase_problem( 0. ), model );
    check( nb_conflicts( isothermal, "boundary_temperature" ) == 0,
        absl::StrCat( "No temperature conflict when the temperature is "
                      "ignored:\n",
            isothermal.string() ) );
}

void test_ogs_run_twice()
{
    const auto model = picasso_with_boundary();
    const auto problem = single_phase_problem( 4.5e-10 );
    std::filesystem::remove_all( "ogs_twice" );
    const geode::BRepOgsSimulator simulator;
    simulator.write_inputs( model, problem, "ogs_twice" );
    std::vector< std::string > first;
    std::vector< std::string > names;
    for( const auto& entry :
        std::filesystem::directory_iterator{ "ogs_twice" } )
    {
        names.push_back( entry.path().string() );
    }
    std::sort( names.begin(), names.end() );
    for( const auto& name : names )
    {
        first.push_back( read_file( name ) );
    }
    simulator.write_inputs( model, problem, "ogs_twice" );
    for( const auto index : geode::Indices{ names } )
    {
        check( read_file( names[index] ) == first[index],
            absl::StrCat( names[index], " changed on the second write" ) );
    }
}

void test_ogs_structural_model_materials()
{
    geode::StructuralModel model{ picasso_with_boundary() };
    geode::StructuralModelBuilder builder{ model };
    const auto& unit_id = builder.add_stratigraphic_unit();
    std::vector< geode::uuid > unit_blocks;
    for( const auto& block : model.blocks() )
    {
        builder.add_block_in_stratigraphic_unit(
            block, model.stratigraphic_unit( unit_id ) );
        unit_blocks.push_back( block.id() );
        if( unit_blocks.size() == 2 )
        {
            break;
        }
    }
    auto problem = single_phase_problem( 0. );
    auto unit_material = rock_material( "unit" );
    unit_material.regions = { unit_id };
    geode::PhysicalProblemBuilder{ problem }.add_material( unit_material );
    // MaterialIDs are the positions of the materials, the unit one is last
    const auto unit_index = problem.materials().size() - 1;
    std::filesystem::remove_all( "ogs_units" );
    geode::StructuralModelOgsSimulator{}.write_inputs(
        model, problem, "ogs_units" );
    const auto material_ids = read_vtu_values< std::int32_t >(
        "ogs_units/ogs_units.vtu", "MaterialIDs" );
    geode::index_t cell{ 0 };
    for( const auto& block : model.blocks() )
    {
        const auto in_unit = absl::c_linear_search( unit_blocks, block.id() );
        for( const auto polyhedron :
            geode::Range{ block.mesh().nb_polyhedra() } )
        {
            geode_unused( polyhedron );
            check( ( material_ids[cell]
                       == static_cast< std::int32_t >( unit_index ) )
                       == in_unit,
                "Cells of the unit Blocks get the unit material" );
            cell++;
        }
    }
}

std::shared_ptr< geode::DeadOilFluid > varying_oil_fluid()
{
    geode::HydrocarbonPvtTable oil;
    oil.phase = geode::PHASE::oil;
    oil.pressures = { 1e5, 1e7, 2e7 };
    oil.formation_volume_factors = { 1.2, 1.1, 1.05 };
    oil.viscosities = { 2e-3, 1.5e-3, 1.4e-3 };
    return std::make_shared< geode::DeadOilFluid >(
        std::vector< geode::PHASE >{ geode::PHASE::water, geode::PHASE::oil },
        std::vector< geode::FluidComponent >{
            { "water", 0.018 }, { "oil", 0.2 } },
        std::vector< double >{ 1000., 800. },
        std::vector< geode::HydrocarbonPvtTable >{ oil },
        geode::WaterPvt{ 1e5, 1.01, 0., 1e-3 } );
}

geode::PhysicalProblem varying_oil_problem()
{
    auto problem = two_phase_problem();
    const_cast< geode::FlowModel& >( problem.flow() )
        .set_fluid( varying_oil_fluid() );
    return problem;
}

double expected_capillary_pressure(
    const geode::PhysicalProblem& problem, double water_fraction )
{
    const auto& fluid =
        dynamic_cast< const geode::DeadOilFluid& >( problem.fluid() );
    const std::array< double, 2 > composition{ water_fraction,
        1. - water_fraction };
    const auto saturation = geode::internal::water_saturation(
        fluid, geode::COMPOSITION_BASIS::mass, composition, 1e7 );
    return geode::internal::capillary_pressure(
        *problem.materials().begin()->second.capillary_pressure, saturation );
}

void test_ogs_two_phase_project()
{
    const auto model = two_hexahedra_brep();
    const auto problem = varying_oil_problem();
    const auto project = export_project( model, problem, "ogs_two_phase" );
    check( select_text( project, "//processes/process/type" )
               == "TWOPHASE_FLOW_PP",
        "TWOPHASE_FLOW_PP process" );
    for( const auto& property_name : { "saturation", "relative_permeability",
             "relative_permeability_nonwetting_phase" } )
    {
        const auto property = select(
            project, absl::StrCat( "//medium/properties/property[name='",
                         property_name, "']" ) );
        check( text( property.child( "type" ) ) == "Curve",
            absl::StrCat( property_name, " is a Curve" ) );
        const auto curve = select(
            project, absl::StrCat( "/OpenGeoSysProject/curves/curve[name='",
                         text( property.child( "curve" ) ), "']" ) );
        check( static_cast< bool >( curve ),
            absl::StrCat( "Curve of ", property_name, " must exist" ) );
        const auto coords = ascii_values< double >( curve.child( "coords" ) );
        const auto values = ascii_values< double >( curve.child( "values" ) );
        check( coords.size() == values.size() && coords.size() > 1,
            "As many coords as values" );
        for( const auto index : geode::Range{ 1, coords.size() } )
        {
            check( coords[index] > coords[index - 1],
                "Curve coords must strictly increase" );
        }
    }
    const auto density_curve = select(
        project, absl::StrCat( "/OpenGeoSysProject/curves/curve[name='",
                     select_text( project, "//phase[type='Gas']/properties/"
                                           "property[name='density']/curve" ),
                     "']" ) );
    const auto densities =
        ascii_values< double >( density_curve.child( "values" ) );
    check( ascii_values< double >( density_curve.child( "coords" ) )
                   == std::vector< double >{ 1e5, 1e7, 2e7 }
               && std::fabs( densities[0] - 800. / 1.2 ) < 1e-9
               && std::fabs( densities[2] - 800. / 1.05 ) < 1e-9,
        "Oil density is surface density / Bo at the PVT pressures" );
    const auto initial = parameter( project,
        select_text( project, "//process_variable[name='capillary_pressure']/"
                              "initial_condition" ) );
    check( text( initial.child( "type" ) ) == "Constant",
        "Uniform initial capillary pressure" );
    check( std::fabs( std::stod( text( initial.child( "value" ) ) )
                      - expected_capillary_pressure( problem, 0.3 ) )
               < 1e-6,
        "Initial capillary pressure is pc(Sw(composition))" );
}

void test_ogs_two_phase_boundary()
{
    auto model = picasso_with_boundary();
    add_constant_boundary( model, east_surfaces( model ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_water_fraction, 0.8 );
    const auto problem = varying_oil_problem();
    const auto project =
        export_project( model, problem, "ogs_two_phase_boundary" );
    const auto capillary = select( project,
        "//process_variable[name='capillary_pressure']/boundary_conditions/"
        "boundary_condition" );
    check( text( capillary.child( "type" ) ) == "Dirichlet",
        "Water fraction gives a Dirichlet on capillary_pressure" );
    const auto value =
        parameter( project, text( capillary.child( "parameter" ) ) );
    check( text( value.child( "type" ) ) == "Constant"
               && std::fabs( std::stod( text( value.child( "value" ) ) )
                             - expected_capillary_pressure( problem, 0.8 ) )
                      < 1e-6,
        "The capillary pressure comes from the water fraction" );
    const auto gas = select( project,
        "//process_variable[name='gas_pressure']/boundary_conditions/"
        "boundary_condition" );
    check( text( gas.child( "type" ) ) == "Dirichlet"
               && std::stod( text(
                      parameter( project, text( gas.child( "parameter" ) ) )
                          .child( "value" ) ) )
                      == 1e7,
        "Boundary pressure gives a Dirichlet on gas_pressure" );
}

void test_ogs_two_phase_permeability()
{
    const auto model = two_hexahedra_brep();
    auto problem = varying_oil_problem();
    auto material = problem.materials().begin()->second;
    material.permeability = std::array< double, 3 >{ 1e-13, 1e-13, 1e-13 };
    geode::PhysicalProblemBuilder{ problem }.set_material(
        problem.materials().begin()->first, material );
    const auto project =
        export_project( model, problem, "ogs_two_phase_permeability" );
    const auto property =
        select( project, "//medium/properties/property[name='permeability']" );
    const auto values =
        parameter( project, text( property.child( "parameter_name" ) ) );
    check( ascii_values< double >( values.child( "values" ) )
               == std::vector< double >{ 1e-13 },
        "Two-phase permeability is a scalar" );
    material.permeability = std::array< double, 3 >{ 1e-13, 1e-13, 1e-14 };
    geode::PhysicalProblemBuilder{ problem }.set_material(
        problem.materials().begin()->first, material );
    check_refused( problem, model, "isotropic permeability" );

    auto field_model = two_hexahedra_brep();
    const geode::uuid attribute_id;
    geode::AttributeValues< std::array< double, 3 > > field_values;
    field_values.default_value = { 1e-12, 1e-12, 1e-13 };
    for( const auto& block : field_model.blocks() )
    {
        block.mesh()
            .polyhedron_attribute_manager()
            .create_attribute< geode::VariableAttribute,
                std::array< double, 3 > >(
                "perm", attribute_id, field_values, {} );
    }
    geode::BRepBuilder{ field_model }.set_physical_property(
        geode::PHYSICAL_PROPERTY_NAME::permeability,
        geode::Block3D::component_type_static(), attribute_id );
    bool has_thrown{ false };
    try
    {
        geode_unused( export_project(
            field_model, varying_oil_problem(), "ogs_anisotropic_field" ) );
    }
    catch( const geode::OpenGeodeException& exception )
    {
        has_thrown = absl::StrContains( exception.what(), "isotropic" );
    }
    check( has_thrown,
        "An anisotropic permeability field must be refused in two-phase" );
}

// VTK cells must be positively oriented for OGS: det(v1 - v0, v3 - v0,
// v4 - v0) > 0 for hexahedra
void test_ogs_cell_orientation()
{
    const auto model = two_hexahedra_brep( true );
    std::filesystem::remove_all( "ogs_orientation" );
    geode::BRepOgsSimulator{}.write_inputs(
        model, single_phase_problem( 0. ), "ogs_orientation" );
    auto [solid, mappings] = geode::convert_brep_into_solid( model );
    const auto connectivity = read_vtu_values< std::int64_t >(
        "ogs_orientation/ogs_orientation.vtu", "connectivity" );
    check( connectivity.size() == 16, "Two hexahedra expected" );
    for( const geode::index_t cell : { 0, 1 } )
    {
        const auto point = [&]( geode::index_t local ) {
            return solid->point( static_cast< geode::index_t >(
                connectivity[8 * cell + local] ) );
        };
        const geode::Vector3D first{ point( 0 ), point( 1 ) };
        const geode::Vector3D second{ point( 0 ), point( 3 ) };
        const geode::Vector3D third{ point( 0 ), point( 4 ) };
        check( first.cross( second ).dot( third ) > 0,
            "Hexahedra must be positively oriented" );
    }
}

// Two hexahedra Blocks stacked along z (z = 1 shared), vertex order top face
// first, and a Surface on the x = 0 side of the upper Block
geode::BRep stacked_mirrored_hexahedra_brep()
{
    geode::BRep model;
    geode::BRepBuilder builder{ model };
    builder.create_unique_vertices( 12 );
    const auto unique_vertex = []( geode::index_t x, geode::index_t y,
                                   geode::index_t z ) {
        return x + 2 * ( y + 2 * z );
    };
    for( const geode::index_t block_z : { 0, 1 } )
    {
        const auto& block = model.block( builder.add_block(
            geode::OpenGeodeHybridSolid3D::impl_name_static() ) );
        auto mesh_builder =
            builder.block_mesh_builder< geode::HybridSolid3D >( block );
        geode::index_t vertex{ 0 };
        for( const geode::index_t dz : { 0, 1 } )
        {
            for( const auto& [x, y] :
                std::array< std::pair< geode::index_t, geode::index_t >, 4 >{
                    { { 0, 0 }, { 1, 0 }, { 1, 1 }, { 0, 1 } } } )
            {
                mesh_builder->create_point( geode::Point3D{
                    { 1. * x, 1. * y, 1. * ( block_z + dz ) } } );
                builder.set_unique_vertex( { block.component_id(), vertex++ },
                    unique_vertex( x, y, block_z + dz ) );
            }
        }
        mesh_builder->create_hexahedron( { 4, 5, 6, 7, 0, 1, 2, 3 } );
    }
    const auto& surface = model.surface( builder.add_surface(
        geode::OpenGeodePolygonalSurface3D::impl_name_static() ) );
    auto surface_builder =
        builder.surface_mesh_builder< geode::PolygonalSurface3D >( surface );
    geode::index_t vertex{ 0 };
    for( const auto& [y, z] :
        std::array< std::pair< geode::index_t, geode::index_t >, 4 >{
            { { 0, 1 }, { 1, 1 }, { 1, 2 }, { 0, 2 } } } )
    {
        surface_builder->create_point(
            geode::Point3D{ { 0., 1. * y, 1. * z } } );
        builder.set_unique_vertex(
            { surface.component_id(), vertex++ }, unique_vertex( 0, y, z ) );
    }
    surface_builder->create_polygon( { 0, 1, 2, 3 } );
    return model;
}

// Mirrored cells keep their neighbours: initial values are averaged over
// every cell around a vertex, and a boundary polygon gets its owning cell
void test_ogs_mirrored_adjacencies()
{
    auto model = stacked_mirrored_hexahedra_brep();
    add_constant_boundary( model,
        std::vector< geode::uuid >{ ( *model.surfaces().begin() ).id() },
        geode::PHYSICAL_PROPERTY_NAME::boundary_pressure, 1e7 );
    auto problem = single_phase_problem( 0. );
    geode::PhysicalProblemBuilder{ problem }.add_initial_condition(
        std::make_shared< geode::UniformInitialCondition >(
            std::vector< geode::uuid >{ ( *model.blocks().begin() ).id() },
            2e7 ) );
    geode_unused( export_project( model, problem, "ogs_mirrored" ) );
    const auto values = read_vtu_values< double >(
        "ogs_mirrored/ogs_mirrored.vtu", "initial_pressure" );
    check( values.size() == 12, "One initial pressure per vertex" );
    for( const geode::index_t shared : { 4, 5, 6, 7 } )
    {
        check( values[shared] == 1.5e7,
            "A vertex between stacked mirrored cells gets their mean" );
    }
    const auto boundary =
        load_xml( "ogs_mirrored/ogs_mirrored_boundary_pressure_0.vtu" );
    check(
        text( data_array( boundary, "CellData", "bulk_element_ids" ) ) == "1",
        "The boundary polygon belongs to the upper cell" );
}

void test_ogs_zero_entry_pressure()
{
    auto model = picasso_with_boundary();
    auto problem = two_phase_problem();
    auto material = problem.materials().begin()->second;
    material.capillary_pressure =
        std::make_shared< geode::BrooksCoreyCapillaryPressure >(
            std::vector< geode::PHASE >{
                geode::PHASE::water, geode::PHASE::oil },
            std::vector< double >{ 0.1, 0.2 }, std::vector< double >{ 0., 0. },
            std::vector< double >{ 2., 2. } );
    geode::PhysicalProblemBuilder{ problem }.set_material(
        problem.materials().begin()->first, material );
    check_refused( problem, model, "entry pressure" );
}

// Row of unit hexahedron Blocks along x, each face being a one-quad Surface
// named west, east, interface_<i>, south_<i>, north_<i>, bottom_<i> and
// top_<i>; with flipped, every Surface polygon has the opposite order
geode::BRep cube_row_brep( geode::index_t nb_blocks, bool flipped )
{
    geode::BRep model;
    geode::BRepBuilder builder{ model };
    builder.create_unique_vertices( 4 * ( nb_blocks + 1 ) );
    const auto unique_vertex = [nb_blocks]( geode::index_t x, geode::index_t y,
                                   geode::index_t z ) {
        return x + ( nb_blocks + 1 ) * ( y + 2 * z );
    };
    std::vector< geode::uuid > blocks;
    for( const auto block_x : geode::Range{ nb_blocks } )
    {
        const auto& block = model.block( builder.add_block(
            geode::OpenGeodeHybridSolid3D::impl_name_static() ) );
        blocks.push_back( block.id() );
        auto mesh_builder =
            builder.block_mesh_builder< geode::HybridSolid3D >( block );
        geode::index_t vertex{ 0 };
        for( const geode::index_t z : { 0, 1 } )
        {
            for( const auto& [dx, y] :
                std::array< std::pair< geode::index_t, geode::index_t >, 4 >{
                    { { 0, 0 }, { 1, 0 }, { 1, 1 }, { 0, 1 } } } )
            {
                mesh_builder->create_point( geode::Point3D{
                    { 1. * ( block_x + dx ), 1. * y, 1. * z } } );
                builder.set_unique_vertex( { block.component_id(), vertex++ },
                    unique_vertex( block_x + dx, y, z ) );
            }
        }
        mesh_builder->create_hexahedron( { 0, 1, 2, 3, 4, 5, 6, 7 } );
    }
    using Corner = std::array< geode::index_t, 3 >;
    const auto add_face = [&]( std::string_view name,
                              const std::array< Corner, 4 >& corners,
                              absl::Span< const geode::index_t > owners ) {
        const auto& surface = model.surface( builder.add_surface(
            geode::OpenGeodePolygonalSurface3D::impl_name_static() ) );
        builder.set_surface_name( surface, name );
        auto surface_builder =
            builder.surface_mesh_builder< geode::PolygonalSurface3D >(
                surface );
        geode::index_t vertex{ 0 };
        for( const auto& corner : corners )
        {
            surface_builder->create_point( geode::Point3D{
                { 1. * corner[0], 1. * corner[1], 1. * corner[2] } } );
            builder.set_unique_vertex( { surface.component_id(), vertex++ },
                unique_vertex( corner[0], corner[1], corner[2] ) );
        }
        if( flipped )
        {
            surface_builder->create_polygon( { 3, 2, 1, 0 } );
        }
        else
        {
            surface_builder->create_polygon( { 0, 1, 2, 3 } );
        }
        for( const auto owner : owners )
        {
            builder.add_surface_block_boundary_relationship(
                surface, model.block( blocks[owner] ) );
        }
    };
    const auto x_face = [&]( geode::index_t x ) {
        return std::array< Corner, 4 >{ Corner{ x, 0, 0 }, Corner{ x, 1, 0 },
            Corner{ x, 1, 1 }, Corner{ x, 0, 1 } };
    };
    add_face( "west", x_face( 0 ), { 0 } );
    add_face( "east", x_face( nb_blocks ), { nb_blocks - 1 } );
    for( const auto block : geode::Range{ nb_blocks } )
    {
        if( block != 0 )
        {
            add_face( absl::StrCat( "interface_", block ), x_face( block ),
                { block - 1, block } );
        }
        const auto x = block;
        for( const geode::index_t side : { 0, 1 } )
        {
            add_face( absl::StrCat( side == 0 ? "south_" : "north_", block ),
                { Corner{ x, side, 0 }, Corner{ x + 1, side, 0 },
                    Corner{ x + 1, side, 1 }, Corner{ x, side, 1 } },
                { block } );
            add_face( absl::StrCat( side == 0 ? "bottom_" : "top_", block ),
                { Corner{ x, 0, side }, Corner{ x + 1, 0, side },
                    Corner{ x + 1, 1, side }, Corner{ x, 1, side } },
                { block } );
        }
    }
    return model;
}

std::vector< geode::uuid > named_surfaces(
    const geode::BRep& model, absl::Span< const std::string_view > prefixes )
{
    std::vector< geode::uuid > surfaces;
    for( const auto& surface : model.surfaces() )
    {
        for( const auto prefix : prefixes )
        {
            if( absl::StartsWith( surface.name().value_or( "" ), prefix ) )
            {
                surfaces.push_back( surface.id() );
            }
        }
    }
    return surfaces;
}

// Elastic row of cubes, west face fixed along x, south faces along y and
// bottom faces along z
geode::BRep elastic_cube_row( geode::index_t nb_blocks, bool flipped )
{
    auto model = cube_row_brep( nb_blocks, flipped );
    add_block_property(
        model, geode::PHYSICAL_PROPERTY_NAME::bulk_modulus, 5e8 );
    add_block_property(
        model, geode::PHYSICAL_PROPERTY_NAME::shear_modulus, 3e8 );
    add_block_property( model, geode::PHYSICAL_PROPERTY_NAME::density, 2000. );
    const geode::uuid displacement;
    const auto fixed = [&]( std::string_view prefix,
                           const std::array< double, 3 >& value ) {
        add_surface_property( model, named_surfaces( model, { prefix } ),
            geode::PHYSICAL_PROPERTY_NAME::boundary_displacement, displacement,
            value );
    };
    fixed( "west", { 0., FREE, FREE } );
    fixed( "south_", { FREE, 0., FREE } );
    fixed( "bottom_", { FREE, FREE, 0. } );
    return model;
}

// Sets the Block values of a double Block property, one Block after the
// other
void set_block_values( geode::BRep& model,
    geode::PHYSICAL_PROPERTY_NAME property,
    absl::Span< const double > values )
{
    const auto& info = model.physical_property_info( property );
    geode::index_t block_id{ 0 };
    for( const auto& block : model.blocks() )
    {
        auto& manager = block.mesh().polyhedron_attribute_manager();
        manager.delete_attribute( info.attribute_id );
        geode::AttributeValues< double > values_init;
        values_init.default_value = values[block_id++];
        manager.create_attribute< geode::ConstantAttribute, double >(
            geode::physical_property_string( property ), info.attribute_id,
            values_init, {} );
    }
}

void test_ogs_mechanics_cell_arrays()
{
    auto model = elastic_cube_row( 2, false );
    const auto uniform =
        export_project( model, small_deformation_problem(), "ogs_sd_uniform" );
    const auto bulk_uniform = read_file( "ogs_sd_uniform/ogs_sd_uniform.vtu" );
    check( !absl::StrContains( bulk_uniform, "Name=\"youngs_modulus\"" )
               && !absl::StrContains( bulk_uniform, "Name=\"poissons_ratio\"" ),
        "Uniform moduli give no cell array" );
    const auto youngs = parameter( uniform, "youngs_modulus" );
    check( text( youngs.child( "type" ) ) == "Constant"
               && text( youngs.child( "value" ) ) == "750000000",
        "A uniform Young's modulus is a Constant 7.5e8" );
    check( text( parameter( uniform, "poissons_ratio" ).child( "value" ) )
               == "0.25",
        "A uniform Poisson's ratio is a Constant 0.25" );
    set_block_values(
        model, geode::PHYSICAL_PROPERTY_NAME::bulk_modulus, { 5e8, 1e9 } );
    const auto varying =
        export_project( model, small_deformation_problem(), "ogs_sd_varying" );
    const std::string bulk{ "ogs_sd_varying/ogs_sd_varying.vtu" };
    check( absl::StrContains(
               vtu_array_tag( bulk, "youngs_modulus" ), "type=\"Float64\"" ),
        "youngs_modulus is a Float64 cell array" );
    const auto youngs_values =
        read_vtu_values< double >( bulk, "youngs_modulus" );
    const auto poisson_values =
        read_vtu_values< double >( bulk, "poissons_ratio" );
    const auto second = geode::internal::ogs_elasticity( { 1e9, 3e8 } );
    check( youngs_values.size() == 2 && youngs_values[0] == 7.5e8
               && youngs_values[1] == second.youngs_modulus,
        "One Young's modulus per cell, E = 9KG / (3K + G)" );
    check( poisson_values.size() == 2 && poisson_values[0] == 0.25
               && poisson_values[1] == second.poissons_ratio,
        "One Poisson's ratio per cell" );
    const auto field = parameter( varying, "youngs_modulus" );
    check( text( field.child( "type" ) ) == "MeshElement"
               && text( field.child( "mesh" ) ) == "ogs_sd_varying"
               && text( field.child( "field_name" ) ) == "youngs_modulus",
        "Varying moduli are MeshElement parameters of the bulk mesh" );
}

void test_ogs_initial_stress_array()
{
    auto model = elastic_cube_row( 1, false );
    const geode::uuid stress_id;
    const geode::uuid shear_id;
    geode::AttributeValues< std::array< double, 3 > > stress;
    stress.default_value = { 1e7, 2e7, 3e7 };
    geode::AttributeValues< std::array< double, 3 > > shear;
    // yz, xz, xy
    shear.default_value = { 1e6, 2e6, 3e6 };
    for( const auto& block : model.blocks() )
    {
        auto& manager = block.mesh().polyhedron_attribute_manager();
        manager.create_attribute< geode::ConstantAttribute,
            std::array< double, 3 > >(
            "initial_stress", stress_id, stress, {} );
        manager.create_attribute< geode::ConstantAttribute,
            std::array< double, 3 > >(
            "initial_shear_stress", shear_id, shear, {} );
    }
    geode::BRepBuilder model_builder{ model };
    model_builder.set_physical_property(
        geode::PHYSICAL_PROPERTY_NAME::initial_stress,
        geode::Block3D::component_type_static(), stress_id );
    model_builder.set_physical_property(
        geode::PHYSICAL_PROPERTY_NAME::initial_shear_stress,
        geode::Block3D::component_type_static(), shear_id );
    const auto project = export_project(
        model, small_deformation_problem(), "ogs_initial_stress" );
    const std::string bulk{ "ogs_initial_stress/ogs_initial_stress.vtu" };
    check( absl::StrContains( vtu_array_tag( bulk, "initial_stress" ),
               "NumberOfComponents=\"6\"" ),
        "initial_stress has 6 components" );
    // Compression positive input: OGS is tension positive
    check( read_vtu_values< double >( bulk, "initial_stress" )
               == std::vector< double >{ -1e7, -2e7, -3e7, -3e6, -1e6, -2e6 },
        "initial_stress is xx yy zz xy yz xz, tension positive" );
    const auto process = select( project, "//processes/process" );
    check( text( process.child( "initial_stress" ) ) == "initial_stress"
               && !process.child( "initial_stress" ).attribute( "type" ),
        "SMALL_DEFORMATION reads the initial stress without type" );
    const auto field = parameter( project, "initial_stress" );
    check( text( field.child( "type" ) ) == "MeshElement"
               && text( field.child( "field_name" ) ) == "initial_stress",
        "The initial stress is a MeshElement parameter" );
}

// Boundary condition of the displacement with this parameter
pugi::xml_node displacement_condition(
    const pugi::xml_document& project, std::string_view mesh )
{
    return select(
        project, absl::StrCat( "//process_variable[name='displacement']/"
                               "boundary_conditions/boundary_condition[mesh='",
                     mesh, "']" ) );
}

void test_ogs_displacement_groups()
{
    auto model = cube_row_brep( 1, false );
    add_block_property(
        model, geode::PHYSICAL_PROPERTY_NAME::bulk_modulus, 5e8 );
    add_block_property(
        model, geode::PHYSICAL_PROPERTY_NAME::shear_modulus, 3e8 );
    add_block_property( model, geode::PHYSICAL_PROPERTY_NAME::density, 2000. );
    const geode::uuid displacement;
    const auto fixed = [&]( std::string_view prefix,
                           const std::array< double, 3 >& value ) {
        add_surface_property( model, named_surfaces( model, { prefix } ),
            geode::PHYSICAL_PROPERTY_NAME::boundary_displacement, displacement,
            value );
    };
    fixed( "west", { 0., FREE, FREE } );
    fixed( "south_", { 0., 0., FREE } );
    fixed( "top_", { FREE, FREE, 0.1 } );
    const auto project = export_project(
        model, small_deformation_problem(), "ogs_displacement_groups" );
    const auto files =
        boundary_files( "ogs_displacement_groups", "boundary_displacement" );
    check( files.size() == 3, "One boundary mesh per (axis, value) group" );
    // Expected component, value, number of polygons of each mesh
    const std::array< std::tuple< std::string, std::string, std::size_t >, 3 >
        expected{ { { "0", "0", 2 }, { "1", "0", 1 }, { "2", "0.1", 1 } } };
    for( const auto index : geode::Indices{ files } )
    {
        const auto stem = std::filesystem::path{ files[index] }.stem().string();
        const auto condition = displacement_condition( project, stem );
        const auto& [component, value, nb_polygons] = expected[index];
        check( text( condition.child( "type" ) ) == "Dirichlet"
                   && text( condition.child( "component" ) ) == component,
            absl::StrCat( stem, " is a Dirichlet on component ", component ) );
        check(
            text( parameter( project, text( condition.child( "parameter" ) ) )
                    .child( "value" ) )
                == value,
            absl::StrCat( stem, " imposes ", value ) );
        const auto mesh = load_xml( files[index] );
        check(
            ascii_values< std::uint8_t >( data_array( mesh, "Cells", "types" ) )
                    .size()
                == nb_polygons,
            absl::StrCat( stem, " has ", nb_polygons, " polygons" ) );
    }
}

// Bulk vertices of the faces of the only normal traction boundary mesh of
// an export, in the face orders
std::vector< std::uint64_t > normal_traction_faces( std::string_view directory )
{
    const auto files = boundary_files( directory, "normal_traction" );
    check( files.size() == 1, "One normal traction mesh" );
    const auto mesh = load_xml( files.front() );
    const auto bulk_ids = ascii_values< std::uint64_t >(
        data_array( mesh, "PointData", "bulk_node_ids" ) );
    std::vector< std::uint64_t > faces;
    for( const auto vertex : ascii_values< geode::index_t >(
             data_array( mesh, "Cells", "connectivity" ) ) )
    {
        faces.push_back( bulk_ids[vertex] );
    }
    return faces;
}

void test_ogs_normal_traction_orientation()
{
    std::array< std::vector< std::uint64_t >, 2 > faces;
    for( const auto flipped : { false, true } )
    {
        auto model = elastic_cube_row( 1, flipped );
        add_surface_property( model, named_surfaces( model, { "top_" } ),
            geode::PHYSICAL_PROPERTY_NAME::boundary_normal_traction,
            geode::uuid{}, 1e6 );
        const auto name = absl::StrCat( "ogs_nt", flipped ? "_flipped" : "" );
        const auto project =
            export_project( model, small_deformation_problem(), name );
        faces[flipped ? 1 : 0] = normal_traction_faces( name );
        const auto files = boundary_files( name, "normal_traction" );
        const auto mesh = load_xml( files.front() );
        const auto points = ascii_points( mesh );
        const auto face = ascii_values< geode::index_t >(
            data_array( mesh, "Cells", "connectivity" ) );
        const geode::Vector3D first{ points[face[0]], points[face[1]] };
        const geode::Vector3D second{ points[face[0]], points[face[2]] };
        check( first.cross( second ).value( 2 ) > 0,
            "The top face normal points out of the cube" );
        const auto stem =
            std::filesystem::path{ files.front() }.stem().string();
        const auto condition = select( project,
            absl::StrCat( "//process_variable[name='displacement']/"
                          "boundary_conditions/boundary_condition[mesh='",
                stem, "']" ) );
        check( text( condition.child( "type" ) ) == "NormalTraction"
                   && !condition.child( "component" ),
            "A normal traction is a NormalTraction with no component" );
        check(
            text( parameter( project, text( condition.child( "parameter" ) ) )
                    .child( "value" ) )
                == "-1000000",
            "A compression positive normal traction is negative in OGS" );
    }
    check( faces[0] == faces[1],
        "The face order does not depend on the Surface polygon order" );
}

void test_ogs_small_deformation_project()
{
    auto model = mechanics_picasso( false );
    add_surface_property( model, boundary_surfaces( model, 2, true ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_normal_traction, geode::uuid{},
        2e6 );
    add_surface_property( model, boundary_surfaces( model, 1, true ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_traction, geode::uuid{},
        std::array< double, 3 >{ 0., 0., -1e5 } );
    const auto project =
        export_project( model, small_deformation_problem(), "ogs_sd" );
    const auto process = select( project, "//processes/process" );
    check( text( process.child( "type" ) ) == "SMALL_DEFORMATION",
        "SMALL_DEFORMATION process" );
    check(
        text( process.child( "process_variables" ).child( "process_variable" ) )
            == "displacement",
        "The displacement is the process variable" );
    const auto relation = process.child( "constitutive_relation" );
    check(
        text( relation.child( "type" ) ) == "LinearElasticIsotropic"
            && text( relation.child( "youngs_modulus" ) ) == "youngs_modulus"
            && text( relation.child( "poissons_ratio" ) ) == "poissons_ratio",
        "LinearElasticIsotropic with the E and nu parameters" );
    const auto elasticity = geode::internal::ogs_elasticity( { 5e9, 3e9 } );
    check( std::stod(
               text( parameter( project, "youngs_modulus" ).child( "value" ) ) )
               == elasticity.youngs_modulus,
        "E of K 5e9, G 3e9" );
    check( text( process.child( "specific_body_force" ) ) == "0 0 -9.81",
        "The gravity is the specific body force" );
    check( !process.child( "initial_stress" ),
        "No initial stress without model initial stress" );
    check( is_constant( solid_property( project, "density" ), "2500" ),
        "The Solid density is the model density" );
    check( select( project, "//media" ).select_nodes( "medium" ).size() == 1,
        "One medium without flow" );
    const auto variable =
        select( project, "//process_variable[name='displacement']" );
    check( text( variable.child( "components" ) ) == "3"
               && text( variable.child( "order" ) ) == "1",
        "Linear displacement with 3 components" );
    const auto conditions =
        variable.child( "boundary_conditions" ).select_nodes( "*" );
    std::array< geode::index_t, 3 > dirichlet_components{ 0, 0, 0 };
    geode::index_t nb_neumann{ 0 };
    geode::index_t nb_normal{ 0 };
    for( const auto& node : conditions )
    {
        const auto condition = node.node();
        const auto type = text( condition.child( "type" ) );
        const auto value =
            text( parameter( project, text( condition.child( "parameter" ) ) )
                    .child( "value" ) );
        if( type == "Dirichlet" )
        {
            dirichlet_components[std::stoul(
                text( condition.child( "component" ) ) )]++;
            check( value == "0", "Roller displacements are 0" );
        }
        else if( type == "Neumann" )
        {
            nb_neumann++;
            check( text( condition.child( "component" ) ) == "2"
                       && value == "-100000",
                "The traction is a Neumann on z" );
        }
        else
        {
            nb_normal++;
            check( type == "NormalTraction" && value == "-2000000",
                "Compression positive normal traction: -2e6 in OGS" );
        }
    }
    check( dirichlet_components == std::array< geode::index_t, 3 >{ 1, 1, 1 },
        "One Dirichlet mesh per (axis, value) group" );
    check( nb_neumann == 1 && nb_normal == 1,
        "One Neumann and one NormalTraction" );
    const auto convergence = select(
        project, "//time_loop/processes/process/convergence_criterion" );
    check( text( convergence.child( "type" ) ) == "PerComponentDeltaX"
               && text( convergence.child( "reltols" ) ) == "1e-10 1e-10 1e-10"
               && text( convergence.child( "abstols" ) ) == "1e-15 1e-15 1e-15",
        "PerComponentDeltaX with one tolerance per component" );
    check( select_text( project, "//nonlinear_solvers/nonlinear_solver/type" )
               == "Newton",
        "Newton" );
    std::vector< std::string > outputs;
    for( const auto& node :
        project.select_nodes( "//output/variables/variable" ) )
    {
        outputs.push_back( text( node.node() ) );
    }
    check(
        outputs
            == std::vector< std::string >{ "displacement", "sigma", "epsilon" },
        "Outputs displacement, sigma and epsilon" );
    check( !std::filesystem::exists( "ogs_sd/ogs_sd_boundary_pressure_0.vtu" ),
        "No flow boundary mesh without flow" );
}

void test_ogs_hm_project()
{
    const auto model = mechanics_picasso( true );
    const auto project =
        export_project( model, hydro_mechanics_problem(), "ogs_hm" );
    const auto process = select( project, "//processes/process" );
    check( text( process.child( "type" ) ) == "HYDRO_MECHANICS",
        "HYDRO_MECHANICS process" );
    const auto variables = process.child( "process_variables" );
    check( text( variables.child( "pressure" ) ) == "pressure"
               && text( variables.child( "displacement" ) ) == "displacement",
        "Pressure and displacement process variables" );
    check( !process.child( "equation_balance_type" ),
        "HYDRO_MECHANICS has no equation balance type" );
    const auto stress = process.child( "initial_stress" );
    check( text( stress ) == "initial_stress"
               && std::string{ stress.attribute( "type" ).value() } == "total",
        "HYDRO_MECHANICS reads a total initial stress" );
    check( is_constant( medium_property( project, "biot_coefficient" ), "0.8" ),
        "Medium Biot coefficient" );
    check( is_constant( solid_property( project, "density" ), "2650" ),
        "The Solid density is the grain density" );
    check( is_constant(
               medium_property( project, "reference_temperature" ), "293.15" ),
        "HYDRO_MECHANICS needs a reference temperature" );
    check( !medium_property( project, "storage" )
               && !solid_property( project, "storage" ),
        "HYDRO_MECHANICS reads no storage" );
    check( static_cast< bool >( medium_property( project, "porosity" ) )
               && static_cast< bool >(
                   medium_property( project, "permeability" ) ),
        "Porosity and permeability of the medium" );
    const auto density = liquid_property( project, "density" );
    check( text( density.child( "type" ) ) == "Exponential",
        "Compressible water: Exponential density" );
    const auto pressure_condition =
        select( project, "//process_variable[name='pressure']/"
                         "boundary_conditions/boundary_condition" );
    check( text( pressure_condition.child( "type" ) ) == "Dirichlet",
        "Pressure boundary condition" );
    check( select_text( project,
               "//time_loop/processes/process/convergence_criterion/reltols" )
               == "1e-10 1e-10 1e-10 1e-10",
        "One reltol per component: pressure and displacement" );
    const auto stepping =
        select( project, "//time_loop/processes/process/time_stepping" );
    check(
        text( stepping.child( "type" ) ) == "IterationNumberBasedTimeStepping"
            && text( stepping.child( "number_iterations" ) ) == "5 8 15"
            && text( stepping.child( "multiplier" ) ) == "2 1 0.5",
        "Newton takes 3 to 5 iterations to the reltol: the steps grow up to 5 "
        "iterations" );
    std::vector< std::string > outputs;
    for( const auto& node :
        project.select_nodes( "//output/variables/variable" ) )
    {
        outputs.push_back( text( node.node() ) );
    }
    check( outputs
               == std::vector< std::string >{ "pressure", "displacement",
                   "sigma", "epsilon" },
        "Outputs pressure, displacement, sigma and epsilon" );
    check( !absl::StrContains(
               read_file( "ogs_hm/ogs_hm.vtu" ), "Name=\"storage\"" ),
        "No storage array" );
}

void test_ogs_hm_initial_stress_always()
{
    const auto model = mechanics_picasso( true );
    const auto project = export_project(
        model, hydro_mechanics_problem(), "ogs_hm_zero_stress" );
    check( text( select( project, "//processes/process/initial_stress" ) )
               == "initial_stress",
        "HYDRO_MECHANICS writes an initial stress without model one" );
    const auto values = read_vtu_values< double >(
        "ogs_hm_zero_stress/ogs_hm_zero_stress.vtu", "initial_stress" );
    check( !values.empty()
               && absl::c_all_of( values,
                   []( double value ) {
                       return value == 0.;
                   } ),
        "The total initial stress is 0 without model initial stress" );
}

void test_ogs_thm_project()
{
    auto model = mechanics_picasso( true );
    add_constant_boundary( model, east_surfaces( model ),
        geode::PHYSICAL_PROPERTY_NAME::boundary_temperature, 320. );
    const auto project =
        export_project( model, thermo_hydro_mechanics_problem(), "ogs_thm" );
    const auto process = select( project, "//processes/process" );
    check( text( process.child( "type" ) ) == "THERMO_HYDRO_MECHANICS",
        "THERMO_HYDRO_MECHANICS process" );
    const auto variables = process.child( "process_variables" );
    check( text( variables.child( "temperature" ) ) == "temperature"
               && text( variables.child( "pressure" ) ) == "pressure"
               && text( variables.child( "displacement" ) ) == "displacement",
        "Temperature, pressure and displacement process variables" );
    check( text( process.child( "equation_balance_type" ) ) == "mass",
        "THERMO_HYDRO_MECHANICS balances the mass" );
    check(
        std::string{
            process.child( "initial_stress" ).attribute( "type" ).value() }
            == "total",
        "Total initial stress" );
    check( is_constant( solid_property( project, "density" ), "2650" ),
        "The Solid density is the grain density" );
    check( is_constant( solid_property( project, "specific_heat_capacity" ),
               2e6 / 2650. ),
        "The Solid heat capacity is C_v / grain density" );
    check( is_constant(
               solid_property( project, "thermal_expansivity" ), "1e-05" ),
        "The Solid thermal expansivity is the model one" );
    check( is_constant(
               medium_property( project, "thermal_conductivity" ), "2 2 3" ),
        "Medium thermal conductivity of the material" );
    check( is_constant( medium_property( project, "biot_coefficient" ), "0.8" ),
        "Medium Biot coefficient" );
    check( is_constant(
               liquid_property( project, "specific_heat_capacity" ), "4182" ),
        "Fluid heat capacity" );
    const auto temperature =
        select( project, "//process_variable[name='temperature']" );
    check( text( parameter(
               project, text( temperature.child( "initial_condition" ) ) )
                   .child( "value" ) )
               == "300",
        "Initial temperature" );
    const auto condition = temperature.child( "boundary_conditions" )
                               .child( "boundary_condition" );
    check( text( condition.child( "type" ) ) == "Dirichlet"
               && text( parameter(
                      project, text( condition.child( "parameter" ) ) )
                          .child( "value" ) )
                      == "320",
        "Temperature boundary condition" );
    check( select_text( project,
               "//time_loop/processes/process/convergence_criterion/reltols" )
               == "1e-10 1e-10 1e-10 1e-10 1e-10",
        "One reltol per component: temperature, pressure, displacement" );
    std::vector< std::string > outputs;
    for( const auto& node :
        project.select_nodes( "//output/variables/variable" ) )
    {
        outputs.push_back( text( node.node() ) );
    }
    check( outputs
               == std::vector< std::string >{ "temperature", "pressure",
                   "displacement", "sigma", "epsilon" },
        "Outputs temperature, pressure, displacement, sigma and epsilon" );
}

// Source term of the temperature on the mesh
pugi::xml_node temperature_source(
    const pugi::xml_document& project, std::string_view mesh )
{
    return select( project,
        absl::StrCat( "//process_variable[name='temperature']/source_terms/"
                      "source_term[mesh='",
            mesh, "']" ) );
}

void test_ogs_heat_source_points()
{
    const auto model = picasso_with_boundary();
    auto problem = thermal_problem();
    geode::PhysicalProblemBuilder{ problem }.add_heat_source(
        { "probe", std::nullopt, { { 0., 150. } } } );
    std::filesystem::remove_all( "ogs_heat_points" );
    const auto points = well_perforations( model, { 0, 100, 200 } );
    geode::BRepOgsSimulator simulator;
    simulator.add_heat_source_points( *points, "probe" );
    simulator.write_inputs( model, problem, "ogs_heat_points" );
    const auto project = load_xml( "ogs_heat_points/ogs_heat_points.prj" );
    const auto mesh =
        load_xml( "ogs_heat_points/ogs_heat_points_heat_probe.vtu" );
    check( ascii_values< std::uint64_t >(
               data_array( mesh, "PointData", "bulk_node_ids" ) )
                   .size()
               == 3,
        "One heat source vertex per point" );
    const auto source =
        temperature_source( project, "ogs_heat_points_heat_probe" );
    check( text( source.child( "type" ) ) == "Nodal",
        "A point heat source is a Nodal source term of the temperature" );
    const auto power =
        parameter( project, text( source.child( "parameter" ) ) );
    check( text( power.child( "type" ) ) == "Constant"
               && text( power.child( "value" ) ) == "50",
        "150 W over 3 vertices: 50 W per vertex" );
    check( select_text( project, "/OpenGeoSysProject/meshes/mesh[last()]" )
               == "ogs_heat_points_heat_probe.vtu",
        "The heat source mesh is listed" );
}

// Model of one RegularGrid Block of 3 x 2 x 2 cells of 0.5 m
geode::BRep grid_brep()
{
    geode::BRep model;
    geode::BRepBuilder builder{ model };
    const auto& block = model.block( builder.add_block(
        geode::OpenGeodeRegularGrid3D::impl_name_static() ) );
    builder.block_mesh_builder< geode::RegularGrid3D >( block )
        ->initialize_grid( geode::Point3D{ { 0., 0., 0. } }, { 3, 2, 2 }, 0.5 );
    const auto nb_vertices = block.mesh().nb_vertices();
    builder.create_unique_vertices( nb_vertices );
    for( const auto vertex : geode::Range{ nb_vertices } )
    {
        builder.set_unique_vertex( { block.component_id(), vertex }, vertex );
    }
    return model;
}

void test_ogs_heat_source_block_volume()
{
    const auto model = grid_brep();
    auto problem = thermal_problem();
    geode::PhysicalProblemBuilder{ problem }.add_heat_source(
        { "canister", ( *model.blocks().begin() ).id(), { { 0., 1000. } } } );
    const auto project = export_project( model, problem, "ogs_heat_block" );
    const auto source =
        temperature_source( project, "ogs_heat_block_heat_canister" );
    check( text( source.child( "type" ) ) == "Volumetric",
        "A Block heat source is a Volumetric source term of the temperature" );
    const auto density = std::stod(
        text( parameter( project, text( source.child( "parameter" ) ) )
                .child( "value" ) ) );
    // 12 hexahedra of 0.125 m3
    check( std::fabs( density * 1.5 - 1000. ) <= 1e-12 * 1000.,
        "Power density times the exported volume is the power" );
    const auto mesh =
        load_xml( "ogs_heat_block/ogs_heat_block_heat_canister.vtu" );
    check( ascii_values< std::uint64_t >(
               data_array( mesh, "CellData", "bulk_element_ids" ) )
                   .size()
               == 12,
        "One subdomain cell per exported Block cell" );
    check( ascii_values< std::uint64_t >(
               data_array( mesh, "PointData", "bulk_node_ids" ) )
                   .size()
               == 36,
        "One subdomain point per vertex of the Block cells" );
    check( ascii_values< int >( data_array( mesh, "Cells", "types" ) )
               == std::vector< int >( 12, 12 ),
        "The subdomain cells are VTK hexahedra" );
}

// One Block of one hexahedron on the quadrilateral (1,0) (1,1) (0,2) (0,0)
// of area 1.5, extruded by 1
geode::BRep skewed_hexahedron_brep()
{
    geode::BRep model;
    geode::BRepBuilder builder{ model };
    builder.create_unique_vertices( 8 );
    const auto& block = model.block( builder.add_block(
        geode::OpenGeodeHybridSolid3D::impl_name_static() ) );
    auto mesh_builder =
        builder.block_mesh_builder< geode::HybridSolid3D >( block );
    geode::index_t vertex{ 0 };
    for( const double z : { 0., 1. } )
    {
        for( const auto& [x, y] : std::array< std::pair< double, double >, 4 >{
                 { { 1., 0. }, { 1., 1. }, { 0., 2. }, { 0., 0. } } } )
        {
            mesh_builder->create_point( geode::Point3D{ { x, y, z } } );
            builder.set_unique_vertex(
                { block.component_id(), vertex }, vertex );
            vertex++;
        }
    }
    mesh_builder->create_hexahedron( { 0, 1, 2, 3, 4, 5, 6, 7 } );
    return model;
}

void test_ogs_heat_source_skewed_block()
{
    const auto model = skewed_hexahedron_brep();
    auto problem = thermal_problem();
    geode::PhysicalProblemBuilder{ problem }.add_heat_source(
        { "canister", ( *model.blocks().begin() ).id(), { { 0., 300. } } } );
    const auto project = export_project( model, problem, "ogs_heat_skewed" );
    const auto source =
        temperature_source( project, "ogs_heat_skewed_heat_canister" );
    const auto density = std::stod(
        text( parameter( project, text( source.child( "parameter" ) ) )
                .child( "value" ) ) );
    check( std::fabs( density * 1.5 - 300. ) <= 1e-12 * 300.,
        "Power density times the trilinear volume (1.5) is the power" );
}

void test_ogs_heat_source_table()
{
    const auto model = grid_brep();
    auto problem = thermal_problem();
    geode::PhysicalProblemBuilder{ problem }.add_heat_source(
        { "decay", ( *model.blocks().begin() ).id(),
            { { 0., 1837. }, { 3.15e7, 1545. } } } );
    const auto project = export_project( model, problem, "ogs_heat_table" );
    const auto source =
        temperature_source( project, "ogs_heat_table_heat_decay" );
    const auto power =
        parameter( project, text( source.child( "parameter" ) ) );
    check( text( power.child( "type" ) ) == "CurveScaled"
               && text( power.child( "curve" ) ) == "heat_decay",
        "A power table is a CurveScaled parameter of the curve heat_decay" );
    const auto scale = parameter( project, text( power.child( "parameter" ) ) );
    check( text( scale.child( "type" ) ) == "Constant"
               && std::fabs(
                      std::stod( text( scale.child( "value" ) ) ) * 1.5 - 1. )
                      <= 1e-12,
        "The curve is scaled by 1 / V" );
    const auto curve = select( project, "//curves/curve[name='heat_decay']" );
    check( text( curve.child( "coords" ) ) == "0 31500000"
               && text( curve.child( "values" ) ) == "1837 1545",
        "The curve gives the powers (W) at the times (s)" );
}

void test_ogs_heat_source_single_power()
{
    const auto model = grid_brep();
    auto problem = thermal_problem();
    // The time of a single power does not matter
    geode::PhysicalProblemBuilder{ problem }.add_heat_source(
        { "steady", ( *model.blocks().begin() ).id(), { { 10., 300. } } } );
    const auto project = export_project( model, problem, "ogs_heat_single" );
    const auto source =
        temperature_source( project, "ogs_heat_single_heat_steady" );
    check( text( parameter( project, text( source.child( "parameter" ) ) )
                   .child( "type" ) )
                   == "Constant"
               && project.select_nodes( "//curves" ).empty(),
        "A single power is constant" );
}

// Removing a material or a heat source keeps the ids of the others: the
// exported MaterialIDs stay the contiguous positions of the remaining
// materials, and each heat source keeps its own mesh
void test_ogs_removed_items()
{
    const auto model = picasso_with_boundary();
    auto problem = single_phase_problem( 4.5e-10 );
    geode::PhysicalProblemBuilder builder{ problem };
    auto blocks = model.blocks().begin();
    const auto first_block = ( *blocks ).id();
    ++blocks;
    const auto second_block = ( *blocks ).id();
    auto middle = rock_material( "middle" );
    middle.regions = { first_block };
    const auto middle_id = builder.add_material( middle );
    auto last = rock_material( "last" );
    last.regions = { second_block };
    last.permeability = std::array< double, 3 >{ 7e-13, 7e-13, 7e-13 };
    const auto last_id = builder.add_material( last );
    builder.remove_material( middle_id );
    check( problem.material( last_id ).name == "last",
        "The last material keeps its id" );
    const auto project = export_project( model, problem, "ogs_removed" );
    check( project.select_nodes( "//media/medium" ).size() == 2,
        "One medium per remaining material" );
    const auto permeability = select( project,
        "//media/medium[@id='1']/properties/property[name='permeability']" );
    check( text( parameter(
               project, text( permeability.child( "parameter_name" ) ) )
                   .child( "values" ) )
               == "7e-13 7e-13 7e-13",
        "Medium 1 is the last material" );
    const auto material_ids = read_vtu_values< std::int32_t >(
        "ogs_removed/ogs_removed.vtu", "MaterialIDs" );
    geode::index_t cell{ 0 };
    for( const auto& block : model.blocks() )
    {
        const std::int32_t expected = block.id() == second_block ? 1 : 0;
        for( const auto polyhedron :
            geode::Range{ block.mesh().nb_polyhedra() } )
        {
            geode_unused( polyhedron );
            check( material_ids[cell] == expected,
                "The cells of the second Block get the last material, the "
                "others the default one" );
            cell++;
        }
    }

    const auto grid = grid_brep();
    auto thermal = thermal_problem();
    geode::PhysicalProblemBuilder thermal_builder{ thermal };
    const auto& grid_block = ( *grid.blocks().begin() ).id();
    thermal_builder.add_heat_source( { "a", grid_block, { { 0., 100. } } } );
    const auto removed_heat = thermal_builder.add_heat_source(
        { "b", grid_block, { { 0., 200. } } } );
    thermal_builder.add_heat_source( { "c", grid_block, { { 0., 300. } } } );
    thermal_builder.remove_heat_source( removed_heat );
    const auto heat_project =
        export_project( grid, thermal, "ogs_removed_heat" );
    for( const auto& [name, power] :
        std::array< std::pair< std::string_view, double >, 2 >{
            { { "a", 100. }, { "c", 300. } } } )
    {
        const auto source = temperature_source(
            heat_project, absl::StrCat( "ogs_removed_heat_heat_", name ) );
        check(
            static_cast< bool >( source ), "Kept heat sources are exported" );
        const auto density = std::stod(
            text( parameter( heat_project, text( source.child( "parameter" ) ) )
                    .child( "value" ) ) );
        check( std::fabs( density * 1.5 - power ) <= 1e-12 * power,
            "Each kept heat source exports its own power" );
    }
    check( !temperature_source( heat_project, "ogs_removed_heat_heat_b" )
               && !std::filesystem::exists(
                   "ogs_removed_heat/ogs_removed_heat_heat_b.vtu" ),
        "The removed heat source is not exported" );
}

void test_ogs_heat_source_points_missing()
{
    const auto model = picasso_with_boundary();
    auto problem = thermal_problem();
    geode::PhysicalProblemBuilder{ problem }.add_heat_source(
        { "probe", std::nullopt, { { 0., 150. } } } );
    const auto refused = [&problem, &model]( std::string_view name,
                             const geode::PointSet3D* points,
                             std::string_view expected ) {
        std::filesystem::remove_all( std::string{ name } );
        geode::BRepOgsSimulator simulator;
        if( points != nullptr )
        {
            simulator.add_heat_source_points( *points, "probe" );
        }
        bool has_thrown{ false };
        try
        {
            simulator.write_inputs( model, problem, name );
        }
        catch( const geode::OpenGeodeException& exception )
        {
            has_thrown = absl::StrContains( exception.what(), expected );
        }
        check( has_thrown,
            absl::StrCat( name, ": export refused with \"", expected, "\"" ) );
        check( !std::filesystem::exists( std::string{ name } ),
            absl::StrCat( name, ": no directory is created" ) );
    };
    refused( "ogs_heat_not_given", nullptr,
        "the heat source has no points given to the simulator" );
    auto outside = geode::PointSet3D::create();
    geode::PointSetBuilder3D::create( *outside )
        ->create_point( geode::Point3D{ { -1e6, -1e6, -1e6 } } );
    refused( "ogs_heat_outside", outside.get(),
        "No point of heat source probe is inside the model" );
}

void test_ogs_thm_heat_source()
{
    auto model = mechanics_picasso( true );
    auto problem = thermo_hydro_mechanics_problem();
    geode::PhysicalProblemBuilder{ problem }.add_heat_source(
        { "canister", ( *model.blocks().begin() ).id(), { { 0., 1000. } } } );
    const auto project = export_project( model, problem, "ogs_thm_heat" );
    check( text( temperature_source( project, "ogs_thm_heat_heat_canister" )
                   .child( "type" ) )
               == "Volumetric",
        "THERMO_HYDRO_MECHANICS writes the Block heat source" );
}

void test_ogs_simulator()
{
    const auto model = picasso_with_boundary();
    const auto problem = single_phase_problem( 4.5e-10 );
    const geode::BRepOgsSimulator simulator;
    check( absl::c_linear_search(
               simulator.supported_simulations(), "single_phase_flow" ),
        "The OGS simulator should support single_phase_flow" );
    const auto report = simulator.check( model, problem );
    check( report.is_simulable() && report.simulator() == "OGS",
        absl::StrCat( "Picasso single-phase should be simulable by OGS:\n",
            report.string() ) );
    std::filesystem::remove_all( "ogs_simulator" );
    simulator.write_inputs( model, problem, "ogs_simulator/./case/" );
    for( const auto* file :
        { "ogs_simulator/case/case.prj", "ogs_simulator/case/case.vtu" } )
    {
        check( std::filesystem::exists( file ),
            absl::StrCat( "Missing file ", file ) );
    }
    check( absl::StrContains(
               read_file( "ogs_simulator/case/case.prj" ), "LIQUID_FLOW" ),
        "The OGS simulator should write the problem project" );

    const geode::StructuralModel structural_model{ picasso_with_boundary() };
    const geode::StructuralModelOgsSimulator structural_simulator;
    const auto structural_report =
        structural_simulator.check( structural_model, problem );
    check( structural_report.is_simulable(),
        absl::StrCat( "A StructuralModel should be simulable by OGS:\n",
            structural_report.string() ) );
    std::filesystem::remove_all( "ogs_simulator_structural" );
    structural_simulator.write_inputs(
        structural_model, problem, "ogs_simulator_structural" );
    check( std::filesystem::exists( "ogs_simulator_structural/"
                                    "ogs_simulator_structural.prj" ),
        "The StructuralModel OGS simulator should write the project" );
}

// Throws a data error with the report and creates no directory
void check_write_refused( const geode::BRepOgsSimulator& simulator,
    const geode::BRep& model,
    const geode::PhysicalProblem& problem,
    std::string_view expected )
{
    std::filesystem::remove_all( "ogs_simulator_refused" );
    bool has_thrown{ false };
    try
    {
        simulator.write_inputs( model, problem, "ogs_simulator_refused/case" );
    }
    catch( const geode::OpenGeodeException& exception )
    {
        has_thrown = exception.type() == geode::OpenGeodeException::TYPE::data
                     && absl::StrContains( exception.what(),
                         "[OgsSimulator] Cannot write the OGS project." )
                     && absl::StrContains( exception.what(), expected );
    }
    check( has_thrown,
        absl::StrCat( "write_inputs should throw a data error with the "
                      "report: ",
            expected ) );
    check( !std::filesystem::exists( "ogs_simulator_refused" ),
        absl::StrCat(
            "A refused problem should create no directory: ", expected ) );
}

void test_ogs_simulator_refused()
{
    const auto model = picasso_with_boundary();
    geode::BRepOgsSimulator simulator;
    auto heat_problem = thermal_problem();
    geode::PhysicalProblemBuilder{ heat_problem }.add_heat_source(
        { "probe", std::nullopt, { { 0., 150. } } } );
    const auto no_points = simulator.check( model, heat_problem );
    check( !no_points.is_simulable()
               && absl::StrContains( no_points.string(),
                   "the heat source has no points given to the simulator" ),
        absl::StrCat( "A point heat source without points should be an "
                      "error:\n",
            no_points.string() ) );
    check_write_refused( simulator, model, heat_problem, "probe" );

    auto well_problem = single_phase_problem( 4.5e-10 );
    geode::PhysicalProblemBuilder{ well_problem }.add_source_term(
        { "W1", "water", { { 0., 1. } } } );
    const auto no_well = simulator.check( model, well_problem );
    check( !no_well.is_simulable()
               && absl::StrContains(
                   no_well.string(), "Source term on well \"W1\"" ),
        absl::StrCat( "A source term on a well not given should be an "
                      "error:\n",
            no_well.string() ) );
    check_write_refused( simulator, model, well_problem, "W1" );

    const auto points = well_perforations( model, { 0, 100, 200 } );
    simulator.add_heat_source_points( *points, "probe" );
    const auto perforations = well_perforations( model, { 50 } );
    simulator.add_well_perforations( *perforations, "W1" );
    check( simulator.check( model, well_problem ).is_simulable(),
        "A source term on a given well should be simulable" );
    const auto heat_report = simulator.check( model, heat_problem );
    check( heat_report.is_simulable(),
        absl::StrCat( "A point heat source with points should be "
                      "simulable:\n",
            heat_report.string() ) );
    std::filesystem::remove_all( "ogs_simulator_heat" );
    simulator.write_inputs( model, heat_problem, "ogs_simulator_heat/case" );
    for( const auto* file : { "ogs_simulator_heat/case/case.prj",
             "ogs_simulator_heat/case/case_heat_probe.vtu" } )
    {
        check( std::filesystem::exists( file ),
            absl::StrCat( "Missing file ", file ) );
    }
}

// Throws a data error on geometry the checker does not see
bool throws_on_geometry( const geode::BRepOgsSimulator& simulator,
    const geode::BRep& model,
    const geode::PhysicalProblem& problem,
    std::string_view directory )
{
    try
    {
        simulator.write_inputs( model, problem, directory );
    }
    catch( const geode::OpenGeodeException& exception )
    {
        return exception.type() == geode::OpenGeodeException::TYPE::data
               && absl::StrContains( exception.what(),
                   "No point of heat source probe is inside the model" );
    }
    return false;
}

// The check does not mesh the model: write_inputs creates no
// directory when it refuses the geometry
void test_ogs_simulator_geometry_refused()
{
    const auto model = picasso_with_boundary();
    auto problem = thermal_problem();
    geode::PhysicalProblemBuilder{ problem }.add_heat_source(
        { "probe", std::nullopt, { { 0., 150. } } } );
    auto outside = geode::PointSet3D::create();
    geode::PointSetBuilder3D::create( *outside )
        ->create_point( geode::Point3D{ { -1e6, -1e6, -1e6 } } );
    geode::BRepOgsSimulator simulator;
    simulator.add_heat_source_points( *outside, "probe" );
    const auto report = simulator.check( model, problem );
    check( report.is_simulable(),
        absl::StrCat( "Points outside the model are only seen when meshing:\n",
            report.string() ) );

    std::filesystem::remove_all( "ogs_simulator_geometry" );
    check( throws_on_geometry(
               simulator, model, problem, "ogs_simulator_geometry/new/case" ),
        "Heat points outside the model should be refused" );
    check( !std::filesystem::exists( "ogs_simulator_geometry" ),
        "A refused write_inputs creates no directory" );

    std::filesystem::create_directories( "ogs_simulator_geometry/parent" );
    check( throws_on_geometry( simulator, model, problem,
               "ogs_simulator_geometry/parent/case" ),
        "Heat points outside the model should be refused in an existing "
        "parent" );
    check(
        std::filesystem::exists( "ogs_simulator_geometry/parent" )
            && !std::filesystem::exists( "ogs_simulator_geometry/parent/case" ),
        "A refused write_inputs keeps the existing parent only" );

    std::filesystem::create_directories( "ogs_simulator_geometry/existing" );
    check( throws_on_geometry(
               simulator, model, problem, "ogs_simulator_geometry/existing" ),
        "Heat points outside the model should be refused in an existing "
        "directory" );
    check( std::filesystem::exists( "ogs_simulator_geometry/existing" ),
        "An existing target directory is not removed" );
}

template < typename Add >
void check_refused_name( const Add& add, std::string_view name )
{
    bool has_thrown{ false };
    try
    {
        add( name );
    }
    catch( const geode::OpenGeodeException& exception )
    {
        has_thrown = exception.type() == geode::OpenGeodeException::TYPE::data
                     && absl::StrContains( exception.what(), "[OgsSimulator]" );
    }
    check(
        has_thrown, absl::StrCat( "Name \"", name, "\" should be refused" ) );
}

// Each refused name breaks one rule: empty, duplicate, or one character
// outside letters, digits, '_' and '-'
void test_ogs_simulator_names()
{
    const auto model = picasso_with_boundary();
    const auto points = well_perforations( model, { 0 } );
    geode::BRepOgsSimulator simulator;
    const auto add_well = [&simulator, &points]( std::string_view name ) {
        simulator.add_well_perforations( *points, name );
    };
    const auto add_heat = [&simulator, &points]( std::string_view name ) {
        simulator.add_heat_source_points( *points, name );
    };
    for( const auto& add :
        { std::function< void( std::string_view ) >{ add_well },
            std::function< void( std::string_view ) >{ add_heat } } )
    {
        check_refused_name( add, "" );
        add( "W_1-a" );
        check_refused_name( add, "W_1-a" );
        check_refused_name( add, "W 1" );
        check_refused_name( add, "W.1" );
        check_refused_name( add, "W/1" );
        add( "W2" );
    }
}

int main()
{
    try
    {
        geode::OpenGeodeGeosciencesIOModelLibrary::initialize();
        geode::test::RecordingClient::register_client();
        test_ogs_mesh_file();
        test_ogs_structural_model_regions();
        test_ogs_rules_process();
        test_ogs_rules_mechanics_process();
        test_ogs_rules_elasticity();
        test_ogs_rules_stress_order();
        test_ogs_rules_cell_volume();
        test_ogs_rules_storage_and_temperature();
        test_ogs_rules_thermal_laws();
        test_ogs_rules_output_times();
        test_ogs_rules_saturation();
        test_ogs_rules_relperm();
        test_ogs_simulator();
        test_ogs_simulator_refused();
        test_ogs_simulator_geometry_refused();
        test_ogs_simulator_names();
        test_ogs_checker_refusals();
        test_ogs_mechanics_checks();
        test_ogs_heat_source_checks();
        test_ogs_ignored_heat_source_points();
        test_ogs_unsupported_cells();
        test_ogs_invalid_names();
        test_ogs_bulk_mesh();
        test_ogs_crs_field_data();
        test_ogs_boundary_meshes();
        test_ogs_well_mesh();
        test_ogs_regular_grid();
        test_ogs_output_directories();
        test_ogs_liquid_flow_picasso();
        test_ogs_permeability_field();
        test_ogs_compressible_fluid();
        test_ogs_wells_rates();
        test_ogs_source_rate_schedule();
        test_ogs_source_single_time();
        test_ogs_source_large_times();
        test_ogs_source_short_stages();
        test_ogs_ht_missing_thermal();
        test_ogs_ht_source_terms();
        test_ogs_initial_pressure();
        test_ogs_boundary_temperature();
        test_ogs_boundary_temperature_values();
        test_ogs_pressure_boundary_without_temperature();
        test_ogs_initial_temperature();
        test_ogs_ht_project();
        test_ogs_ht_fluid_laws();
        test_ogs_ht_porosity_field();
        test_ogs_solver_options();
        test_ogs_conflicting_dirichlet();
        test_ogs_conflicting_temperature();
        test_ogs_run_twice();
        test_ogs_structural_model_materials();
        test_ogs_two_phase_project();
        test_ogs_two_phase_boundary();
        test_ogs_two_phase_permeability();
        test_ogs_cell_orientation();
        test_ogs_mirrored_adjacencies();
        test_ogs_zero_entry_pressure();
        test_ogs_mechanics_cell_arrays();
        test_ogs_initial_stress_array();
        test_ogs_displacement_groups();
        test_ogs_normal_traction_orientation();
        test_ogs_small_deformation_project();
        test_ogs_hm_project();
        test_ogs_hm_initial_stress_always();
        test_ogs_thm_project();
        test_ogs_heat_source_points();
        test_ogs_heat_source_block_volume();
        test_ogs_heat_source_skewed_block();
        test_ogs_heat_source_table();
        test_ogs_heat_source_single_power();
        test_ogs_heat_source_points_missing();
        test_ogs_removed_items();
        test_ogs_thm_heat_source();
        geode::Logger::info( "TEST SUCCESS" );
        return 0;
    }
    catch( ... )
    {
        return geode::geode_lippincott();
    }
}
