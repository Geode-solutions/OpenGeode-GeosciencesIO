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

#include <geode/geosciences_io/model/common.hpp>

#include <gdal_priv.h>

#include <geode/mesh/io/regular_grid_input.hpp>
#include <geode/mesh/io/triangulated_surface_input.hpp>

#include <geode/io/mesh/common.hpp>

#include <geode/geosciences/explicit/common.hpp>
#include <geode/geosciences/explicit/representation/io/cross_section_output.hpp>
#include <geode/geosciences/explicit/representation/io/structural_model_input.hpp>
#include <geode/geosciences/explicit/representation/io/structural_model_output.hpp>
#include <geode/geosciences/explicit/representation/io/well_output.hpp>
#include <geode/geosciences/implicit/representation/io/horizons_stack_input.hpp>
#include <geode/geosciences/simulation/common.hpp>
#include <geode/geosciences/simulation/helpers/simulation_catalog.hpp>

#include <geode/geosciences_io/mesh/common.hpp>

#include <geode/geosciences_io/model/internal/brep_fem_output.hpp>
#include <geode/geosciences_io/model/internal/csv_drillholes_input.hpp>
#include <geode/geosciences_io/model/internal/curve_well_input.hpp>
#include <geode/geosciences_io/model/internal/geos_simulation_checker.hpp>
#include <geode/geosciences_io/model/internal/geos_simulator_description.hpp>
#include <geode/geosciences_io/model/internal/horizons_stack_skua_input.hpp>
#include <geode/geosciences_io/model/internal/json_well_input.hpp>
#include <geode/geosciences_io/model/internal/las_input.hpp>
#include <geode/geosciences_io/model/internal/lso_input.hpp>
#include <geode/geosciences_io/model/internal/lso_output.hpp>
#include <geode/geosciences_io/model/internal/ml_input.hpp>
#include <geode/geosciences_io/model/internal/ml_output_brep.hpp>
#include <geode/geosciences_io/model/internal/ml_output_structural_model.hpp>
#include <geode/geosciences_io/model/internal/ogs_simulation_checker.hpp>
#include <geode/geosciences_io/model/internal/ogs_simulation_rules.hpp>
#include <geode/geosciences_io/model/internal/ogs_simulator_description.hpp>
#include <geode/geosciences_io/model/internal/shp_input.hpp>
#include <geode/geosciences_io/model/internal/vtpc_cross_section_output.hpp>
#include <geode/geosciences_io/model/internal/vtpc_structural_model_output.hpp>
#include <geode/geosciences_io/model/internal/vtpc_well_output.hpp>
#include <geode/geosciences_io/model/internal/wl_well_input.hpp>

namespace
{
    void register_structural_model_input()
    {
        geode::StructuralModelInputFactory::register_creator<
            geode::internal::MLInput >(
            geode::internal::MLInput::extension().data() );
        geode::StructuralModelInputFactory::register_creator<
            geode::internal::LSOInput >(
            geode::internal::LSOInput::extension().data() );
    }

    void register_structural_model_output()
    {
        geode::StructuralModelOutputFactory::register_creator<
            geode::internal::MLOutputStructuralModel >(
            geode::internal::MLOutputStructuralModel::extension().data() );
        geode::StructuralModelOutputFactory::register_creator<
            geode::internal::LSOOutput >(
            geode::internal::LSOOutput::extension().data() );
        geode::StructuralModelOutputFactory::register_creator<
            geode::internal::VTPCStructuralModelOutput >(
            geode::internal::VTPCStructuralModelOutput::extension().data() );
    }

    void register_cross_section_output()
    {
        geode::CrossSectionOutputFactory::register_creator<
            geode::internal::VTPCCrossSectionOutput >(
            geode::internal::VTPCCrossSectionOutput::extension().data() );
    }

    void register_section_input()
    {
        for( const auto& shp_ext : geode::internal::SHPInput::extensions() )
        {
            geode::SectionInputFactory::register_creator<
                geode::internal::SHPInput >( shp_ext );
        }
    }

    void register_well_input()
    {
        geode::WellInputFactory::register_creator<
            geode::internal::WLWellInput >(
            geode::internal::WLWellInput::extension().data() );
        geode::WellInputFactory::register_creator<
            geode::internal::WellDatWellInput >(
            geode::internal::WellDatWellInput::extension().data() );
        geode::WellInputFactory::register_creator<
            geode::internal::WellDevWellInput >(
            geode::internal::WellDevWellInput::extension().data() );
        geode::WellInputFactory::register_creator<
            geode::internal::WellTxtWellInput >(
            geode::internal::WellTxtWellInput::extension().data() );
        geode::WellInputFactory::register_creator<
            geode::internal::JSONWellInput >(
            geode::internal::JSONWellInput::extension().data() );
        geode::WellInputFactory::register_creator<
            geode::internal::CSVDrillholesInput >(
            geode::internal::CSVDrillholesInput::extension().data() );
        geode::WellInputFactory::register_creator< geode::internal::LASInput >(
            geode::internal::LASInput::extension().data() );
    }

    void register_well_output()
    {
        geode::WellOutputFactory::register_creator<
            geode::internal::VTPCWellOutput >(
            geode::internal::VTPCWellOutput::extension().data() );
    }

    void register_brep_output()
    {
        geode::BRepOutputFactory::register_creator<
            geode::internal::MLOutputBRep >(
            geode::internal::MLOutputBRep::extension().data() );
        geode::BRepOutputFactory::register_creator<
            geode::internal::BRepFemOutput >(
            geode::internal::BRepFemOutput::extension().data() );
    }

    void register_horizons_stack_input()
    {
        geode::HorizonsStackInputFactory< 2 >::register_creator<
            geode::internal::HorizonStackSKUAInput< 2 > >(
            geode::internal::HorizonStackSKUAInput< 2 >::extension().data() );
        geode::HorizonsStackInputFactory< 3 >::register_creator<
            geode::internal::HorizonStackSKUAInput< 3 > >(
            geode::internal::HorizonStackSKUAInput< 3 >::extension().data() );
    }

    void register_simulation_checkers()
    {
        geode::SimulationCheckerFactory::register_creator<
            geode::internal::GeosSimulationChecker >(
            geode::internal::GEOS_SIMULATOR_KEY );
        geode::SimulationCheckerFactory::register_creator<
            geode::internal::OgsSimulationChecker >(
            std::string{ geode::internal::OGS_SIMULATOR_KEY } );
    }

    void register_simulator_descriptions()
    {
        geode::SimulatorDescriptionFactory::register_creator<
            geode::internal::GeosSimulatorDescription >(
            geode::internal::GEOS_SIMULATOR_KEY );
        geode::SimulatorDescriptionFactory::register_creator<
            geode::internal::OgsSimulatorDescription >(
            std::string{ geode::internal::OGS_SIMULATOR_KEY } );
    }
} // namespace

namespace geode
{
    OPENGEODE_LIBRARY_IMPLEMENTATION( OpenGeodeGeosciencesIO, Model )
    {
        OpenGeodeGeosciencesExplicitLibrary::initialize();
        OpenGeodeGeosciencesImplicitLibrary::initialize();
        OpenGeodeGeosciencesSimulationLibrary::initialize();
        OpenGeodeGeosciencesIOMeshLibrary::initialize();
        OpenGeodeIOMeshLibrary::initialize();
        register_structural_model_input();
        register_structural_model_output();
        register_cross_section_output();
        register_section_input();
        register_well_input();
        register_well_output();
        register_brep_output();
        register_horizons_stack_input();
        register_simulation_checkers();
        register_simulator_descriptions();
        GDALAllRegister();
    }
} // namespace geode
