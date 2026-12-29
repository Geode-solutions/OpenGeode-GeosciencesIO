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

#include <geode/geosciences_io/model/internal/smh3d_input.hpp>

#include <utility>
#include <vector>

#include <geode/basic/filename.hpp>
#include <geode/basic/percentage.hpp>
#include <geode/basic/string.hpp>

#include <geode/geosciences/explicit/representation/builder/structural_model_builder.hpp>
#include <geode/geosciences/explicit/representation/core/structural_model.hpp>

#include <geode/geosciences_io/model/internal/smh3d_model_builder.hpp>
#include <geode/geosciences_io/model/internal/smh3d_reader.hpp>

namespace geode::internal
{
    std::vector< StructuralModel > SMH3DInput::read()
    {
        auto [model, inspection_required] =
            build_smh3d_model( read_smh3d( filename() ) );
        if( inspection_required )
        {
            need_to_inspect_result();
        }
        StructuralModelBuilder{ model }.set_name(
            filename_without_extension( to_string( filename() ) ).string() );
        std::vector< StructuralModel > models;
        models.emplace_back( std::move( model ) );
        return models;
    }

    Percentage SMH3DInput::is_loadable() const
    {
        return Percentage{ is_smh3d( filename() ) ? 1. : 0. };
    }
} // namespace geode::internal
