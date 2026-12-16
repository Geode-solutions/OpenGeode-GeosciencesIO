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

#include <string>
#include <string_view>

#include <absl/types/span.h>

#include <geode/geosciences_io/model/common.hpp>

namespace geode
{
    FORWARD_DECLARATION_DIMENSION_CLASS( PointSet );
    FORWARD_DECLARATION_DIMENSION_CLASS( SolidMesh );
    FORWARD_DECLARATION_DIMENSION_CLASS( AABBTree );
    FORWARD_DECLARATION_DIMENSION_CLASS( Point );
    ALIAS_3D( PointSet );
    ALIAS_3D( SolidMesh );
    ALIAS_3D( AABBTree );
    ALIAS_3D( Point );
    class PhysicalProblem;
} // namespace geode

namespace geode::internal
{
    /// Index of the solid polyhedron containing the point, the nearest to the
    /// point among the polyhedra containing it. NO_ID if the point is outside
    /// the solid.
    [[nodiscard]] index_t containing_cell( const SolidMesh3D& solid,
        const AABBTree3D& aabb,
        const Point3D& point );

    /// Throws a data error if the name is one of the names already added
    /// @param[in] context Prefix of the exception message, e.g.
    /// "[GeosSimulator] Well perforations"
    void check_not_already_added( std::string_view name,
        absl::Span< const std::string > names,
        std::string_view context );

    /// Simulator-neutral part of the export of a problem on a model: output
    /// directory and file prefix. The model and the problem must outlive it.
    template < typename Model >
    class SimulationExporterImpl
    {
        OPENGEODE_DISABLE_COPY_AND_MOVE( SimulationExporterImpl );

    protected:
        /// The stem of the directory is used as file prefix: throws a data
        /// error if it is empty.
        /// @param[in] context Prefix of the exception message
        SimulationExporterImpl( std::string_view files_directory,
            const Model& model,
            const PhysicalProblem& problem,
            std::string_view context );
        ~SimulationExporterImpl();

        [[nodiscard]] const Model& model() const;
        [[nodiscard]] const PhysicalProblem& problem() const;
        [[nodiscard]] std::string_view files_directory() const;
        [[nodiscard]] std::string_view prefix() const;

        /// Creates the output directory and its missing parents
        void create_files_directory() const;

    private:
        const Model& model_;
        const PhysicalProblem& problem_;
        std::string files_directory_;
        std::string prefix_;
    };
} // namespace geode::internal
