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

#include <geode/geosciences/explicit/representation/io/well_input.hpp>

#include <geode/geosciences_io/model/common.hpp>

namespace geode::internal
{
    /*!
     * Readers of the formats already read as EdgedCurve3D (.dat, .dev, .txt).
     * The curve is converted into a Well without geology: two Corners (the
     * ends) and one Line. The Well takes the name of the curve.
     * A .txt file with a BEGIN HEADER block is a Petrel well heads file and
     * gives one vertical Well per row (a factory key holds one reader per
     * extension, so the .txt reader dispatches on the content).
     */
    class WellDatWellInput final : public WellInput
    {
    public:
        explicit WellDatWellInput( std::string_view filename )
            : WellInput( filename )
        {
        }

        static std::string_view extension()
        {
            static constexpr auto EXT = "dat";
            return EXT;
        }

        std::vector< Well > read() final;

        AdditionalFiles additional_files() const final
        {
            return {};
        }

        index_t object_priority() const final
        {
            return 0;
        }

        Percentage is_loadable() const final;
    };

    class WellDevWellInput final : public WellInput
    {
    public:
        explicit WellDevWellInput( std::string_view filename )
            : WellInput( filename )
        {
        }

        static std::string_view extension()
        {
            static constexpr auto EXT = "dev";
            return EXT;
        }

        std::vector< Well > read() final;

        AdditionalFiles additional_files() const final
        {
            return {};
        }

        index_t object_priority() const final
        {
            return 0;
        }

        Percentage is_loadable() const final;
    };

    class WellTxtWellInput final : public WellInput
    {
    public:
        explicit WellTxtWellInput( std::string_view filename )
            : WellInput( filename )
        {
        }

        static std::string_view extension()
        {
            static constexpr auto EXT = "txt";
            return EXT;
        }

        std::vector< Well > read() final;

        AdditionalFiles additional_files() const final
        {
            return {};
        }

        index_t object_priority() const final
        {
            return 0;
        }

        Percentage is_loadable() const final;
    };
} // namespace geode::internal
