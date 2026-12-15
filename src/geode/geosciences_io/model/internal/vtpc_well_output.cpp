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

#include <geode/geosciences_io/model/internal/vtpc_well_output.hpp>

#include <string>
#include <string_view>
#include <vector>

#include <pugixml.hpp>

#include <geode/geosciences/explicit/representation/core/well.hpp>

#include <geode/geosciences_io/model/internal/vtpc_geosciences_output_impl.hpp>

namespace
{
    /*!
     * VTPC output of a Well: the generic Wire assembly plus the Horizons and
     * StratigraphicUnits groups
     */
    class VTPCWellOutputImpl
        : public geode::internal::VTPCStratigraphicOutputImpl< geode::Well, 1 >
    {
    public:
        VTPCWellOutputImpl( std::string_view filename, const geode::Well& well )
            : geode::internal::VTPCStratigraphicOutputImpl< geode::Well, 1 >{
                  filename, well
              }
        {
        }

    protected:
        void write_assembly_groups( pugi::xml_node assembly_root ) override
        {
            geode::detail::VTPCOutputImpl< geode::Well,
                1 >::write_assembly_groups( assembly_root );
            this->write_stratigraphic_groups( assembly_root );
        }
    };
} // namespace

namespace geode::internal
{
    std::vector< std::string > VTPCWellOutput::write( const Well& well ) const
    {
        VTPCWellOutputImpl impl{ filename(), well };
        impl.write_file();
        return impl.files();
    }
} // namespace geode::internal
