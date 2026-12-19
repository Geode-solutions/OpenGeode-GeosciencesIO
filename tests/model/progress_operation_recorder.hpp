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

#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include <absl/algorithm/container.h>
#include <absl/time/time.h>

#include <geode/basic/logger.hpp>
#include <geode/basic/progress_logger_client.hpp>
#include <geode/basic/progress_logger_manager.hpp>
#include <geode/basic/progress_operation.hpp>

#include <geode/geosciences_io/model/common.hpp>

namespace geode
{
    namespace test
    {
        /*!
         * Records every progress operation update, to check the progress
         * reported by an export.
         */
        class RecordingClient : public ProgressLoggerClient
        {
        public:
            static void register_client()
            {
                ProgressLoggerManager::register_client(
                    std::make_unique< RecordingClient >() );
            }

            static std::vector< ProgressOperation > take()
            {
                const std::lock_guard< std::mutex > locking{ mutex() };
                auto result = std::move( operations() );
                operations().clear();
                return result;
            }

        private:
            static std::mutex& mutex()
            {
                static std::mutex mutex;
                return mutex;
            }

            static std::vector< ProgressOperation >& operations()
            {
                static std::vector< ProgressOperation > operations;
                return operations;
            }

            void start( const uuid& /*progress_logger_id*/,
                Logger::LEVEL /*level*/,
                const std::string& /*message*/,
                index_t /*nb_steps*/ ) override
            {
            }

            void update( const uuid& /*progress_logger_id*/,
                Logger::LEVEL /*level*/,
                index_t /*current_step*/,
                index_t /*nb_steps*/ ) override
            {
            }

            void completed( const uuid& /*progress_logger_id*/,
                Logger::LEVEL /*level*/ ) override
            {
            }

            void failed( const uuid& /*progress_logger_id*/,
                Logger::LEVEL /*level*/ ) override
            {
            }

            void operation_update( const ProgressOperation& operation ) override
            {
                const std::lock_guard< std::mutex > locking{ mutex() };
                operations().push_back( operation );
            }
        };

        /*!
         * Sends every operation update while alive, and forgets the updates
         * recorded before it.
         */
        class EveryOperationEvent
        {
        public:
            EveryOperationEvent()
            {
                ProgressLoggerManager::set_operation_refresh_interval(
                    absl::ZeroDuration() );
                RecordingClient::take();
            }

            ~EveryOperationEvent()
            {
                ProgressLoggerManager::set_operation_refresh_interval(
                    absl::Seconds( 1 ) );
            }

            EveryOperationEvent( const EveryOperationEvent& ) = delete;
            EveryOperationEvent& operator=(
                const EveryOperationEvent& ) = delete;
            EveryOperationEvent( EveryOperationEvent&& ) = delete;
            EveryOperationEvent& operator=( EveryOperationEvent&& ) = delete;
        };

        /*!
         * Checks that the recorded updates hold one operation whose root has
         * the given message, with a running snapshot listing a child logger,
         * and a completed snapshot with fraction 1.
         */
        inline void check_progress_operation( std::string_view message )
        {
            const auto operations = RecordingClient::take();
            std::optional< uuid > operation_id;
            bool has_child{ false };
            for( const auto& operation : operations )
            {
                if( operation.status != PROGRESS_STATUS::running
                    || operation.loggers.empty()
                    || operation.loggers.front().message != message )
                {
                    continue;
                }
                operation_id = operation.id;
                has_child = has_child || operation.loggers.size() > 1;
            }
            OpenGeodeGeosciencesIOModelException::test(
                operation_id.has_value(), "No progress operation named ",
                message );
            OpenGeodeGeosciencesIOModelException::test( has_child,
                "Progress operation ", message, " should list a child logger" );
            const auto completed = absl::c_any_of(
                operations, [&operation_id]( const auto& operation ) {
                    return operation.id == operation_id.value()
                           && operation.status == PROGRESS_STATUS::completed
                           && operation.fraction == 1.;
                } );
            OpenGeodeGeosciencesIOModelException::test( completed,
                "Progress operation ", message,
                " should complete with fraction 1" );
        }
    } // namespace test
} // namespace geode
