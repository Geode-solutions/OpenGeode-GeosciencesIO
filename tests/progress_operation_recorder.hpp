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

#include <geode/basic/common.hpp>
#include <geode/basic/logger.hpp>
#include <geode/basic/progress_logger.hpp>
#include <geode/basic/progress_logger_client.hpp>
#include <geode/basic/progress_logger_manager.hpp>
#include <geode/basic/progress_operation.hpp>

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

            static std::vector< uuid > take_failed()
            {
                const std::lock_guard< std::mutex > locking{ mutex() };
                auto result = std::move( failed_loggers() );
                failed_loggers().clear();
                return result;
            }

        private:
            static std::vector< uuid >& failed_loggers()
            {
                static std::vector< uuid > loggers;
                return loggers;
            }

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

            void failed( const uuid& progress_logger_id,
                Logger::LEVEL /*level*/ ) override
            {
                const std::lock_guard< std::mutex > locking{ mutex() };
                failed_loggers().push_back( progress_logger_id );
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
                RecordingClient::take_failed();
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
         * Checks that the recorded updates hold one operation, started by the
         * test as an application would, in which the logger with the given
         * message lists a child logger in a running snapshot, that no logger
         * failed, and that the operation completes with fraction 1.
         */
        inline void check_progress_operation( std::string_view message )
        {
            const auto operations = RecordingClient::take();
            OpenGeodeBasicException::test(
                RecordingClient::take_failed().empty(), "Progress operation ",
                message, " should not end any logger as failed" );
            std::optional< uuid > operation_id;
            bool has_child{ false };
            for( const auto& operation : operations )
            {
                if( operation.status != PROGRESS_STATUS::running )
                {
                    continue;
                }
                for( const auto& logger : operation.loggers )
                {
                    if( logger.message != message )
                    {
                        continue;
                    }
                    operation_id = operation.id;
                    has_child = has_child
                                || absl::c_any_of( operation.loggers,
                                    [&logger]( const auto& other ) {
                                        return other.parent == logger.id;
                                    } );
                }
            }
            OpenGeodeBasicException::test( operation_id.has_value(),
                "No progress operation named ", message );
            OpenGeodeBasicException::test( has_child, "Progress operation ",
                message, " should list a child logger" );
            const auto completed = absl::c_any_of(
                operations, [&operation_id]( const auto& operation ) {
                    return operation.id == operation_id.value()
                           && operation.status == PROGRESS_STATUS::completed
                           && operation.fraction == 1.;
                } );
            OpenGeodeBasicException::test( completed, "Progress operation ",
                message, " should complete with fraction 1" );
        }

        /*!
         * Runs the export inside an operation root of the test, as an
         * application does, and checks the progress of the export.
         */
        template < typename Export >
        void check_export_progress( std::string_view message, Export&& run )
        {
            const EveryOperationEvent every_event;
            {
                ProgressLogger operation{ ProgressLogger::root,
                    Logger::LEVEL::info, "Test operation", 1 };
                run();
                operation.increment();
            }
            check_progress_operation( message );
        }

        /*!
         * Runs a load or a save inside an operation root of the test, as an
         * application does, and checks that a running snapshot lists the
         * logger with the given message, with the given number of steps, as
         * a child of the entry logger opened by OpenGeode ("Loading <type>"
         * or "Saving <type>"), that no logger failed, and that the operation
         * completes with fraction 1.
         */
        template < typename Run >
        void check_io_progress( std::string_view entry_message,
            std::string_view message,
            index_t nb_steps,
            Run&& run )
        {
            const EveryOperationEvent every_event;
            {
                ProgressLogger operation{ ProgressLogger::root,
                    Logger::LEVEL::info, "Test operation", 1 };
                run();
                operation.increment();
            }
            const auto operations = RecordingClient::take();
            OpenGeodeBasicException::test(
                RecordingClient::take_failed().empty(), "Progress of ", message,
                " should not end any logger as failed" );
            std::optional< uuid > operation_id;
            for( const auto& operation : operations )
            {
                if( operation.status != PROGRESS_STATUS::running )
                {
                    continue;
                }
                const auto find = [&operation]( std::string_view searched ) {
                    return absl::c_find_if(
                        operation.loggers, [&searched]( const auto& logger ) {
                            return logger.message == searched;
                        } );
                };
                const auto entry = find( entry_message );
                const auto logger = find( message );
                if( entry == operation.loggers.end()
                    || logger == operation.loggers.end()
                    || logger->parent != entry->id )
                {
                    continue;
                }
                OpenGeodeBasicException::test( logger->nb_steps == nb_steps,
                    "Progress logger ", message, " should have ", nb_steps,
                    " steps, got ", logger->nb_steps );
                operation_id = operation.id;
            }
            OpenGeodeBasicException::test( operation_id.has_value(),
                "No progress operation lists ", message, " under ",
                entry_message );
            const auto completed = absl::c_any_of(
                operations, [&operation_id]( const auto& operation ) {
                    return operation.id == operation_id.value()
                           && operation.status == PROGRESS_STATUS::completed
                           && operation.fraction == 1.;
                } );
            OpenGeodeBasicException::test( completed, "Progress of ", message,
                " should complete with fraction 1" );
        }
    } // namespace test
} // namespace geode
