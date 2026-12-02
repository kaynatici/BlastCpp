cmake_minimum_required(VERSION 3.20)

if(POLICY CMP0135)
    cmake_policy(SET CMP0135 NEW)
endif()

project(blastcpp VERSION 0.1.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Compiler warning flags target (strict: -Wall -Wextra -Wpedantic, no warnings allowed)
add_library(blastcpp_warnings INTERFACE)
if(MSVC)
    target_compile_options(blastcpp_warnings INTERFACE /W4 /WX /permissive-)
else()
    target_compile_options(blastcpp_warnings INTERFACE -Wall -Wextra -Wpedantic -Werror)
    # -Wmaybe-uninitialized is GCC-only; Clang rejects it under -Werror.
    if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
        target_compile_options(blastcpp_warnings INTERFACE -Wno-maybe-uninitialized)
    endif()
endif()

# Dependencies
include(FetchContent)
FetchContent_Declare(
    nlohmann_json
    URL https://github.com/nlohmann/json/releases/download/v3.11.3/json.tar.xz
)
FetchContent_MakeAvailable(nlohmann_json)

# Find OpenSSL for HTTPS / NCBI Remote Backend
find_package(OpenSSL)
if(OPENSSL_FOUND)
    message(STATUS "OpenSSL found (${OPENSSL_VERSION}): enabling HTTPS support")
    add_compile_definitions(CPPHTTPLIB_OPENSSL_SUPPORT)
    add_compile_definitions(BLASTCPP_HAS_OPENSSL=1)
    set(HTTPLIB_REQUIRE_OPENSSL ON CACHE BOOL "" FORCE)
else()
    message(WARNING "OpenSSL not found: HTTPS / NCBI remote backend will be disabled")
    set(HTTPLIB_REQUIRE_OPENSSL OFF CACHE BOOL "" FORCE)
endif()

FetchContent_Declare(
    httplib
    URL https://github.com/yhirose/cpp-httplib/archive/refs/tags/v0.15.3.tar.gz
)
set(HTTPLIB_REQUIRE_ZLIB OFF CACHE BOOL "" FORCE)
set(HTTPLIB_REQUIRE_BROTLI OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(httplib)


find_package(Threads REQUIRED)
find_package(ZLIB REQUIRED) # NCBI returns JSON2 results as ZIP archives

# Core library
add_library(blastcpp_core
    src/encoding.cpp
    src/fileutil.cpp
    src/ziparchive.cpp
    src/fasta.cpp
    src/dust.cpp
    src/index.cpp
    src/seed.cpp
    src/extend.cpp
    src/gapped.cpp
    src/stats.cpp
    src/search.cpp
    src/search_params_schema.cpp
    src/output.cpp
    src/backend.cpp
    src/blast_json.cpp
    src/config.cpp
    src/subprocess.cpp
    src/backend_local.cpp
    src/backend_blastplus.cpp
    src/backend_ncbi.cpp
    src/backend_ncbi_parse.cpp
    src/database_registry.cpp
    src/job_manager.cpp
    src/server.cpp
    src/server_routes.cpp
    src/logger.cpp
)

target_include_directories(blastcpp_core PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

target_link_libraries(blastcpp_core PUBLIC
    nlohmann_json::nlohmann_json
    httplib::httplib
    Threads::Threads
    ZLIB::ZLIB
    $<$<BOOL:${OPENSSL_FOUND}>:OpenSSL::SSL>
    $<$<BOOL:${OPENSSL_FOUND}>:OpenSSL::Crypto>
    PRIVATE blastcpp_warnings
)

# CLI executable
add_executable(blastcpp
    src/main.cpp
)

target_link_libraries(blastcpp PRIVATE blastcpp_core blastcpp_warnings)

# Server executable
add_executable(blastcpp_server
    src/server_main.cpp
)

target_link_libraries(blastcpp_server PRIVATE blastcpp_core blastcpp_warnings)

# Tests
option(BUILD_TESTING "Build tests" ON)
if(BUILD_TESTING)
    FetchContent_Declare(
        Catch2
        URL https://github.com/catchorg/Catch2/archive/refs/tags/v3.5.4.tar.gz
    )
    FetchContent_MakeAvailable(Catch2)

    enable_testing()

    add_executable(blastcpp_tests
        tests/test_encoding.cpp
        tests/test_fasta.cpp
        tests/test_dust.cpp
        tests/test_index.cpp
        tests/test_index_corruption.cpp
        tests/test_cancellation.cpp
        tests/test_output_correctness.cpp
        tests/test_server_hardening.cpp
        tests/test_memory_bounds.cpp
        tests/test_adaptive_band.cpp
        tests/test_core_leftovers.cpp
        tests/test_server_leftovers.cpp
        tests/test_ncbi_json2_zip.cpp
        tests/test_blast_json.cpp
        tests/test_param_schema.cpp
        tests/test_job_store.cpp
        tests/test_seed.cpp
        tests/test_extend.cpp
        tests/test_gapped.cpp
        tests/test_stats.cpp
        tests/test_search.cpp
        tests/test_server.cpp
        tests/test_backend.cpp
        tests/test_ncbi_remote.cpp
        tests/test_part11c.cpp
        tests/test_part12b.cpp
        tests/test_part12c.cpp
    )

    target_link_libraries(blastcpp_tests PRIVATE
        blastcpp_core
        blastcpp_warnings
        Catch2::Catch2WithMain
    )

    # Lets tests drive the CLI end to end.
    add_dependencies(blastcpp_tests blastcpp)
    target_compile_definitions(blastcpp_tests PRIVATE BLASTCPP_CLI_PATH="$<TARGET_FILE:blastcpp>")

    include(CTest)
    include(Catch)
    catch_discover_tests(blastcpp_tests
        DISCOVERY_MODE PRE_TEST
        EXTRA_ARGS "--allow-running-no-tests"
    )
endif()

