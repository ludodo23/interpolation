# -------------------------
# DEPENDENCIES
# -------------------------
find_package(Catch2 3 REQUIRED)

# -------------------------
# TARGET
# -------------------------
file(GLOB INTERPOLATION_TEST_SOURCES CONFIGURE_DEPENDS
    "${CMAKE_CURRENT_SOURCE_DIR}/test_*.cpp"
)
add_executable(test_interpolation ${INTERPOLATION_TEST_SOURCES})

target_link_libraries(test_interpolation PRIVATE
    interpolation               # ← hérite de include/ via INTERFACE
    Catch2::Catch2WithMain
)

target_compile_definitions(test_interpolation PRIVATE
    $<$<CXX_COMPILER_ID:MSVC>:_USE_MATH_DEFINES>
)

# -------------------------
# FLAGS PROFILING / DEBUG
# -------------------------
if(ENABLE_ASAN OR ENABLE_UBSAN OR ENABLE_COVERAGE OR ENABLE_PERF)
    if(NOT CMAKE_CXX_COMPILER_ID MATCHES "^(GNU|Clang|AppleClang)$"
       OR CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
        message(FATAL_ERROR
            "ENABLE_ASAN, ENABLE_UBSAN, ENABLE_COVERAGE, and ENABLE_PERF require GCC or "
            "Clang with a GNU-style command line (detected: "
            "${CMAKE_CXX_COMPILER_ID} ${CMAKE_CXX_COMPILER_FRONTEND_VARIANT})."
        )
    endif()
    target_compile_options(test_interpolation PRIVATE -g)
endif()

if(ENABLE_ASAN)
    target_compile_options(test_interpolation PRIVATE -fsanitize=address)
    target_link_options(test_interpolation PRIVATE -fsanitize=address)
endif()

if(ENABLE_UBSAN)
    # Float-to-integer overflow is not covered by every compiler's undefined group.
    # Disable recovery so a diagnostic fails CTest rather than merely logging it.
    target_compile_options(test_interpolation PRIVATE
        -fsanitize=undefined,float-cast-overflow -fno-sanitize-recover=all)
    target_link_options(test_interpolation PRIVATE
        -fsanitize=undefined,float-cast-overflow -fno-sanitize-recover=all)
endif()

if(ENABLE_COVERAGE)
    target_compile_options(test_interpolation PRIVATE --coverage -O0 -fprofile-update=atomic)
    target_link_options(test_interpolation PRIVATE --coverage)
endif()

if(ENABLE_PERF)
    target_compile_options(test_interpolation PRIVATE -fno-omit-frame-pointer)
endif()

# -------------------------
# TRACY
# -------------------------
if(ENABLE_TRACY)
    # Conan CMakeDeps provides the pinned profiler package.
    find_package(Tracy CONFIG REQUIRED)
    # Keep profiler dependencies and definitions confined to the workload executable.
    add_executable(profile_interpolation profile_interpolation.cpp)
    target_link_libraries(profile_interpolation PRIVATE interpolation Tracy::TracyClient)
    target_compile_definitions(profile_interpolation PRIVATE TRACY_ENABLE INTERPOLATION_ENABLE_TRACY=1)
    target_link_libraries(test_interpolation PRIVATE Tracy::TracyClient)
    target_compile_definitions(test_interpolation PRIVATE TRACY_ENABLE INTERPOLATION_ENABLE_TRACY=1)
    add_test(NAME profile_interpolation_smoke COMMAND profile_interpolation)
    set_tests_properties(profile_interpolation_smoke PROPERTIES TIMEOUT 60)
endif()

# -------------------------
# TESTS (CTest + Catch2)
# -------------------------
include(Catch)
catch_discover_tests(test_interpolation)

# Standalone timing baseline: deliberately do not inherit test instrumentation.
add_executable(benchmark_interpolation benchmark_interpolation.cpp)
target_link_libraries(benchmark_interpolation PRIVATE interpolation)
add_test(NAME benchmark_interpolation_smoke COMMAND benchmark_interpolation --smoke)
set_tests_properties(benchmark_interpolation_smoke PROPERTIES TIMEOUT 60)

# Compile and execute the getting-started examples in every test configuration.
add_executable(getting_started_example getting_started_example.cpp)
target_link_libraries(getting_started_example PRIVATE interpolation)
add_test(NAME getting_started_example COMMAND getting_started_example)
