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
if(ENABLE_ASAN OR ENABLE_COVERAGE OR ENABLE_PERF)
    if(NOT CMAKE_CXX_COMPILER_ID MATCHES "^(GNU|Clang|AppleClang)$"
       OR CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
        message(FATAL_ERROR
            "ENABLE_ASAN, ENABLE_COVERAGE, and ENABLE_PERF require GCC or "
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

if(ENABLE_COVERAGE)
    target_compile_options(test_interpolation PRIVATE --coverage -O0)
    target_link_options(test_interpolation PRIVATE --coverage)
endif()

if(ENABLE_PERF)
    target_compile_options(test_interpolation PRIVATE -fno-omit-frame-pointer)
endif()

# -------------------------
# TRACY
# -------------------------
if(ENABLE_TRACY)
    add_definitions(-DTRACY_ENABLE)
    include(FetchContent)
    FetchContent_Declare(
        tracy
        GIT_REPOSITORY https://github.com/wolfpld/tracy.git
        GIT_TAG master
    )
    FetchContent_MakeAvailable(tracy)
    target_link_libraries(test_interpolation PRIVATE Tracy::TracyClient)
endif()

# -------------------------
# TESTS (CTest + Catch2)
# -------------------------
include(Catch)
catch_discover_tests(test_interpolation)