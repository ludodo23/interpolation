cmake_minimum_required(VERSION 3.16)
project(interpolation CXX)

set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# -------------------------
# OPTIONS (pilotées par Conan ou manuellement)
# -------------------------
option(ENABLE_TRACY    "Enable Tracy profiler"    OFF)
option(ENABLE_ASAN     "Enable AddressSanitizer"  OFF)
option(ENABLE_UBSAN    "Enable UndefinedBehaviorSanitizer" OFF)
option(ENABLE_COVERAGE "Enable coverage"          OFF)
option(ENABLE_PERF     "Enable perf-friendly flags" OFF)

# -------------------------
# LIB HEADER-ONLY
# -------------------------
add_library(interpolation INTERFACE)
target_include_directories(interpolation INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

# -------------------------
# TESTS
# -------------------------
option(INTERPOLATION_WITH_EIGEN "Enable Eigen-based Chebyshev interpolation" OFF)
if(INTERPOLATION_WITH_EIGEN)
    find_package(Eigen3 3.4 REQUIRED)
    target_link_libraries(interpolation INTERFACE Eigen3::Eigen)
    target_compile_definitions(interpolation INTERFACE INTERPOLATION_WITH_EIGEN=1)
endif()

include(CTest)
if(BUILD_TESTING)
    add_subdirectory(tests)
endif()