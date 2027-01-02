cmake_minimum_required(VERSION 3.16)
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/VERSION" PROJECT_VERSION)
project(interpolation VERSION ${PROJECT_VERSION} LANGUAGES CXX)

# Version header is generated from the root VERSION file (single source of
# truth, same pattern as ode) and is never checked in.
set(INTERPOLATION_VERSION "${PROJECT_VERSION}")
configure_file(cmake/version.hpp.in
    "${CMAKE_CURRENT_BINARY_DIR}/generated/interpolation/version.hpp" @ONLY)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)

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
add_library(interpolation::interpolation ALIAS interpolation)
target_compile_features(interpolation INTERFACE cxx_std_14)
target_include_directories(interpolation INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/generated>
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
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
 
install(TARGETS interpolation EXPORT interpolationTargets)
install(FILES include/interpolation.hpp DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(DIRECTORY include/interpolation DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/generated/interpolation/version.hpp"
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/interpolation)
install(FILES LICENSE.en LICENSE.fr DESTINATION ${CMAKE_INSTALL_DATADIR}/licenses/interpolation)
set(config_dir "${CMAKE_INSTALL_LIBDIR}/cmake/interpolation")
install(EXPORT interpolationTargets NAMESPACE interpolation:: DESTINATION "${config_dir}")
configure_package_config_file(cmake/interpolationConfig.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/interpolationConfig.cmake"
    INSTALL_DESTINATION "${config_dir}")
write_basic_package_version_file("${CMAKE_CURRENT_BINARY_DIR}/interpolationConfigVersion.cmake"
    VERSION "${PROJECT_VERSION}" COMPATIBILITY SameMajorVersion ARCH_INDEPENDENT)
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/interpolationConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/interpolationConfigVersion.cmake" DESTINATION "${config_dir}")
