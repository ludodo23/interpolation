cmake_minimum_required(VERSION 3.16)
project(PackageTest CXX)

find_package(interpolation CONFIG REQUIRED)

add_executable(example src/example.cpp)
target_link_libraries(example interpolation::interpolation)
set_target_properties(example PROPERTIES CXX_STANDARD 14 CXX_STANDARD_REQUIRED YES CXX_EXTENSIONS NO)
option(EXPECT_EIGEN "Expect Eigen support" OFF)
target_compile_definitions(example PRIVATE EXPECT_EIGEN=$<BOOL:${EXPECT_EIGEN}>)
enable_testing()
add_test(NAME consumer COMMAND example)
