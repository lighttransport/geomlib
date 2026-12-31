cmake_minimum_required(VERSION 3.14)
project(asset_bench LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(GEOMLIB_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/../.." CACHE PATH "Path to the geomlib source tree")
set(GEOMLIB_BUILD_TESTS OFF CACHE BOOL "" FORCE)
add_subdirectory("${GEOMLIB_ROOT}" "${CMAKE_CURRENT_BINARY_DIR}/geomlib")

add_executable(asset_bench asset_bench.cpp)
target_link_libraries(asset_bench PRIVATE geomlib)
target_include_directories(asset_bench PRIVATE "${GEOMLIB_ROOT}/tests")
