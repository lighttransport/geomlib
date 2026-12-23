cmake_minimum_required(VERSION 3.14)

project(quad_compare LANGUAGES C CXX)

# Standalone comparison tool. Heavy/GPL baseline libraries are deliberately
# NOT part of this CMake project: external tools are executed as separate
# processes. See README.md.
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(GEOMLIB_ROOT "${CMAKE_CURRENT_SOURCE_DIR}/../.." CACHE PATH
    "Path to the geomlib source tree")
set(GEOMLIB_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(GEOMLIB_BUILD_BENCHMARKS OFF CACHE BOOL "" FORCE)

add_subdirectory("${GEOMLIB_ROOT}" "${CMAKE_CURRENT_BINARY_DIR}/geomlib")

add_executable(quad_compare
    src/quad_compare.cpp
    src/obj_poly.cpp
    src/metrics.cpp
)
target_link_libraries(quad_compare PRIVATE geomlib)
target_include_directories(quad_compare PRIVATE src)

# Field-pipeline quality table (no external baselines needed).
add_executable(field_bench
    src/field_bench.cpp
    src/metrics.cpp
)
target_link_libraries(field_bench PRIVATE geomlib)
target_include_directories(field_bench PRIVATE src)

# One row per shape over many shapes, to compare two versions of the library.
add_executable(quad_sweep src/quad_sweep.cpp)
target_link_libraries(quad_sweep PRIVATE geomlib)

install(TARGETS quad_compare RUNTIME DESTINATION bin OPTIONAL)
