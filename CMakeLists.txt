cmake_minimum_required(VERSION 3.14)

project(geomlib
    VERSION 0.1.0
    DESCRIPTION "A portable geometry processing library"
    LANGUAGES C CXX
)

# C++17 required
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

# Strict C11 for C sources (no GNU extensions). The web build mirrors these
# settings in web/CMakeLists.txt.
set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

option(GEOMLIB_STRICT_C11 "Compile the C core with -pedantic -Werror" OFF)

# Shared source list, used by both the native and Emscripten builds.
set(GEOMLIB_ROOT ${CMAKE_CURRENT_SOURCE_DIR})
include(${CMAKE_CURRENT_SOURCE_DIR}/cmake/geomlib_sources.cmake)

# Build options
option(GEOMLIB_BUILD_TESTS "Build tests" ON)
option(GEOMLIB_BUILD_BENCHMARKS "Build benchmark tools" OFF)
# GEOMLIB_BUILD_EXAMPLES was removed: no example targets exist.

# No RTTI, no exceptions
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fno-rtti -fno-exceptions")
elseif(MSVC)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} /GR- /EHsc")
endif()

# Optional acceleration backends (git submodules under third_party/).
# The core never requires them: each backend-using API has a built-in fallback.
set(_geomlib_lrt_default OFF)
if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/third_party/lightrt/lightrt_c_tri.c AND NOT EMSCRIPTEN)
    set(_geomlib_lrt_default ON)
endif()
set(_geomlib_tvdb_default OFF)
if(EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/third_party/tinyvdb/CMakeLists.txt AND NOT EMSCRIPTEN)
    set(_geomlib_tvdb_default ON)
endif()
option(GEOMLIB_WITH_LIGHTRT "Use lightrt wide SIMD BVH for ray queries" ${_geomlib_lrt_default})
option(GEOMLIB_WITH_TINYVDB "Use tinyvdb sparse grids for volume processing" ${_geomlib_tvdb_default})
option(GEOMLIB_THREADS "Enable multithreaded batch APIs" ON)

# Create library from the shared source list.
add_library(geomlib ${GEOMLIB_SOURCES})

if(GEOMLIB_THREADS AND NOT EMSCRIPTEN)
    find_package(Threads)
    if(Threads_FOUND)
        target_link_libraries(geomlib PUBLIC Threads::Threads)
        target_compile_definitions(geomlib PRIVATE GEOMLIB_HAVE_THREADS=1)
    endif()
endif()

if(GEOMLIB_WITH_LIGHTRT)
    set(_lrt ${CMAKE_CURRENT_SOURCE_DIR}/third_party/lightrt)
    add_library(geomlib_lightrt STATIC ${_lrt}/lightrt_c_tri.c)
    target_include_directories(geomlib_lightrt PUBLIC $<BUILD_INTERFACE:${_lrt}>)
    set_target_properties(geomlib_lightrt PROPERTIES POSITION_INDEPENDENT_CODE ON)
    target_link_libraries(geomlib PRIVATE $<BUILD_INTERFACE:geomlib_lightrt>)
    target_compile_definitions(geomlib PRIVATE GEOMLIB_HAVE_LIGHTRT=1)
endif()

if(GEOMLIB_WITH_TINYVDB)
    set(TINYVDB_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
    set(TINYVDB_BUILD_TESTS OFF CACHE BOOL "" FORCE)
    set(TINYVDB_BUILD_GPU OFF CACHE BOOL "" FORCE)
    set(TINYVDB_BUILD_VDBRENDER OFF CACHE BOOL "" FORCE)
    set(TINYVDB_BUILD_TVDBVIEW OFF CACHE BOOL "" FORCE)
    set(TINYVDB_BUILD_PYTHON OFF CACHE BOOL "" FORCE)
    set(TINYVDB_USE_ZSTD OFF CACHE BOOL "" FORCE)
    add_subdirectory(third_party/tinyvdb EXCLUDE_FROM_ALL)
    target_link_libraries(geomlib PRIVATE $<BUILD_INTERFACE:tinyvdb_mesh_ops>)
    target_compile_definitions(geomlib PRIVATE GEOMLIB_HAVE_TINYVDB=1)
endif()

if(GEOMLIB_STRICT_C11)
    if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
        target_compile_options(geomlib PRIVATE -pedantic -Wall -Wextra -Werror)
    endif()
endif()

target_include_directories(geomlib
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:include>
)

# Link math library on Unix
if(UNIX)
    target_link_libraries(geomlib PUBLIC m)
endif()

# Tests
if(GEOMLIB_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

# Benchmarks
if(GEOMLIB_BUILD_BENCHMARKS)
    add_executable(benchmark_sdf scripts/benchmark_sdf.c)
    target_link_libraries(benchmark_sdf PRIVATE geomlib)
    add_executable(benchmark_tangent scripts/benchmark_tangent.c)
    target_link_libraries(benchmark_tangent PRIVATE geomlib)
    add_executable(benchmark_accel scripts/benchmark_accel.c)
    target_link_libraries(benchmark_accel PRIVATE geomlib)
endif()

# Installation
include(GNUInstallDirs)

# Backend archives are linked into the build tree only; install them next to
# libgeomlib so static consumers can link them explicitly.
foreach(_be geomlib_lightrt tinyvdb_mesh_ops tinyvdb)
    if(TARGET ${_be})
        install(FILES $<TARGET_FILE:${_be}> DESTINATION ${CMAKE_INSTALL_LIBDIR})
    endif()
endforeach()
install(TARGETS geomlib
    EXPORT geomlibTargets
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)

install(DIRECTORY include/geomlib
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)

install(EXPORT geomlibTargets
    FILE geomlibTargets.cmake
    NAMESPACE geomlib::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/geomlib
)
