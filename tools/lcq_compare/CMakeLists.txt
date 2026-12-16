cmake_minimum_required(VERSION 3.14)
project(lcq_compare C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

add_subdirectory(../.. geomlib_build)

add_executable(field_dump field_dump.c)
target_link_libraries(field_dump PRIVATE geomlib)
