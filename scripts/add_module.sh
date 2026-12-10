#!/bin/sh
# Register a new module: scripts/add_module.sh <name> (without geomlib_ prefix).
# Appends src/geomlib_<name>.c to the shared source list, includes the header
# from geomlib.h, and registers tests/test_<name>.cpp with ctest if present.
set -e
root=$(cd "$(dirname "$0")/.." && pwd)
n=$1
grep -q "src/geomlib_$n.c" "$root/cmake/geomlib_sources.cmake" || \
  sed -i "s#^)\$#    \${GEOMLIB_ROOT}/src/geomlib_$n.c\n)#" "$root/cmake/geomlib_sources.cmake"
grep -q "\"geomlib_$n.h\"" "$root/include/geomlib/geomlib.h" || \
  sed -i "/#include \"geomlib_tangent.h\"/a #include \"geomlib_$n.h\"" "$root/include/geomlib/geomlib.h"
if [ -f "$root/tests/test_$n.cpp" ] && ! grep -q "test_$n " "$root/tests/CMakeLists.txt"; then
  printf '\nadd_executable(test_%s test_%s.cpp)\ntarget_link_libraries(test_%s PRIVATE geomlib)\nadd_test(NAME test_%s COMMAND test_%s)\n' "$n" "$n" "$n" "$n" "$n" >> "$root/tests/CMakeLists.txt"
fi
