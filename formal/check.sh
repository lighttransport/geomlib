#!/bin/bash
# Check all core-Lean formalization files and verify the generated C tables.
set -e
cd "$(dirname "$0")/.."
for f in formal/GeomLibFormal/*.lean; do
    echo "checking $f"
    lean "$f"
done
check_table () {
    local gen="$1" out="$2" tmp
    tmp=$(mktemp)
    lean "$gen" > "$tmp"
    cmp "$tmp" "$out"
    rm -f "$tmp"
}
check_table formal/gen_mc_table.lean include/geomlib/generated/mc_table.h
check_table formal/gen_tangent_acos.lean include/geomlib/generated/tangent_acos_table.h
echo "All Lean checks passed; generated tables are up to date."
