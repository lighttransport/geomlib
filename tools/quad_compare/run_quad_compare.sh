#!/usr/bin/env bash
# Compare geomlib quad remeshing with external baselines.
#
# Usage:
#   ./run_quad_compare.sh mesh1.obj [mesh2.obj ...]
#
# Environment:
#   QUAD_COMPARE_BIN   path to the quad_compare executable
#   QUAD_COMPARE_OUT   output directory (default: ./out)
#   GEOMLIB_ARGS       extra arguments for the geomlib run (e.g. --all-quad)
#   EXTERNAL_RUNNERS   newline-separated "name|command" entries. The command
#                      must contain {in} and {out}; it is executed with bash.
#                      The output OBJ is then measured with --method metrics.
#
# Example:
#   EXTERNAL_RUNNERS=$'quadriflow|quadriflow -i {in} -o {out} -f 2000' \
#     ./run_quad_compare.sh fixtures/sphere.obj
set -euo pipefail

here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
bin="${QUAD_COMPARE_BIN:-$here/build/quad_compare}"
outdir="${QUAD_COMPARE_OUT:-$here/out}"
geomlib_args="${GEOMLIB_ARGS:-}"

if [[ ! -x "$bin" ]]; then
  echo "quad_compare not found at $bin; build tools/quad_compare first" >&2
  exit 1
fi
if [[ $# -eq 0 ]]; then
  echo "usage: $0 mesh.obj [mesh.obj ...]" >&2
  exit 1
fi

mkdir -p "$outdir"
csv="$outdir/metrics.csv"
"$bin" --csv-header > "$csv"

for input in "$@"; do
  base="$(basename "${input%.obj}")"
  geom_out="$outdir/${base}_geomlib.obj"
  # shellcheck disable=SC2086
  "$bin" --method geomlib --input "$input" --output "$geom_out" \
         $geomlib_args --csv >> "$csv"
  echo "geomlib: $input -> $geom_out"

  if [[ -n "${EXTERNAL_RUNNERS:-}" ]]; then
    while IFS='|' read -r name command; do
      [[ -z "$name" ]] && continue
      ext_out="$outdir/${base}_${name}.obj"
      cmd="${command//\{in\}/$input}"
      cmd="${cmd//\{out\}/$ext_out}"
      if eval "$cmd"; then
        "$bin" --method metrics --input "$ext_out" --reference "$input" \
               --label "$name" --csv >> "$csv"
        echo "$name: $input -> $ext_out"
      else
        echo "warning: $name failed on $input" >&2
      fi
    done <<< "$EXTERNAL_RUNNERS"
  fi
done

echo "wrote $csv"
