# Quad remeshing comparison harness

This directory measures geomlib's triangle-to-quad conversion against
permissively licensed and copyleft baselines **without linking any of them into
`libgeomlib`**. External tools run as separate processes and their OBJ output is
measured with the same metric code.

## Build

```sh
cmake -S tools/quad_compare -B tools/quad_compare/build
cmake --build tools/quad_compare/build -j
```

## Measure geomlib

```sh
tools/quad_compare/build/quad_compare \
  --method geomlib --input mesh.obj --output out/mesh_quads.obj
```

JSON is printed by default. `--csv` prints one CSV row and `--csv-header`
prints the header. Options mirror `geomlib_quadremesh_params`:

| Flag | Meaning |
|---|---|
| `--target-edge-length L` | isotropic pre-remesh before pairing |
| `--pre-remesh-passes N` | split/collapse/flip budget |
| `--all-quad` | conforming linear split, output is 100% quads |
| `--greedy` | greedy matching only |
| `--no-project` | disable projection onto the input surface |
| `--smoothing N` | relaxation iterations |

## Measure an external result

Any tool that writes a polygon OBJ can be measured:

```sh
quad_compare --method metrics --input quadriflow_result.obj \
             --reference original.obj
```

The metric code supports triangles, quads, and fans for `n > 4` faces. Faces
with more than four corners are fan-triangulated for statistics and their
quad-only metrics are consequently reported as triangles.

## Batch comparison

```sh
EXTERNAL_RUNNERS=$'quadriflow|quadriflow -i {in} -o {out} -f 2000' \
  tools/quad_compare/run_quad_compare.sh fixtures/sphere.obj
```

`{in}` and `{out}` are substituted per input. Each runner's OBJ is measured
against the original mesh. Results are appended to `out/metrics.csv`.

## Compare two versions of the library

`quad_sweep` runs `geomlib_quadrangulate_field` over about 400 generated shapes: random
tori, turned and scaled copies, spheres up to 128x64, blocks and rings with several holes,
several parts, and open sheets. It prints one row per run, with a hash of the output.

```bash
# before the change, then again after it
./quad_sweep --no-time tori > before.txt
./quad_sweep --no-time tori > after.txt && diff before.txt after.txt
# all groups, split into four parts that can run side by side
for i in 0 1 2 3; do ./quad_sweep --part $i 4 > part-$i.txt & done; wait
```

The flags at the end of a row name what is wrong with it: `FAILED`, `OPEN` (closed input,
open output), `TOPOLOGY`, `SIZE` (the number of quads is off by more than a third),
`SKEWED` (corners more than 15 degrees off on average), and `NARROW` for tubes with too
little room for the requested size.

Input with a boundary has more columns and flags: `COVER` (the area is off by more than
3%), `GAP` (the boundaries are more than 0.15 quads apart), `LOOPS` (the number of holes
changed), `CORNERS` (a sharp corner of the input has no vertex), `JACOBIAN` (minimum
scaled Jacobian of 0.2 or less) and `PAIRED` (the result of the pairing method).

## Independent open-surface benchmark

Run from the repository root with a Release build. The count is the total
across all shards. Each seed runs once with the field method and P5 enabled.

```sh
cmake -S tools/quad_compare -B tools/quad_compare/build -DCMAKE_BUILD_TYPE=Release
cmake --build tools/quad_compare/build --target quad_sweep -j8
out=$(mktemp -d)
seq 0 62 | xargs -P8 -I{} sh -c \
  'tools/quad_compare/build/quad_sweep --holdout 10000 --part {} 63 > "$1/part-{}"' sh "$out"
python3 tools/quad_compare/summarize_holdout.py 10000 "$out"/part-*
```

PCG stream 83 uses seed 1000000 + ID. IDs modulo four select a punched
torus, a disk, a square with one hole, or a square with two holes. Each
input is rotated independently. For n from 14 through 21 the torus has a
2n by n grid before cutting triangles, and sheets use n by n cells with
a sinusoidal warp. The cutter radii and positions vary with the seed.
Replay a single case with `--holdout 10000 --part ID 10000`.

The summary checks that every ID occurs once. It reports nearest-rank wall
times for the remesher alone. Compare runs with the same CPU load and worker
count. The pass count requires a valid all-quad result, matching Euler
characteristic and loop count, ratio in [0.75, 1.33], coverage in [0.98, 1.03],
gap at most 0.15 and both minimum Jacobians above 0.2. Flags use unrounded
measurements. CORNERS, SKEWED and PAIRED are additional diagnostics. Each
row may have several flags. The original sweep retains its 0.97 coverage
threshold and output format.

## Semantics of each baseline

| Baseline | Output | Comparison class |
|---|---|---|
| QuadriFlow | direct quad mesh | direct quad remesher |
| lcqremesh | direct quad mesh | direct quad remesher (external process; GPL-licensed extraction code inside upstream, so it stays external and is never linked into libgeomlib) |
| libigl `copyleft/comiso` MIQ (v2.4) | direct quad mesh | direct quad remesher (GPL) |
| CGAL `isotropic_remeshing` / `surface_Delaunay_remeshing` | triangle mesh | triangle remesh, then geomlib pairing |
| Geogram `remesh_smooth` (CVT) | triangle mesh | triangle remesh, then geomlib pairing |
| geomlib | mixed quads/triangles or all-quad | direct pairing |

CGAL and Geogram are **not** open-source triangle-to-quad remeshers. To compare
their pipeline fairly, run the triangle remesher first, then use the resulting
OBJ as `--input` to `quad_compare --method geomlib`.

## License isolation

QuadriFlow is BSD-3-Clause/MIT-style. CGAL is GPLv3+ and libigl's MIQ/CoMISo
path is GPL; Geogram is BSD-3-Clause. The copyleft tools are never compiled into
`libgeomlib`, the WASM build, or installed targets. They are optional
submodules initialized on demand:

```sh
git submodule update --init third_party/cgal
git submodule update --init third_party/libigl
git submodule update --init third_party/geogram
git submodule update --init third_party/quadriflow
```

Build each baseline in its own tree and expose the resulting binary through
`EXTERNAL_RUNNERS`; no baseline source is read or copied into geomlib.

## Closed edge-loop metrics (lcqremesh baseline)

lcqremesh (<https://github.com/lighttransport/lcqremesh>) is measured like
the other external baselines: it runs as its own process and its OBJ output
is passed to `quad_compare --method metrics`, optionally with
`--label lcqremesh` and `--reference` for Hausdorff distance:

```sh
# Run lcqremesh separately (its own process) to produce lcq_mesh.obj, then:
quad_compare --method metrics --label lcqremesh \
             --input lcq_mesh.obj --reference mesh.obj
```

In addition to the previously reported statistics (`irregular_vertices` and
the all-vertex `valence_histogram` are unchanged), every report now appends
closed edge-loop metrics computed on the quad mesh:

| Metric | Meaning |
|---|---|
| `closed_loops` | number of closed straight-through edge loops |
| `loop_edges` | distinct edges belonging to a closed loop |
| `loop_edge_fraction` | `loop_edges / edge_count` (0 when there are no edges) |
| `loop_length_min` / `loop_length_mean` / `loop_length_max` | closed-loop length in edges (0 when there are no loops) |
| `loop_family_count` | number of loop families (0 when there are no loops) |
| `loop_family_sizes` | family sizes, JSON only, sorted descending |
| `loop_family_max` | largest family size |
| `loop_family_variety` | sum over families of `min(size, 5) + 0.1 * max(size - 5, 0)` |
| `interior_valence_histogram` | valence histogram over interior vertices only (JSON, 16 bins, last bin `>= 15`); the CSV instead carries `interior_valence_3`, `interior_valence_5`, and `interior_valence_ge6` |

Method: at each interior (non-boundary) valence-4 vertex, an entry edge
`<a, v>` continues to the unique other quad edge that shares no quad face
at `v` with the entry edge — for a quad corner, the diagonally opposite
edge — when that choice is mutual. Linking edges this way gives maximal
straight-through chains; a chain that is a cycle and touches no boundary
vertex is a closed loop (boundary chains are not counted). Purely
triangular meshes have no quad edges, so they report `closed_loops = 0`.

Loop families group parallel loops: two loops are linked when every vertex
of each loop is within graph distance 3 edges (BFS rings in the mesh graph)
of the other loop, and families are the connected components of that
relation. Singletons count as families of size 1.

Existing JSON fields and CSV columns keep their names and order; the fields
above are appended (JSON: before the unchanged trailing
`valence_histogram`; CSV: after `hausdorff_upper`).

## External scan and CAD survey

Build `quad_sweep` as above. For a single trusted triangulated OFF mesh,
run `quad_sweep --off-stdin < input.off`. This runs the field method with
P5 enabled. Open meshes use the holdout thresholds. Closed meshes check
validation, closure, Euler characteristic, all-quad output, size and both
Jacobian minima. These checks do not measure surface distance on closed
inputs.

The Python standard-library driver reads the PLY ZIP from
[The Open Aurignacian Project, Volume 1, Fumane Cave](https://zenodo.org/records/6362150)
by Armando Falcucci and Marco Peresani, licensed under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
Keep the archive outside Git. The driver checks the publisher's MD5 for
this specific archive and reads members without extracting paths.
It retains triangle winding and vertex indices up to compact renumbering.
Each patch starts at triangle floor(F/2) and grows breadth first across
shared edges. The artificial boundary need not form a simple loop.

For CAD, point the same script at a directory of trusted triangle STL
parts. The recorded sample uses the twelve smallest STL files by byte size
in [Prusa MK3 printed parts](https://github.com/prusa3d/Original-Prusa-i3/tree/902885a41340eea19c19c10d36dfc4af8e209d47/Printed-Parts/stl).
The driver welds identical STL positions and tests each complete part.

```sh
tool=tools/quad_compare/build/quad_sweep
scan=tools/quad_compare/scan_sweep.py
zip=../geomlib-scans/Fumane_Blades_Bladelets_ply.zip
python3 "$scan" "$tool" "$zip" --faces 128 > patches.tsv
python3 "$scan" "$tool" "$zip" --whole-max 12000 --timeout 120 > whole.tsv
python3 "$scan" "$tool" ../geomlib-scans/cad --timeout 120 > cad.tsv
```

Columns give the zero-based index, member name, original triangle count
and sweep output. The output field `tri` counts the triangles actually
remeshed. Use `--part I --parts N` to select indices congruent to I modulo
N. Timeouts apply to each remesher process and are reported as TIMEOUT.
Check ERROR and FAILED rows before interpreting the quality flags.

### Sampled surface distance

Pass `--distance` to `scan_sweep.py` or run
`quad_sweep --off-stdin --distance < mesh.off`. Successful meshes get
`in_max` and `in_mean` for input samples measured against the output
surface, and `out_max` and `out_mean` for the reverse direction.
Samples are every vertex and triangle centroid with equal weights.
Split quads along vertices 0 and 2. Distances use the mean input edge
length as the unit. These finite samples can miss the true maximum.

For adjacent input triangles whose normals differ by at least 45°,
`crease_max` and `crease_mean` measure the two endpoints and midpoint
of each shared edge against the output surface. Shared endpoints count
once per incident crease. This measures proximity, not the output fold
angle. Missing crease fields indicate no such edges. A failed sample
query produces `DISTANCE_ERROR`.

On Linux, `rss_kib` records the process peak resident memory in KiB
before distance measurement. The `time` field covers just the remesher.
The subprocess timeout includes measurement. Compare runs on the same
machine with similar load and report timeouts separately.

The expanded sample uses Fumane indices 0, 244 and 488 at each patch
size, whole scans 39, 57 and 93, and the next six Prusa parts by byte
size (ranks 13–18, same revision as above). Keep those STLs and the
upstream license in a separate folder. For example, using the shell
variables in the previous section, run the following from the repo root.

```sh
for faces in 512 1024 2048 4096 8192; do
    python3 "$scan" "$tool" "$zip" --distance --timeout 120 \
        --faces "$faces" --part 0 --parts 244
done
for index in 39 57 93; do
    python3 "$scan" "$tool" "$zip" --distance --timeout 120 \
        --whole-max 12000 --part "$index" --parts 732
done
python3 "$scan" "$tool" ../geomlib-scans/cad-extra --distance --timeout 120
```

### Intact million-triangle CPU benchmark

Use an optimized native build and the pinned Fumane archive above. Extract
member 12 once into a local scratch directory. The checksum and vertex count
matter because the density target is computed from the full input.

```sh
cmake -S tools/quad_compare -B tools/quad_compare/build -DCMAKE_BUILD_TYPE=Release \
  -DGEOMLIB_STRICT_C11=ON -DGEOMLIB_WITH_LIGHTRT=OFF -DGEOMLIB_WITH_TINYVDB=OFF
cmake --build tools/quad_compare/build --target quad_sweep -j4
export OFF="$(mktemp --suffix=.off)"
python3 -B - <<'PY'
from argparse import Namespace
from pathlib import Path
import os, sys
sys.path.insert(0, "tools/quad_compare")
from scan_sweep import cases
args = Namespace(source=Path("../geomlib-scans/Fumane_Blades_Bladelets_ply.zip"),
                 part=12, parts=732, whole_max=1035026)
index, _, (count, data) = next(cases(args))
assert index == 12 and count == 1035026 and data.startswith(b"OFF\n517515 1035026 0\n")
Path(os.environ["OFF"]).write_bytes(data)
PY
tool=tools/quad_compare/build/quad_sweep
(ulimit -v 2097152 && python3 tools/quad_compare/bench_million.py "$tool" "$OFF")
```

The Linux harness uses GNU time for peak resident memory and a monotonic
clock around the full CLI invocation. It runs five sequential processes,
including OFF parsing, proxy generation, the solve, projection and final
validation. A sixth process checks the same hash and measures bidirectional
and crease distances. The harness rejects recovery to the direct solver,
checks density and shape, and reports both targets. Run on an idle machine
with four CPU threads for comparable timings.

The default harness checks that automatic selection actually chose the
one-eighth proxy. Run the CLI directly to compare automatic selection
and the full-resolution reference on any OFF scene.

```sh
FQ_PROFILE=1 FQ_PROXY=auto "$tool" --off-stdin --distance < "$OFF"
FQ_PROFILE=1 FQ_PROXY=0 "$tool" --off-stdin --distance < "$OFF"
```

With `FQ_PROXY` unset or set to `auto`, the field solver decides separately
for each closed genus-zero component. A scene can include open sheets,
disconnected shells and parts with handles. All use the requested edge
length or the mean input edge length across the scene.

- Automatic selection requires projection, smoothing, feature preservation
  with a threshold in (0, 45] degrees, the default memory policy and the
  direct field solver without MIQ.
- The requested count Q must be at least 131,072 and between 0.25 and 0.5
  times the component's triangle count. During the directed link check,
  measure the mean squared difference of adjacent unit face normals. The
  limit is `2 * (1 - cos(5.5 degrees)) * min(1, Q / 262144)`.
- `solve=skip` means the expensive proxy solve was avoided. `solve=proxy`
  starts it. A subsequent `fallback=1` discards that candidate and runs the
  original solver. Allocation failure returns a memory error.

Use `FQ_PROXY=4`, `8` or `16` to try a specific divisor on eligible shells
of at least 65,536 triangles without the automatic density and roughness
screen. Only an explicit divisor enables `FQ_PROXY_LEVELS=1` or `2` for a
coarser grid followed by conforming quad subdivision. The benchmark accepts
`--divisor` and `--levels` for these experiments. All candidates still
undergo topology, shape, density and surface checks.

During ridge fitting the proxy balances the distance of output triangle
centroids from the input against the distance of poorly covered input
vertices from their nearby output faces. Each face keeps at most one
target, the farthest vertex assigned to it in input order. The fit uses
six decreasing step sizes and projects each trial onto the input.

After fitting, the solver checks output triangle centroids against the
input and rebuilds the spatial hash for the reverse check. It looks for
a point close enough to each input vertex and triangle centroid, plus
the endpoints and midpoints of protected creases. A missed candidate
can cause a conservative rejection.
The separate `--distance` run builds both surface indices to measure the
maxima and means. These limits apply to samples and give no guarantee for
the entire continuous surface.

Acceptance requires 392,544 quads within 0.5%, no triangles or boundary,
an oriented manifold with Euler characteristic two and eight irregular
vertices, minimum and mean scaled Jacobians of at least 0.470 and 0.820,
minimum corner Jacobian of at least 0.8 and mean angle deviation at most
0.3 degrees. Maximum distances in requested edge lengths must be at most
1.10 from input to output, 0.85 in reverse and 1.00 for creases. Both
targets use the median wall time and the largest of the five process
peaks. The stretch limits are 35 seconds and 400 MiB. The research limits
are 20 seconds and 256 MiB.

### Checks for difficult direct solves

Use `--off-stdin --distance` for these comparisons. Keep the original
triangle order and use `FQ_PROFILE=1` to distinguish a proxy from a
full-resolution solve. Set `FQ_DEBUG=1` to inspect the cone counts.

- On a well-resolved genus-one surface, an extracted grid covering less
  than half the source area triggers a retry with seven positive and
  seven negative cones. A small periodic grid can lose area to chords.
  The retry needs a target of at least 112 quads.
- Large closed field results with moderate corner distortion can receive
  additional ridge fitting. This uses the ordinary direct quality checks.
  Report the six sampled distances independently. Passing direct validation
  does not imply the stronger shape guarantees required of a proxy.
- For large sheets with multiple holes, a boundary-preserving pairing
  trial precedes the lattice search. Check the loop count, retained corners,
  boundary gap, area coverage, Euler characteristic, density and shape.
- For overlapping STL triangles, report both the raw topology and the
  topology after removing redundant coincident faces. An unmatched extra
  copy can change the Euler characteristic of the raw triangle soup.
  Keep size and Jacobian warnings visible even if the mesh validates.
