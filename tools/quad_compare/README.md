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
