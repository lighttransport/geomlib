# LCQRemesh contract: reference, compare harness, and C11 port status

Upstream: <https://github.com/lighttransport/lcqremesh> (Apache-2.0, fork of
`3dlg-hcvc/lcqremesh`), pinned as the `third_party/lcqremesh` git submodule.
Nested pins inside it: AutoRemesher `3cb2012` (MIT), libQEx `517dcaa` (**GPL-3**),
OpenMesh `db8c060`, CrossLift `1fd53ca`.

License isolation (same rule as CGAL/libigl in `tools/quad_compare`): upstream
runs **only as an external reference process**. No lcqremesh/AutoRemesher/libQEx/
CrossLift code is compiled into `libgeomlib`; the geomlib side is a clean-room
C11 implementation of the published algorithm on existing geomlib modules.
Upstream fixes for this machine (build, ROCm) belong on fork branches of
`lighttransport/lcqremesh` (and a CrossLift fork if needed), pinned from geomlib;
nothing is pushed without the AGENTS.md pre-push audit and explicit approval.

## Pipeline stages and geomlib mapping

| Upstream stage | geomlib home | Status |
|---|---|---|
| Mesh cleanup (dedup faces/flaps, drop crowding faces, orient, split bowties) | `geomlib_mesh`/`healing` helpers | not started |
| Field I/O (`.npz` direction+confidence, `.rosy`, Directional `.rawfield`) | C API takes arrays; `.rosy` read/write landed in `geomlib_lcqremesh` (count, `4`, per-face direction; normalized on read, confidence 1/0); `.npz` stays in the Python converter | `.rosy` done |
| Curvature blend, boundary alignment + collars, singularity dipole cancel/move | `geomlib_lcqremesh` face-field repair (shared power solve) | boundary alignment, curvature blend, collars, rim clearance and dipole cancellation landed (below); protrusion collars and generic singularity moves not started |
| Seamless cut + continuous map, conformal grid density | `geomlib_parameterization`, `geomlib_atlas`, `fq_*` in `geomlib_quadfield*.c` | existing (gated hard-seam path P3) |
| Loop tracing + families | `geomlib_lcqremesh` (new) | landed (below) |
| Loop-constrained MIQ parameterization (`ring_parameterizer`) | extend hard-seam path with per-ring transverse-period = 0 constraints | not started |
| Quad extraction (libQEx, GPL) | QEx-style tracing in `geomlib_quadfield_pullback.c` (gated P5) | existing, gated/blocked |
| Coverage refinement, relax/untangle, mirror symmetry | `geomlib_quadremesh` relax/untangle + `geomlib_symmetry` | partial reuse |

## Landed C11 piece (`geomlib_lcqremesh`)

- `geomlib_face_field`: per-face direction + confidence container (upstream
  carries the field per face; geomlib only had per-vertex fields).
  `geomlib_face_field_from_vertex_field` sign-aligns corner axes to corner 0,
  projects into the face plane, normalizes; confidence is the coherence
  `|sum aligned dirs| / usable corners` in [0,1] (documented limitation: axes
  must be consistent mod sign, i.e. combed, not merely mod 90 degrees).
- `geomlib_face_field_smooth`: Jacobi edge-neighbour smoothing — neighbour
  directions projected into the face plane (first-order transport),
  sign-aligned to the face's own axis, confidence-weighted average; zero
  directions adopt neighbours. Test: a 0.8 rad single-face spike is pulled
  back to 0.0695 rad in 10 sweeps.
- `geomlib_quadmesh_trace_closed_loops`: straight-through chains at interior
  valence-4 vertices with a single manifold fan; boundary/irregular/non-manifold
  vertices break chains; only closed chains returned.
- `geomlib_quad_loop_families` (reach in opposite-edge crossings) and the
  variety score `sum(min(size,5) + 0.1*max(size-5,0))`, size = loops per family.

Verified (`tests/test_lcqremesh.cpp`, strict `gcc -std=c11 -pedantic -Werror`):

- open tube R=6,N=8: loops=4 (R-2 interior rings), 1 family, variety=4.0;
- wrapped tube (torus topology): loops=14, fraction=1.0, families=2 sizes [6,8];
- remeshed sphere (96Q/32T): loops=7, fraction=0.467 — matches the harness below;
- face field from the sphere orientation field: 224 faces, unit + tangential.

Not in this piece: field repair/collars, loop-constrained MIQ solve, extraction
changes, a top-level `geomlib_lcq_remesh` entry point. Do not claim parity yet.

Regression check after landing this piece (+ `.rosy` I/O): full ctest in a
fresh build dir — 226/226 passed (225 pre-existing + `test_lcqremesh`).

### Field repair stage (landed)

Shared power-solve infrastructure in `geomlib_lcqremesh.c`: per-face frames,
half-edge table with connection angles kappa (shortest-arc frame transport),
and the complex system `min sum_edges |z_f - e^{4ik}z_g|^2 + sum w_f|z_f -
target_f|^2` assembled as a real 2F SPD system solved by the sparse Jacobi
PCG (tolerance 1e-8; 1e-10 stalls on closed meshes — normal-equation
conditioning). Back-conversion picks the pi/2 branch nearest a per-face
reference (geomlib fields are line representatives mod pi, unlike upstream's
4-RoSy theta).

- `geomlib_face_field_align_boundary`: rim faces held to rim-edge direction
  (weight 1e4), near band (Euclidean centroid distance < near_steps*h via
  k-d tree) weight 0.01, far faces weight 10 toward current direction.
  Open-cylinder test: rim faces circumferential (min |dot| 0.998), far faces
  stay axial (1.000), closed mesh unchanged.
- `geomlib_face_field_curvature`: dihedral tensor `sum |e| beta_e e e^T` per
  vertex (summed per face), largest-|eigenvalue| principal direction,
  certainty = relative eigenvalue gap, weights certainty^2, rim held,
  5 renormalized power iterations. Cylinder: mean |axial component| 1.000
  (the tensor's dominant eigenvector is axial on a cylinder), median
  certainty 1.000.
- `geomlib_face_field_blend_curvature`: hard switch on faces at/below the
  `share` confidence quantile (untaken faces bitwise unchanged), upstream
  semantics. Test: low-confidence band switches circumferential→axial,
  taken count exact, `share=0` no-op, missing confidence rejected.

### Collar stage (landed)

`geomlib_lcq_collar_build` (rings round openings) and
`geomlib_face_field_align_boundary_collars`:

- Per collar source (a rim loop, e.g. from `geomlib_extract_boundary_loops`,
  plus its ring count `levels` = LCQ collar size k), the heat distance is
  solved with `geomlib_compute_geodesic_heat` at time
  `collar_smoothing * mean_edge^2`. Per face:
  `level = mean(d) / (levels * reach)` with `reach` the mean local edge
  length (or a caller-supplied per-vertex length); the face joins the
  nearest source by level.
- `band` = level < 1 and |grad d| > 0.5 (the face gradient is the standard
  per-triangle gradient of a vertex field); `margin` = 1 <= level < 1+3/levels.
  The ring-following target direction is `n x grad d` in the face frame.
- In the shared power solve: rim held (1e4), band weight 100 to the ring
  direction, margin 0.01, near band (Euclidean) 0.01, far 10. The pi/2
  branch reference is rim direction > ring direction > current direction.
- Open-cylinder test (levels 1, two rims): band 64 faces hugging both rims,
  margin 96, band faces turn circumferential with min |dot| 0.998; a NULL
  collar reproduces `geomlib_face_field_align_boundary` bitwise; invalid
  arguments rejected.

Design notes for the rest of the repair chain (`docs` internal): the
remaining stages (dipole cancellation, rim clearance, protrusion collars)
need a per-face matching/index layer (`matching[h] = round((theta_f - theta_g
- kappa)/ (pi/2))`, vertex index, `move_index` along shortest paths,
`_prescribe` refit) that geomlib does not have yet for face fields. Rim
clearance is the simpler consumer and should precede dipole cancellation.

### Per-face matching and index (landed)

`geomlib_lcq_field_matching` computes the integer quarter-turn matching per
interior half-edge (`round((theta_f - theta_g - kappa)/ (pi/2))`, decided once
per edge and mirrored, boundary zero) and the per-vertex index
(`round((sum residuals + angle defect)/(pi/2))`, boundary vertices forced 0).
Verified: sphere index sum 8 = 4*chi, torus 0, open-cylinder rim vertices 0,
matching exactly antisymmetric across every edge. This is the layer rim
clearance and dipole cancellation need (both landed below).

`geomlib_lcq_field_index` recomputes the index for an edited matching, and
`geomlib_lcq_move_index` routes index surplus along shortest interior-edge
paths (Dijkstra by 3D length), stepping `matching[h] += q` / `matching[twin]
-= q` and reporting one `geomlib_lcq_index_move` (from, to, quarters, edges)
per transfer. It rejects (before modifying anything) a nonzero delta sum or
an unbalanced component. Verified on the sphere: a 3-edge transfer moves one
quarter turn from vertex 41 (index 1 to 0) to vertex 0 (0 to 1), only those
two indices change, the total stays 8, and the matching changes by exactly
2*edges.

### Rim clearance (landed)

`geomlib_lcq_clear_rims(mesh, field, h, clearance, target, candidates,
moved_out, failed_out)` is the third repair consumer, after the algorithm of
upstream `field/repair.py clear_rims` / `move_singularity` and
`field/singularities.py move_index`:

- Distance from every vertex to the nearest rim vertex (the mesh boundary,
  via `geomlib_kdtree_*`) divided by `h`.
- Band = interior vertices with `target <= distance < target + 0.5`
  (upstream defaults clearance 1.0, target 1.5, candidates 6).
- For each singular vertex (`index != 0`, interior, `distance < clearance`),
  snapshot-ordered as upstream: try the `candidates` nearest free band
  vertices. For a target, the cone's whole index charge is routed there with
  `geomlib_lcq_move_index` (upstream matching-edit convention: `delta` is the
  index in excess, so a vertex's index changes by `-delta`; the field is not
  edited by the routing alone). Angles are then refitted by one sparse solve
  with the matching held: `min sum_edges (theta_f - theta_g - kappa - pi/2 m)^2
  + sum_f w_f (theta_f - theta0_f)^2`, free faces (w=0.001) within
  `3h + 0.5|cone-target|` of the segment, others held (w=10). The move is
  accepted only when the index recomputed from the refitted field equals the
  intended index set exactly; otherwise the field and matching are untouched
  and the next candidate is tried.
- Closed mesh: no rim, no-op success. The field changes only through accepted
  moves.

Verified (`tests/test_lcqremesh.cpp`): closed sphere (16x8) -> success,
moved=failed=0, field bitwise unchanged. Open cylinder 16x6, injected cone by
replacing the faces round boundary vertex 0 with the in-plane radial direction
(index +1/-1 at two ring-1 vertices): with h=0.5, clearance 1.0, target 1.5,
candidates 6 -> near-rim singulars 2, moved 2, failed 0; afterwards no
singularity within clearance, at least one singularity in the band, all
boundary vertices index 0, index sum preserved (0). Same field with h=1.0 (band
empty, nearest-rim distance max 0.8 h): moved 0, failed 2, field bitwise
unchanged. NULL mesh/field, h<=0 and candidates<1 are rejected.

Still not landed: plates/symmetry-held faces, protrusion collars, generic
singularity moves, and the loop-constrained MIQ parameterization itself.

### Dipole cancellation (landed)

`geomlib_lcq_cancel_dipoles(mesh, field, h, max_units, pairs_out,
failed_out)` follows upstream `field/repair.py cancel_dipoles` /
`_prescribe` on top of the matching layer:

- Singular vertices (`index != 0`) are paired (+ with -) when
  `|Va - Vb| / (0.5 * (local[a] + local[b])) < max_units` (LCQ default 2.0).
  `local[v]` is the mean incident edge length, rescaled so the mesh-wide mean
  is `h` when `h > 0`; `h == 0` keeps the raw mean lengths. The pairing is
  brute force over the singular set (small by construction), sorted closest
  first, and greedy with multiplicity: a vertex takes part up to `|index|`
  times.
- For each chosen pair `(a, b)` one quarter turn moves from `b` to `a` with
  `geomlib_lcq_move_index` (`delta = index - wanted`, i.e. `delta[a] = +1`,
  `delta[b] = -1`; a vertex's index changes by `-delta`).
- Angles are refitted by one sparse solve with the new matching held: free
  faces (`w=0.001`) within `4 * 0.5 * (local[a] + local[b]) + 0.5 |a-b|` of the
  `a-b` segment, others held (`w=10`) to their current field. The pair is
  kept only when the index recomputed from the refitted field equals the
  intended set exactly (`a` loses one, `b` gains one); otherwise matching and
  field are restored and the pair counts as failed.

Verified (`tests/test_lcqremesh.cpp`): sphere 16x8 from the orientation
field -> 8 singulars, sum 8, pairs 0, failed 0, unchanged (the smooth field
has no dipole). Open cylinder 16x6 with a radial cone field at vertex 0 ->
2 singulars (+1/-1) become 0 after one accepted pair; at vertex 34 -> 4
singulars become 0 after two accepted pairs; index sum 0 preserved and every
boundary vertex stays 0. `max_units = 0` is a no-op success; NULL
mesh/field, negative `h`/`max_units` and NaN `h` are rejected.

## Compare/verify harness (`tools/quad_compare`)

`quad_compare --method metrics` now reports, in addition to the existing
quality columns: `closed_loops`, `loop_edges`, `loop_edge_fraction`,
`loop_length_{min,mean,max}`, `loop_family_count`, `loop_family_sizes`,
`loop_family_max`, `loop_family_variety`, `interior_valence_histogram`
(JSON; CSV appends the scalars plus `interior_valence_3/5/ge6`).

Verified fixtures:

- open cylinder grid 16x8: `closed_loops=7`, fraction 0.411765, families [7],
  variety 5.2 (= 5 + 0.1*2);
- torus grid 16x8: `closed_loops=24`, fraction 1.0, families [16,8], variety 11.4;
- plane grid / triangular cylinder: 0 closed loops, no crash;
- geomlib sphere output (96Q/32T): `closed_loops=7`, fraction 0.466667 —
  agrees with `geomlib_quadmesh_trace_closed_loops` on the same mesh.

External-runner usage mirrors QuadriFlow:

```sh
EXTERNAL_RUNNERS=$'lcqremesh|<venv>/bin/lcqremesh {in} --field autoremesher -o {out}.d --quads 2000 && cp {out}.d/quads.obj {out}' \
  tools/quad_compare/run_quad_compare.sh fixtures/sphere.obj
```

(upstream writes a directory `{out}.d/` containing `quads.obj` + `report.json`;
the runner copies `quads.obj` to the `{out}` path the harness measures. The
venv is the `uv` env from the reference-build section below.)

## Upstream reference on this machine

Status: **reference builds and runs clean** (2026-12-16, scratch clone of the
same pinned SHA `b6c6763`, and repeated from the geomlib submodule itself:
drivers built in `third_party/lcqremesh/cpp/build`, torus `--quads 1000` →
920 quads, 66 closed loops, valid — harness agrees exactly):

- System: cmake 4.2.3, gcc 15.2, TBB dev, zlib dev, SuiteSparse/CHOLMOD 7.12
  dev, Eigen3 — all present, no apt needed.
- Python env without conda: `uv venv --python 3.12`, then numpy/scipy/numba/
  pyyaml/trimesh/rtree/potpourri3d/threadpoolctl + `scikit-sparse` (0.5.1,
  builds from source against system SuiteSparse in ~5.5 min; no wheel used).
  `setuptools` editable install of the repo with `--no-deps`.
- C++ drivers: `JOBS=16 bash cpp/build.sh` exits 0 with **zero source fixes**
  (only pre-existing libQEx warnings). The one fetch fix a fork needs:
  RWTH GitLab git clone of OpenMesh stalls — use the archive tarball
  `https://gitlab.vci.rwth-aachen.de:9000/OpenMesh/OpenMesh/-/archive/db8c0608.../OpenMesh-db8c0608....tar.gz`
  (pinned commit, `--strip-components=1`). A longer-timeout git clone also
  eventually succeeded for the geomlib submodule.
- Golden runs (all exit 0; inputs from trimesh):

| run | quads | closed loops (upstream) | loop fraction | families | variety | irregular | time |
|---|---|---|---|---|---|---|---|
| icosphere 5120F, `--field autoremesher`, 2000q | 2060 | 28 | 0.544 | [6,6,5,2,2,2,1,1,1,1,1] | 26.2 | 20 | 25.8s |
| torus 2048F, `--field autoremesher`, 2000q | 1904 | 96 | 1.000 | [68,28] | 18.6 | 0 | 5.1s |
| icosphere, synthetic npz field, `--no-symmetry` | 2036 | 55 | 0.787 | [41,3,3,2,2,2,2] | 22.6 | 14 | 7.7s |

- **Harness cross-check**: `quad_compare --method metrics` on each golden
  `quads.obj` reproduces upstream `report.json` loop numbers *exactly*
  (closed loops, loop-edge fraction, family sizes, variety, irregular count
  on all three runs). This validates the harness semantics, not geomlib parity:
  geomlib does not yet emit LCQ-style loop-constrained output.
- Golden artifacts live in scratch (`lcq-goldens/`): per-run
  `quads.obj`/`report.json`/`field.npz`/`config.yaml`, driver log + sha256,
  `ENV.txt` freeze, empty `scratch.diff`.
- Caveats: `/mnt/nvme02` was 100% full during the build (scratch lived under
  `/tmp/opencode` via symlinks); `--render`, boundary/opening meshes, the
  CrossLift path, and `data/prepare.py` are untested.

### Current geomlib on the same fixtures (pairing path, for scale)

`quad_compare --method geomlib` (default pairing params) measured with the
same harness — note this is *not* the LCQ port, it is today's geomlib:

| fixture | quads | closed loops | families | variety | irregular | mean SJ (harness) |
|---|---|---|---|---|---|---|
| icosphere 5120F | 2560 (all-quad) | 26 | [4,3,3,3,3,2,2,2,2,2] | 26.0 | **119** | 0.598 |
| torus 2048F | (pairing default) | 64 | — | 15.4 | 0 | — |

vs LCQRemesh reference above: similar loop variety on the sphere but 20
irregular vertices (vs geomlib's 119) and higher mean scaled Jacobian
(upstream's SJ definition differs from the harness's — on the LCQ golden the
harness reports 0.774 where upstream reports 0.989, so compare SJ only within
one tool). The gap the port must close is irregular-vertex control via the
loop-constrained integer-grid parameterization, not loop count alone.

CrossLift GPU path: only CrossLift uses the GPU; the core remesher is
CPU-only upstream and needs no HIP work. Inventory of the pinned CrossLift
(`1fd53ca`, inspected in scratch):

- **torch**: device selection is `torch.device("cuda" if torch.cuda.is_available() else "cpu")`
  throughout (`pipeline.py`, `rendering/base.py`, `guidance/base.py`,
  `quad_extraction/{curl,trimesh}.py`, `rendering/utils.py`). ROCm torch
  presents HIP as CUDA, so these sites need no code change *if* the wheel
  carries `gfx1201` kernels. A dry-run resolve against
  `https://download.pytorch.org/whl/rocm7.1` succeeds:
  `torch==2.13.0+rocm7.1` for CPython 3.12. Definitive `gfx1201` matmul
  test: install in a `/tmp` venv (both `/` and `/mnt/nvme02` are 100% full)
  and run — result recorded below.
- **nvdiffrast**: confined to `rendering/nvdr.py` behind the `Renderer`
  registry in `rendering/base.py` (lazy backend import). The backend already
  supports `RasterizeGLContext` (`opengl=True`) as an alternative to
  `RasterizeCudaContext` — on this AMD machine the GL/EGL path is the first
  thing to try before any hipify of nvdiffrast's CUDA extension.
- **cupy**: sparse solves only, but on more paths than first appeared —
  `fields/solve.py` (`mixed_linear_solve`, default field path; note it feeds
  cupy from torch tensors via shared memory, which breaks on ROCm even with
  cupy-rocm), `quad_extraction/curl.py` (CG curl projection), and
  `quad_extraction/polyvector.py` (lsmr/cg, opt-in). All are `scipy.sparse`
  API-identical; the swap moves tensors to CPU numpy at the boundary
  (polyvector already has a CPU-scipy precedent). Meshes are ≤21k faces, so
  CPU solves are expected to be fine.
- **Guidance**: Flux (local diffusers) is optional; Gemini needs an API key +
  network. The spike uses CrossLift's shipped pre-rendered guidance images
  (`data/images/{angel,bunny,lego}_guidance_images`), so neither is required.
- Fork fix list (destined for `lighttransport/lcqremesh` + a CrossLift fork,
  not pushed without audit/approval): pyproject torch index cu121 → rocm7.1
  with pinned pair (torch 2.11.0 ↔ torchvision 0.26.0; 2.13 needs tv 0.28),
  python pinned 3.11/3.12; drop `cupy-cuda12x` + nvdiffrast deps; new CPU
  barycentric rasterizer backend (`cpurast`) implementing
  `render()`/`rasterize()` (face-id coverage is the pipeline-critical output;
  AA/texture/wireframe dropped), selected via config/env in `pipeline.py`
  (currently hardcodes `Renderer.create("nvdr")`); cupy→scipy swaps per
  above; `install.sh` nvcc check → hipcc/rocminfo check. No C++ driver
  changes (CPU-only). Hipifying nvdiffrast itself is a NO-GO in this timebox
  (est. 1–3 weeks, uncertain); full ROCm CrossLift validation est. 3–5 days
  beyond this spike.
- **Gate #1 (load-bearing): PASSED 2026-12-16.** The rocm7.1 torch wheel is
  5.4 GiB; two installs failed on environment (timeout; then ENOSPC
  extracting into `~/.cache/uv` on the full `/` disk). With
  `UV_CACHE_DIR` on tmpfs, `torch==2.11.0+rocm7.1` installed and verified on
  this machine: `torch.cuda.is_available() == True`,
  `get_arch_list()` includes **`gfx1201`**, device reports
  `AMD Radeon RX 9070 XT`, and a 512×512 CUDA matmul runs correctly. Disk
  space (both `/` and `/mnt/nvme02` at 100%) remains the practical constraint
  for any ROCm venv work — budget ≥6 GiB on tmpfs scratch.
- Full CrossLift pipeline run on ROCm is **not** done: it needs the CPU
  rasterizer backend + cupy→scipy swaps above (est. 3–5 days validated, per
  the spike). What this spike establishes: the torch/HIP foundation works on
  `gfx1201`, every CUDA touchpoint is inventoried, and the remaining work is
  bounded Python replacement — no hipification of nvdiffrast.
