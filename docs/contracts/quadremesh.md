# Contract: quad remeshing

**Status:** implemented (Wave 3; robust matching and all-quad output added).

## Sources (papers and documentation only)

- Botsch, Kobbelt, Pauly, Alliez, Levy, "Polygon Mesh Processing", AK Peters
  2010, chapter on remeshing (indirect triangle-to-quad conversion).
- Remacle, Lambrechts, Seny, Marchandise, Johnen, "Blossom-Quad: A
  non-uniform quadrilateral mesh generator using a minimum-cost perfect
  matching algorithm", IJNME 2012 (triangle pairing as a matching problem).
- Huang, Zhou, Niessner, Shewchuk, Guibas, "QuadriFlow: A Scalable and Robust
  Method for Quadrangulation", SGP 2018 (target semantics and failure modes).
- Bommes, Zimmer, Kobbelt, "Mixed-Integer Quadrangulation", SIGGRAPH 2009
  (reference for the later field-aligned phase only).

CGAL, libigl, Geogram and QuadriFlow are **comparison-only black boxes** under
`third_party/`. Their source is never read or copied into the core library;
they are not linked into `libgeomlib`, the WASM build, or installed targets.
`tools/quad_compare/` invokes them as external executables and compares the
resulting meshes numerically.

## Approach

1. **Pre-remesh (optional).** When `target_edge_length > 0`, split long edges,
   collapse short edges (boundary-preserving) and run quality flips.
2. **Topology cleanup.** Remove duplicate faces, orient consistently, drop
   isolated vertices, then build the unique undirected edge set. Edges with
   more than two incident faces are excluded from pairing.
3. **Candidate scoring.** For each interior edge shared by two triangles,
   evaluate the merged quad:
   - dihedral angle between the two triangle normals,
   - all four interior angles against `min_quad_angle`/`max_quad_angle`,
   - minimum corner sine (scaled Jacobian proxy),
   - best-fit-plane planarity normalized by the mean edge length,
   - aspect ratio.
   Pairs over `max_dihedral`, outside the angle bounds, or across a sharp
   feature (`preserve_features`, `feature_angle`) are rejected. Accepted pairs
   receive a scalar cost and are sorted.
4. **Matching.** Greedy cost-ordered pairing, then augmenting paths on the
   triangle dual graph (BFS). The BFS is exact for bipartite dual graphs, which
   covers regular quad meshes, but it does not contract odd blossoms; the
   result is therefore *maximum-cardinality in practice*, not a proof of
   global optimality. A bounded 2-opt pass then swaps pairs when the total
   geometric cost decreases without changing cardinality. Meshes above
   `max_matching_triangles` use greedy + 2-opt only.
5. **Emission.** Matched pairs become quads in the orientation of the first
   triangle; unpaired triangles are kept. Mixed mode satisfies
   `2Q + T = T_input`.
6. **Relaxation.** Optional tangential Laplacian smoothing followed by
   best-fit-plane projection of quad corners. Boundary vertices and vertices
   incident to sharp feature edges are locked. Every moved vertex is projected
   back onto the input surface with the BVH/lightrt closest-point query when
   `project_to_surface` is set.
7. **All-quad mode (optional).** A conforming linear Catmull-Clark split gives
   every edge a midpoint and every `n`-gon `n` quads: `4Q + 3T` quads, no
   triangles. Original vertex positions are unchanged before optional surface
   projection. This raises the face count; it does not remove the mixed output
   from the pipeline.
8. **Local subdivision (optional).** Conforming red-green refinement of the
   mixed mesh. Triangles become 3 quads each; every edge shared with a triangle
   gets a midpoint. A quad with `k` midpoint-bearing edges is kept for `k = 0`,
   split into two quads for `k = 2`, refined into a triangle + quad for `k = 1`
   and two quads + triangle for `k = 3`, and split into four quads around a
   centre vertex for `k = 4`. No midpoint is introduced on an edge that does
   not already have one, so no T-junctions are created and the refinement stays
   local. Produces fewer faces than linear subdivision (e.g. 224 vs 480 for a
   sphere with 96 quads and 32 triangles).

## Invariants

- Output indices are in range and each face has distinct vertices.
- Mixed mode conserves input triangles: `2Q + T = T_input`.
- Pairing never merges across a boundary or non-manifold edge.
- `geomlib_quadmesh_validate` requires an edge-manifold, consistently oriented
  mesh with non-degenerate faces.
- `geomlib_quadmesh_stats` reports `V - E + F`, boundary/non-manifold edges,
  all-quad ratio, scaled-jacobian proxy, angle extrema/deviation, planarity,
  aspect ratio, irregular interior vertices and a valence histogram.
- Remeshing is deterministic for a fixed input and parameter set.

## API / constraints

```c
geomlib_quadremesh_params geomlib_quadremesh_params_default(void);
int geomlib_remesh_to_quads(const geomlib_trimesh *input,
                            const geomlib_quadremesh_params *params,
                            geomlib_quadmesh *output);
int geomlib_quadmesh_compute_stats(const geomlib_quadmesh *m,
                                   geomlib_quadmesh_stats *stats);
int geomlib_quadmesh_validate(const geomlib_quadmesh *m,
                              geomlib_quadmesh_stats *stats);
int geomlib_quadmesh_to_trimesh(const geomlib_quadmesh *m,
                                geomlib_trimesh *out);
int geomlib_quadmesh_linear_subdivide(const geomlib_quadmesh *in,
                                      geomlib_quadmesh *out);
int geomlib_quadmesh_local_subdivide(const geomlib_quadmesh *in,
                                     geomlib_quadmesh *out);
```

Defaults: maximum-cardinality matching, mixed output, feature and boundary
preservation, 3 smoothing iterations, 2 planarization iterations, surface
projection, no pre-remesh. `params == NULL` uses the defaults. C11, wasm32
safe, no external dependencies.

`params->max_memory_bytes` is a hard cap on the remeshing working set
(0 = 10 GiB; 32-bit targets are capped at `SIZE_MAX`). It is checked against a
conservative per-triangle bound before any allocation and the call returns
`GEOMLIB_MESH_ERROR_MEMORY` when the input cannot fit.

## Performance and memory

Measured on subdivided sphere fixtures with a minimal driver (load + remesh
only, mixed output, `build-nobe`):

| Triangles | Time | Peak RSS | Input bytes | RSS / input |
|---|---|---|---|---|
| 3,584 | 0.02 s | 5.2 MB | 65 KB | process baseline |
| 14,336 | 0.11 s | 6.8 MB | 258 KB | process baseline |
| 57,344 | 0.47 s | 14.9 MB | 1.03 MB | ~14x |
| 229,376 | 2.1 s | 48 MB | 4.13 MB | ~12x |

Input bytes are vertex + index arrays (12 B per vertex, 12 B per triangle).
Scaling is near-linear in the triangle count. Work that keeps the footprint
down: duplicate faces are removed with a sort (not O(n²)), the edge array and
BVH nodes are allocated to their exact final size, the accel builds a single
acceleration structure, the projection structure is built only after the
matching peak, and glibc builds trim the arena between phases. The remaining
working set is dominated by the O(T) candidate/graph arrays and the
projection BVH. The 2x-input working-set target is below the floor set by the
input copy, the output mesh and the projection structure; 10x is reachable
for large inputs.

## Acceptance

`tests/test_quadremesh.cpp`:

- planar 5x5 grid: 25 quads, no triangles, all-quad ratio 1, planar quads,
  well-shaped quads, boundary count 20, deterministic;
- greedy mode still pairs at least 20 of the 50 triangles;
- welded cube: 6 quads, `chi = 2`, closed;
- UV sphere: valid manifold output, closed, `chi = 2`, low sampled Hausdorff
  distance, all-quad mode and direct linear subdivision produce only quads;
  local subdivision produces a valid manifold mesh with fewer faces than
  linear when the input is mixed;
- parametric torus: closed, `chi = 0`;
- odd triangle count (3-triangle fan): mixed element conservation and all-quad
  mode output;
- welded cylinder: valid, no non-manifold edges;
- optional pre-remeshing still yields a valid mesh.

`web/smoke.mjs` continues to check a nonzero quad count through the unchanged
`geomlib_remesh_to_quads` signature.

## Known limitations

- Odd blossoms are not contracted, so the matching is heuristic on non-bipartite
  dual graphs; 2-opt reduces but does not eliminate suboptimal pairings.
- A full minimum-cost perfect matching (Blossom-Quad) is future work.
- Field-aligned resampling (Instant Meshes / QuadriFlow-style) is a separate
  experimental phase and is not part of this contract.
- Local subdivision can leave transition triangles (odd `k`) and does not
  improve valence; it is a refinement, not a remeshing.

## Field-aligned quadrangulation (experimental)

`geomlib_quadrangulate_field()` is the first R3 slice: it cuts the surface to
a disk (`geomlib_compute_cut_graph` + `geomlib_cut_mesh`, with seam tips
unpinched so the boundary walk is simple), builds a 4-RoSy orientation field
(`geomlib_compute_orientation_field`), solves a Poisson system for UV
coordinates whose gradient follows the combed field, and extracts the integer
grid (a quad per covered UV cell, corners lifted to 3D barycentrically).

Status: end-to-end and produces a valid manifold all-quad mesh (a
single-chart patch with a boundary, not a closed seamless atlas - the closure
of that boundary is unsolved, see below), but not yet competitive with the
triangle-pairing path. Fixture comparison (mean scaled
Jacobian / mean planarity error / Hausdorff upper):

| Fixture | Pairing path | Field pipeline |
|---|---|---|
| sphere | 96Q+32T, 0.659 / 0.00047 / 0.589 | 74Q, 0.683 / 0.00436 / 1.114 |
| torus | 128Q, 0.703 / 0.00081 / 0.621 | 75Q, 0.628 / 0.02273 / 0.885 |
| cube | 6Q, 0.828 / 0.00000 / 1.414 | not reproducible (non-welded box) |

Re-measured with the fold-free UV pass (Hausdorff upper bound, default
parameters, UV sphere 16x8, torus 16x8, unit box). The pairing numbers
reproduce the earlier ones; the field pipeline improved (sphere planarity
0.01312 -> 0.00647, Hausdorff 1.270 -> 1.039, quads 65 -> 77). The cube row is
the non-welded `geomlib_create_box` soup (24 vertices, 6 disconnected faces),
on which the field pipeline returns INVALID; the earlier 5Q row used a welded
cube.

Local injectivity pass: after the harmonic interior solve, `fq_untangle`
moves each interior vertex toward its incident triangles' centroid, shortened
to the largest step that keeps every incident triangle positively oriented
(the signed area is linear in the moved vertex, so the limit is exact; the
boundary is fixed). Each pass can only keep or remove flips. Measured on the
sphere fixture (default params): UV flips 16/224 -> 0, quads 71 -> 77, mean
scaled Jacobian 0.543 -> 0.596, mean planarity error 0.00749 -> 0.00647,
Hausdorff lower bound 0.700 -> 0.327; torus 80 -> 79 quads, mean Jacobian
0.675 -> 0.670, planarity 0.0247 -> 0.0232, Hausdorff 0.578 -> 0.579.
A min-angle phase (incenter and circumcentre/longest-edge targets under the
same fold-free guard) was measured and not kept: it changed the extracted
metrics by under 2% and left the minimum scaled Jacobian unchanged (0.052).
After the pass the UV minimum triangle area is 0.042 against a 0.307 mean, so
the remaining seamless-solve difficulty is not dominated by sliver triangles.

Pieces in place:
- cut graph, seam-tip unpinching, simple boundary walk;
- 4-RoSy orientation field with parallel transport;
- singularity detection from the field holonomy (quarter indices; the sum
  equals `4*chi` only where the field is smooth enough that the per-edge
  branch wrapping is unambiguous - it is exact on the torus fixture, while
  rough fans on the sphere still mis-count) and branch cuts from singular
  vertices to the seam;
- per-triangle rotation combing, Poisson UV solve with an LSCM-derived
  boundary, grid-density normalization, post-relaxation with the seam locked.

Remaining gap: the UV is still a single continuous function, so the rotational
part of the field can only be absorbed along seams. A fully seamless
parameterization (integer translations and rotations as explicit seam
variables, then rounding) would remove the residual folding and the
sheet-crossing quads. The branch cuts are the prerequisite for that and are
already in place.

Seamless attempt (measured 2026-12-14): per-sector UVs with explicit 90-degree
rotation and integer translation transitions across every seam (penalty form
with the translations eliminated, rounded greedily, then re-solved). The seam
residual drops to 0.03 cells on average with the transitions enforced, but the
map folds (78-151 of 224 sphere triangles, 493 of 1024 torus triangles) and
extracts fewer quads than the current solve. The cause is upstream: the
field's target gradients are dominated by their curl, so the least-squares UV
collapses without the injective LSCM boundary that the current solve uses. The
4-RoSy field is the blocker: it still carries 24 singular vertices on the
sphere and 48 on the torus, and its quarter-index sum matches Poincare-Hopf
only on the torus. The next step is a field solver with singularity
constraints (or index-consistent transition rounding), not more UV tuning.

MIQ-style field stage (`geomlib_compute_orientation_field_miq`, opt-in). The
field is refined on its angle lift: per-edge integer matching, per-vertex real
index `K_v + H_v` (matching circulation plus `2 * angle_defect / pi`), rounding
to integers whose sum is exactly `4 * chi`, pairing +/- singularities along
shortest paths, and a convex least-squares lift `theta_b - theta_a = c_e` with
the repaired matching (three rounds). On the sphere fixture the index set is
`8` (4*chi, versus a raw detector sum of -24) with 2-3 singularities left after
pairing, and the torus is singularity-free. In the pipeline it reduces flips
from 16 to 10 (same extraction). With the fold-free UV pass the comparison is
mixed: sphere 82Q, mean Jacobian 0.634 and Hausdorff 0.292 but minimum
Jacobian 0.000 (one degenerate quad); torus 80Q, 0.652 mean, planarity
0.01191, Hausdorff 0.977. It is therefore not the default.

Seamless retry (2026-12-14, later session): the quadremesh part of the saved
patch re-applies cleanly to the current tree (only its obsolete cross-field
smoothing hunk is dropped). Results on the sphere fixture: align-only path 41
flips / 609 quads (36 / 336 with the MIQ field) versus 16 flips in the current
non-seamless solve; the `FQ_RESOLVE` seamless re-solve still folds, 151/224
triangles with the default field and 80/224 with the MIQ field (area is
positive with MIQ, 31 quads). Variants: translation-only transitions 103
flips, stronger seam weight (lambda 1e6) 49, consistent union-find rounded
translations 121 (75 at lambda 1e6), flipped rotations 77. A fold-aware line search between the injective-boundary
harmonic UV and the seamless solution (blend alpha chosen to minimise the flip
count) is the only non-folding variant: alpha 0.1-0.2 gives 13-14 flips
(below both endpoints) but enforces only a tenth of the transitions, so the
seam is not stitched. The seamless map is still not competitive; the penalty
formulation always trades boundary injectivity for transition consistency.
A log-det barrier Newton (dense equilibrated Cholesky, trust region, fold-free
line search) starting from the untangled UV does maintain zero flips over 12
iterations, but it cannot enforce the transitions: the seam residual stays at
15-16 cells and the UV barely moves (identical quads). The patch stays out of
the tree.

Next steps to finish it:
1. Seamless variables: per-sector UVs with integer translation/rotation
   transition variables across seams.
2. Round the translations (greedy or local search), re-solve, extract.
3. Compare against the triangle-pairing path on the fixtures; keep the better
   one as the default.

## Field benchmark baseline (tools/quad_compare/field_bench)

Both paths on the same fixtures, default parameters (min/mean scaled Jacobian,
mean planarity, Hausdorff lower(upper), boundary edges, non-manifold edges,
Euler characteristic):

| Fixture | Path | Quads | Jacobian min/mean | Planarity | Hausdorff | Boundary | Non-manifold | Euler |
|---|---|---|---|---|---|---|---|---|
| cube | pair |  | 0.828/0.828 | 0.00000 | 0.000(1.414) |  | 0 |  |
| cube | field |  | 0.163/0.595 | 0.02703 | 0.509(1.617) |  | 0 |  |
| sphere-16x8 | pair |  | 0.502/0.659 | 0.00047 | 0.017(0.589) |  | 0 |  |
| sphere-16x8 | field |  | 0.052/0.594 | 0.00647 | 0.327(1.039) |  | 0 |  |
| sphere-64x32 | pair | 1920 | 0.183/0.643 | 0.00000 | 0.000(0.140) |  | 0 |  |
| sphere-64x32 | field | 1292 | 0.000/0.663 | 0.00045 | 0.728(0.784) |  | 0 | 17 |
| torus-16x8 | pair |  | 0.571/0.703 | 0.00081 | 0.052(0.621) |  | 0 |  |
| torus-16x8 | field |  | 0.040/0.670 | 0.02320 | 0.579(0.800) |  | 0 |  |
| torus-64x32 | pair | 2048 | 0.697/0.762 | 0.00000 | 0.001(0.151) |  | 0 |  |
| torus-64x32 | field |  | 0.008/0.745 | 0.00141 | 0.693(0.783) |  | 0 | 49 |
| cylinder | pair |  | 0.186/0.298 | 0.00000 | 0.000(1.005) |  | 0 |  |
| cylinder | field |  | 0.039/0.732 | 0.03758 | 0.465(1.180) |  | 0 |  |
| plane | pair |  | 0.828/0.828 | 0.00000 | 0.000(0.177) |  | 0 |  |
| plane | field | failed | | | | | | |

The baseline table above was recorded before the singularity-index change
below; it is the reference for later phases.

Branch cuts now use `geomlib_orientation_field_index` (integer matching plus
transport holonomy, index-consistent rounding) instead of the raw angle-sum
detector. On the sphere fixture the detected quarter-index sum goes from -24
(24 vertices, impossible by Poincare-Hopf) to exactly 8 = 4*chi with 33
vertices, and the field-pipeline extraction changes from 77 quads with
chi = 2 / min Jacobian 0.052 to 80 quads with chi = -2 / min Jacobian 0.066.
The correct total exposes how many spurious pairs remain; removing them is
the cone-placement phase.

Extraction closure (investigated, not solved). The sphere field output is one
70-quad annulus (chi = 0) plus eight 1-2 quad fragment disks, with 60 of 103
boundary vertices within half an edge of another boundary vertex. Tried and
measured: a wider global 3D weld (boundary 114 -> 46 at 0.5 tolerance but chi
8-16 instead of 2); a targeted closure pass (torus chi 4 -> 0 but sphere
chi -2 -> -6, cube fails, quads halved); and canonical cell/corner keys
derived from the aligned seam transitions (boundary 114 -> 34 on the sphere
but mean Jacobian 0.593 -> 0.169 and chi = 3, because the seam constraints
are inconsistent: 28 conflicts). With the MIQ field (8 cones, exact index)
the seam drops to 39 pairs with 22 conflicts (from 55 pairs / 26 conflicts),
so a better field alone does not make the transitions consistent. Deriving the
per-seam rotation k from the field representatives at the duplicated vertices
instead of the face-angle estimate changes the k distribution ([23 3 0 29] ->
[54 0 0 1]) but leaves the conflict count at exactly 26: the conflicts come
from the translation constraints (the UV positions), not the rotations.
Cell-level seam pairing (match boundary-adjacent quads by 3D centroid, merge
their corners with the best rotation, drop the duplicate) was also measured:
at 0.3 quad tolerance the sphere reaches chi = 2 but still has 100 boundary
edges; at 0.5-1.0 chi is 6-8 and at 1.5 the mesh is invalid. It was reverted.

Kept instead: a validity cleanup of the extraction (drop 1-2 quad fragment
components and bow-tie/degenerate quads, remove unreferenced vertices). The
field output is now a valid manifold quad patch on every fixture: sphere-16x8
74Q bnd=78 chi=0, sphere-64x32 1158Q bnd=522 chi=-15 (previously invalid),
torus-16x8 75Q bnd=74 chi=1, torus-64x32 603Q bnd=300 chi=-2, cylinder 17Q
chi=1, cube 5Q chi=1, and the open plane 23Q chi=1 (a disk, the correct Euler
characteristic) via a Tutte fallback: when the LSCM UV collapses (a flat disk
is a degenerate conformal problem) the boundary loop is mapped to a circle and
the interior relaxed to its neighbours' average, which is injective for a
disk. The
boundary is expected for a single-chart atlas; the seamless closure of that
boundary remains unproven. All were
reverted. Stitching or rekeying
grid points that are offset by a fraction of a cell necessarily degenerates
quads; the integer grid has to be consistent across the seam by construction,
i.e. this remains blocked on a seamless UV.

## Baseline Comparisons

The `tools/quad_compare/` harness measures geomlib quad remeshing quality
against external baselines (QuadriFlow, libigl MIQ, CGAL, Geogram). The
submodules are pinned but not initialized. To run comparisons:

```bash
git submodule update --init third_party/quadriflow third_party/libigl \
                       third_party/cgal third_party/geogram
# Build each baseline following docs/third_party.md
cmake -S tools/quad_compare -B tools/quad_compare/build
cmake --build tools/quad_compare/build -j8
python3 tools/quad_compare/fixtures/make_fixtures.py
cd tools/quad_compare
EXTERNAL_RUNNERS="quadriflow|./run_quadriflow.sh {in} {out}" \
./run_quad_compare.sh
```

Metrics: scaled Jacobian, planarity, aspect ratio, all-quad ratio, Hausdorff
distance to input. Clean-room rule: do not read baseline source code.

### Measured results

Fixtures from `fixtures/make_fixtures.py` (sphere 224 tri, torus 256 tri,
cube 12 tri), mean scaled Jacobian / planarity / irregular vertices:

| Method | Sphere | Torus | Notes |
|---|---|---|---|
| geomlib (mixed) | 0.659 / 0.0008 / 2 | 0.703 / 0.0014 / 0 | 75% quads on the sphere |
| QuadriFlow 1.0 | 0.803 / 0.0018 / 8 | 0.792 / 0.0018 / 18 | 100% quads |
| CGAL 6.2.1 remesh | 0.968 / 0 / 129 | 0.963 / 0 / 128 | triangle-only |
| CGAL → geomlib pairing | 0.557 / 0.0070 / 52 | 0.511 / 0.0149 / 45 | 100% / 87% quads |
| Geogram 1.10.2 CVT | 0.974 / 0 / 128 | 0.974 / 0 / 128 | triangle-only |
| Geogram → geomlib pairing | 0.590 / 0.0067 / 30 | 0.481 / 0.0140 / 36 | 100% / 86% quads |
| libigl MIQ v2.4.0 | 0.699 / – / 9 | 0.665 / – / 22 | see below |

QuadriFlow has the best quad Jacobian but many more irregular vertices;
geomlib is the most planar and valence-regular. The triangle baselines are
well-shaped by construction but only comparable after the pairing step.

libigl MIQ (with CoMISo) is not a usable baseline at this resolution: the
constrained integer rounding did not finish on the torus (2 h, 84 GB RSS) and
the resulting UV map is folded, so the integer-grid extraction covers only a
fraction of the surface (45/33/119 quads for the sphere/torus/cube, Hausdorff
0.93/1.25/2.83). With `directRound` it terminates quickly, but the grid is
coarser than the input mesh. A meaningful MIQ comparison needs a denser input
and a better orientation field.


