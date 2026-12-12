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
```

Defaults: maximum-cardinality matching, mixed output, feature and boundary
preservation, 3 smoothing iterations, surface projection, no pre-remesh, no
explicit planarization. `params == NULL` uses the defaults. C11, wasm32 safe,
no external dependencies.

## Acceptance

`tests/test_quadremesh.cpp`:

- planar 5x5 grid: 25 quads, no triangles, all-quad ratio 1, planar quads,
  well-shaped quads, boundary count 20, deterministic;
- greedy mode still pairs at least 20 of the 50 triangles;
- welded cube: 6 quads, `chi = 2`, closed;
- UV sphere: valid manifold output, closed, `chi = 2`, low sampled Hausdorff
  distance, all-quad mode and direct linear subdivision produce only quads;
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
- The all-quad split increases resolution rather than resolving local residual
  triangles with T-junction propagation.
