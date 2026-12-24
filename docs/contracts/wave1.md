# Contract: Wave 1 gap completion

**Status:** implemented.

## Algorithms

- **Texture atlas** — chart segmentation in about linear time (below), shelf, MaxRects best-short-side-fit and
  guillotine packing at one common scale inside the unit square, equal texel
  density per chart (`normalize_charts`), chart rotation optimization, one copy of
  a border vertex per chart that uses it (vertices are appended), LSCM charts that fold
  or overlap themselves replaced by the harmonic map, and a true coverage
  percentage (packed chart area / atlas extent).
  - *AUTO, NORMAL_CLUSTER* grow a chart across shared edges while the normal stays
    within `normal_threshold` of that of the first triangle. Edges with more than two
    triangles count too. Duplicate triangles or a threshold above 90 degrees can give
    a chart without a boundary, and then the atlas fails.
  - *PLANARITY* also asks for less than 90 degrees, for all corners within 1% of the
    bounding box diagonal of the plane of the first triangle, and that a chart passes
    each edge at most once in either direction. Every such chart has a boundary, so it
    can be unfolded. Limits: a sphere gets about 200 charts, a wavy sheet dozens;
    details flatter than 1% join the chart around them if their slope allows it.
  - *DISTORTION* grows a chart across shared edges between triangles whose edge length
    ratio stays within a symmetric factor of that of the first triangle, passing each
    directed edge at most once. Every such chart has a boundary and can be unfolded.
- **Catmull–Clark subdivision** — face points, edge points and the valence
  vertex rule, generalized to triangular faces; each face splits into 3 quads
  triangulated into 6 triangles. Boundary vertices use the standard crease
  rule. Source: Catmull & Clark, "Recursively generated B-spline surfaces on
  arbitrary topological meshes", CAD 1978.
- **Robust repair** — `geomlib_soup_to_mesh` welds duplicate points, removes
  duplicated triangles (both windings), orients consistently;
  `geomlib_repair_nonmanifold_edges` detaches over-used edges conservatively
  and splits non-manifold vertex fans.
- **Vertex cache** — Tipsify (live-triangle FIFO with cache-stamp traversal)
  and a simple greedy cache-aware index reordering; both are deterministic.
  Sources: Kaczandmarz, "Tipsify" (2007); standard greedy cache heuristics.

## API / constraints

C11, no external dependencies; memory-buffer friendly; WASM: yes for all.

## Acceptance

- `tests/test_atlas.cpp`: all segmentation × packing combinations, coverage
  in (0,100], finite UVs; AUTO and DISTORTION charts equal a direct evaluation of
  their definition; PLANARITY and DISTORTION charts are connected and always have
  a boundary; PLANARITY succeeds on a sphere, a welded box, a flat sheet, a
  soup, doubled triangles and random triangles on shared vertices; on welded meshes every triangle keeps its chart's UVs,
  and positions, normals and triangle order stay.
- `tests/test_subdivision.cpp`: closed manifold preserved, 6 triangles per
  input face.
- `tests/test_repair.cpp`: soup reconstruction yields a closed oriented
  tetrahedron; over-used edge detached and non-manifold elements removed.
- `tests/test_optimize.cpp`: all three vcache algorithms preserve the triangle
  set.

## Lean target

Marching-cubes and predicate layers already formalized; subdivision mask
identities and atlas packing optimality are future work.
