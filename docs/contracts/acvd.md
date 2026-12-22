# Contract: ACVD-style remeshing

**Status:** implemented (Wave 2).

## Source (paper only)

- Valette, Chassery, Prost, "Generic remeshing of 3D triangular meshes with
  metric-dependent discrete Voronoi diagrams", IEEE TVCG 2008 (ACVD).
- Du, Faber, Gunz, "Remeshing with Fast and Exact Computation of Restricted
  Voronoi Diagram" (related CVT approach).

## Approach

1. Weld coincident vertices, make the winding consistent, and split edges
   until they are at most 1/4 of the expected vertex spacing.
2. Grow clusters of dense vertices from random area-weighted seeds along
   shortest edge paths.
3. Minimise the discrete CVT energy by moving border vertices to the
   neighbouring cluster that lowers it (10 sweeps per iteration), and hand
   detached cluster pieces to their neighbours after each iteration.
4. Contract every cluster to one vertex using only edge collapses that satisfy
   the link condition (`src/geomlib_premesh.c`), so the output is the dual of
   the clustering and always has the input's topology.
5. Place each vertex at its cluster centroid, projected onto the surface part
   the cluster covers, or at a boundary vertex for boundary clusters. Finish
   with min-angle edge flips.

Until 2026-12-22 step 4 was a greedy point-cloud reconstruction that ignored
the input connectivity: a closed sphere came out with 2,622 open edges.

With `feature_angle > 0`, creases, boundaries and their corners get clusters
before step 2: one per corner, and evenly spaced ones along each line between
corners (at least three on a closed line). Their vertices are fixed on the line;
smooth vertices may join them but line vertices never leave, so no cluster
crosses a crease. The other clusters relax around them, and the final flips keep
crease edges. This extension is our own and not from the paper.

This is the isotropic case. Anisotropic metric tensors are available from
`geomlib_metric.h` (`geomlib_metric_field_from_curvature`) for driving
metric-dependent clustering.

## API / constraints

`geomlib_remesh_acvd(input, params, output)`, `params.target_vertices` in
[10, 4000], iterations in [0, 20]. Sharp features are preserved only when
`params.feature_angle` is set (degrees; default 0 = off). If the
topology needs more vertices than requested, the output has more. C11, wasm32
safe. About 3 s for 4,000 vertices, 0.3 s for 500.

## Acceptance

`tests/test_acvd.cpp`: sphere, torus, box soup and open plane keep Euler
characteristic, boundary loops and orientation, reach the target vertex count,
and stay within 6% of the input area. Sphere at 500: 500 vertices, 996
triangles, minimum angle above 20 degrees. WASM smoke checks a 300-vertex
remesh for `F = 2V - 4`. With `feature_angle = 40`, a box keeps its area to 1e-4
at 20 and 600 vertices, and a 64-sided cylinder to 0.6% at 500.

## Lean target

CVT convergence proof is future work.
