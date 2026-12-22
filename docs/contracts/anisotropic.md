# Contract: anisotropic curvature-adaptive remeshing

**Status:** implemented (Wave 3).

## Sources (papers only)

- Botsch & Kobbelt, "A Remeshing Approach to Multiresolution Modeling", SGP 2004.
- Peyre & Cohen, "Surface sampling and anisotropic remeshing with adapted
  centroidal Voronoi diagrams", 2006 (metric-based remeshing concept).
- Rusinkiewicz, "Estimating Curvatures and Their Derivatives on Triangle Meshes",
  3DPVT 2004 (curvature tensors).

## Approach

Estimate a curvature tensor per face from the change of the vertex normals along
its edges, average the tensors at the vertices, and build a per-vertex 3x3 metric
from the principal curvatures and directions: high curvature shortens the wanted
length along its own direction only. The result does not depend on the
orientation of the mesh. Split metric-long edges in all their
triangles at once, so no gaps open (BVH-projected new vertices), relax vertices toward the original surface, and repeat. Split
work is bounded per pass and by a hard vertex cap (8x the input) to guarantee
termination.

## API / constraints

`geomlib_remesh_anisotropic(mesh, params)`. C11, wasm32 safe. Parameters:
target metric length, curvature scale, iterations, feature preservation.
With `preserve_features`, edges sharper than `feature_angle` are never split.

## Acceptance

`tests/test_anisotropic.cpp`: a 114-vertex sphere refines to 546 vertices and
stays closed, with all vertices finite and within 0.1 of the unit sphere. A
square and a tube give the same result in four orientations; the square reaches
the wanted length and the tube gets shorter edges around it than along it. Box
edges are split only when allowed. WASM smoke checks a smaller sphere remesh.

## Lean target

Metric-tensor convergence is future work.
