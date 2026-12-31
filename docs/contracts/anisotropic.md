# Contract: anisotropic curvature-adaptive remeshing

**Status:** implemented (Wave 3).

## Sources (papers only)

- Botsch & Kobbelt, "A Remeshing Approach to Multiresolution Modeling", SGP 2004.
- Peyre & Cohen, "Surface sampling and anisotropic remeshing with adapted
  centroidal Voronoi diagrams", 2006 (metric-based remeshing concept).
- Rusinkiewicz, "Estimating Curvatures and Their Derivatives on Triangle Meshes",
  3DPVT 2004 (curvature tensors).

## Approach

- **Metric.** A curvature tensor per face, from the change of the vertex normals
  along its edges, is averaged at the vertices. Curvature `k` along a principal
  direction gives the wanted length `L / (1 + s*L*k)` along it, so high curvature
  shortens edges in its own direction only. With `preserve_features` the two sides
  of a sharp edge are measured apart: flat faces of a box count as flat.
- **Length.** An edge has the mean of its lengths in the metrics of its two ends;
  the wanted value is 1.
- **Rounds.** Split above 1.33, collapse below 0.8 (no resulting edge above 1.5, or
  1.33 in the last round), flip where the smallest angle in the metric grows and
  the new edge is not too long, then two passes of smoothing with every edge as a
  spring of length 1. Shared with the quad pre-remesh in `src/geomlib_premesh.c`.
- **Surface.** New and moved vertices go to the closest point of the input surface
  and take the metric there, interpolated over the input triangle. No step may
  turn a face by 45 degrees or more, or away from the input normals. A split that
  would do so is skipped.
- **Sharp edges and boundaries** are tracked from the input. They are split at exact
  midpoints; vertices slide or disappear only on straight parts.

- **Isotropic** (`isotropic`): both directions take the length of the stronger bend.
- **Lengths.** Never more than `target_length`, nor less than `min_length` if set. With
  `max_error` e, no more than sqrt(3 e / k) at curvature k: a triangle with edges l is off by
  l^2 k / 6, and edges may come out a third longer than asked. `geomlib_mesh_deviation`
  measures what was reached.

## API / constraints

`geomlib_remesh_anisotropic(mesh, params)`. C11, wasm32 safe. On failure the mesh is
unchanged. The triangle limit is 8 times (metric area / 0.433 + metric edge lengths +
input triangles); passing it, or a limit above 2^25, returns the memory error.

## Limits

- Input vertices where a sharp edge or boundary bends are never removed, so finely
  divided rims stay fine and edges there can be shorter than wanted.
- Vertices are on the input surface, but faces are chords of it: a coarser result
  deviates between the vertices.
- With `preserve_features` off, sharp edges are cut, and some edges next to them can
  stay longer than wanted.
- Unwelded edges count as boundaries; both sides are remeshed independently.
- A turned mesh gives nearly, not exactly, the same result.

## Acceptance

`tests/test_anisotropic.cpp`: at least 90% of the edges of a sphere and a torus have
an analytic metric length in 0.8-1.33, refining and coarsening; a fine target is
reached; a box keeps area, corners and straight edges; random warped shapes keep
their topology and stay on the surface; turned meshes agree within 5%; a tube has
longer edges along than around it; an isotropic torus stays within `max_error` and has
evener triangles; `min_length` holds; bad and hopeless targets are refused. WASM smoke
checks a smaller sphere remesh.

## Lean target

Metric-tensor convergence is future work.
