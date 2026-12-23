# Contract: cross fields

**Status:** implemented (Wave 3); orientation field with parallel transport added.

## Source (paper only)

- Ray & Sokolov, "Robust 4-RoSy Field Generation on Surface Meshes", 2014.
- Crane, Desbrun, Schröder, "Trivial Connections on Discrete Surfaces", SGP 2010
  (discrete Levi-Civita transport / connection).

## Approach

`geomlib_compute_cross_field` seeds a 4-directional field from the bending
along the edges, measured in each vertex's tangent frame, then combs
angles across edges under the 90-degree symmetry quotient. It stores partial
frames (`normals_x`/`normals_y` hold only the x component), kept for
compatibility.

`geomlib_compute_orientation_field` is the full-frame version used by the
field-aligned pipeline:

- deterministic orthonormal tangent frame per vertex (`frame_x`, `frame_y`);
- discrete Levi-Civita transport across an edge: the minimal rotation taking
  one normal to the other (about `n_a x n_b`), exposed as
  `geomlib_transport_angle`;
- seed from the bending along the edges at each vertex (soft pull; not the exact
  principal directions, which are arbitrary on a sphere), with boundary vertices aligned to
  their boundary edge;
- smoothed in the complex representation `psi = exp(i 4 theta)`, where the
  90-degree ambiguity vanishes: power iteration
  `psi <- normalize((Lc + mu)^-1 mu psi)` on the connection Laplacian `Lc`
  (SPD because `mu > 0`), which converges to the smoothest unit field allowed
  by the connection. This replaced a Jacobi relaxation of wrapped angle
  differences that could stall in rough local minima.

The field exists on every finite mesh, whatever its shape: triangles may
overlap, repeat a vertex or have no area, and many may share an edge. Its
directions always have unit length and lie in the plane at a right angle to the
area-weighted vertex normal. Where that normal is exactly zero (unused vertices,
faces that cancel out) `(0, 0, 1)` takes its place. A non-finite coordinate on a
used vertex or an index out of range gives `GEOMLIB_MESH_ERROR_INVALID`.

The smoothing systems are solved with CG, then by sparse factorization if CG
does not converge. Should both fail, the directions reached so far are kept.

The field does not depend on the unit of length. Meshes that measure less than
1e-3 or more than 1e6 are scaled by a power of two first, since products of edge
lengths would leave the range of `float`; their stored normals are not used.

The field is a 4-RoSy representative direction per vertex; it is meaningful up
to 90-degree rotations.

## API / constraints

`geomlib_compute_cross_field(mesh, out)` and
`geomlib_compute_orientation_field(mesh, out)` returning per-vertex data
(orientation field: `directions`, `frame_x`, `frame_y`).
`geomlib_transport_angle(mesh, a, b, &angle)` exposes the connection;
`geomlib_transport_angles(mesh, from, to, n, angles)` is the batched form
(frames built once, used by the singularity detector on high-valence rings).
C11, wasm32 safe.

### MIQ field stage

`geomlib_compute_orientation_field_miq(mesh, out)` refines the field on its
angle lift: per-edge integer matching, per-vertex index from the matching
circulation plus the transport holonomy, rounding that preserves `4 * chi`, a
prescribed cone set (`|4 chi|` unit cones at the vertices with the largest
holonomy) enforced by pushing the index mismatch along shortest paths, and a
convex least-squares lift with the repaired matching (three passes).
`geomlib_orientation_field_index(mesh, field, &index)` returns the per-vertex
index in quarter turns (sums to `4 * chi`; caller frees).

The integer stage is then solved exactly: cycle canceling flips k by +/-1
around fundamental cycles (LCA tree paths), keeps every vertex circulation
(asserted: circulation-changed=0) and accepts only energy-decreasing moves
until no negative cycle remains. That termination is the min-cost-flow
optimality certificate for the integer subproblem (separable convex cost,
fixed divergence); measured energy drops 949->910, 195->193, 143->138,
476->388 with final min cycle cost -1e-12 (zero). Together with the exact
convex lift this is a block-coordinate descent on the mixed-integer problem;
the joint problem is non-convex, so it converges to a block optimum.

Measured: sphere 73 -> 8 singular vertices (the minimum: sum 8 = 4*chi),
torus 104 -> 0. In the quad pipeline the quality is mixed: sphere min/mean
Jacobian 0.019/0.651 vs 0.066/0.593 default, torus 0.074/0.735 vs 0.051/0.724,
but worse planarity and Hausdorff (sphere 0.771 vs 0.257 lower bound).

Cone placement (2026-12-15). Cones are picked at the vertices with the largest
|holonomy|, optionally restricted to interior valence 4-6 vertices
(`FQ_CONE_INTERIOR`) or scored by the rounded index instead of the holonomy
(`FQ_CONE_INDEX`). Both alternatives were measured and are opt-in:
- the sphere already picks interior valence-6 vertices (holonomy 0.006), so the
  restriction is neutral there (identical residual energy); on the open disk it
  is worse (MIQ energy 21.8 -> 36.6, rough edges 120/528 -> 237/528);
- scoring by the rounded index is worse on the sphere (energy 102.2 -> 146.8,
  rough edges 516/11904 -> 754/11904).
The residual energy of the 8-cone field is higher than the unconstrained power
iteration (sphere-64x32 102.2 vs 36.5, torus-16x8 73.1 vs 35.3). That gap is the
hard-cone trade-off, not a placement artifact; closing it needs the
trivial-connection / mixed-integer field stage in `goal.md` Phase 1.3.

A failed convex lift keeps the previous valid pass instead of invalidating the
field.

Intrinsic smoothness (edges whose transported field residual exceeds 20
degrees; measured 2026-12-15 by `field_bench`): sphere-16x8 MIQ 236/672
(power iteration: 80), sphere-64x32 MIQ 516/11904 (160), torus-16x8 MIQ
392/768 (144), cylinder 0/384 (0). Cone placement matters: farthest-point
spreading was rougher (sphere 614, cylinder 84), so cones sit at the
largest-holonomy vertices. The cone-targeted lift still trades singularity count
for smoothness, which is the root cause of the mixed extraction quality, not the
integer solve.

Decision: the MIQ field stays opt-in (`FQ_MIQ=1`). Making it the default
would need a cone-placement/energy change, not a better integer optimization.

## Acceptance

`tests/test_cross_field.cpp`:

- legacy cross field: finite angles, 90-degree quotient;
- orientation field on sphere, torus and cylinder: finite, unit length,
  tangent to the surface, deterministic;
- transport is antisymmetric modulo 90 degrees;
- triangles that repeat a vertex are accepted, by the plain and the MIQ field;
- 4,000 random soups of up to 200 triangles on 3 to 8 vertices, at sizes from
  1e-30 to 1e30: both fields succeed with unit tangents;
- the field of a sphere is the same at sizes from 2^-100 to 2^126;
- NaN coordinates and bad indices are rejected;
- batched transport matches the per-pair call;
- the singularity index (quarter turns) sums to `4 * chi` for both the plain and
  the MIQ field;
- the MIQ field is finite, unit length and tangent;
- the residual `theta_i - theta_j - delta_ij` (mod 90 degrees) is reported per
  mesh and bounded for both fields; it is not zero because a cross field is not parallel --
  it includes the covariant derivative O(h * curvature) and singularity fan
  angles.

WASM smoke checks one angle per vertex for the legacy field.

## Next (field-aligned quadrangulation)

1. Field-guided seamless parameterization on the cut mesh (integer rotations
   and translations across seams).
2. Integer-grid quad extraction.
3. The existing triangle-pairing path stays the default until the new one is
   measured better.

## Lean target

Not yet formalized.
