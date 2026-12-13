# Contract: cross fields

**Status:** implemented (Wave 3); orientation field with parallel transport added.

## Source (paper only)

- Ray & Sokolov, "Robust 4-RoSy Field Generation on Surface Meshes", 2014.
- Crane, Desbrun, Schröder, "Trivial Connections on Discrete Surfaces", SGP 2010
  (discrete Levi-Civita transport / connection).

## Approach

`geomlib_compute_cross_field` seeds a 4-directional field from principal
curvature directions projected into each vertex's tangent frame, then combs
angles across edges under the 90-degree symmetry quotient. It stores partial
frames (`normals_x`/`normals_y` hold only the x component), kept for
compatibility.

`geomlib_compute_orientation_field` is the full-frame version used by the
field-aligned pipeline:

- deterministic orthonormal tangent frame per vertex (`frame_x`, `frame_y`);
- discrete Levi-Civita transport across an edge: the minimal rotation taking
  one normal to the other (about `n_a x n_b`), exposed as
  `geomlib_transport_angle`;
- seed from principal curvature (soft pull), with boundary vertices aligned to
  their boundary edge;
- smoothed in the complex representation `psi = exp(i 4 theta)`, where the
  90-degree ambiguity vanishes: power iteration
  `psi <- normalize((Lc + mu)^-1 mu psi)` on the connection Laplacian `Lc`
  (SPD because `mu > 0`), which converges to the smoothest unit field allowed
  by the connection. This replaced a Jacobi relaxation of wrapped angle
  differences that could stall in rough local minima.

The field is a 4-RoSy representative direction per vertex; it is meaningful up
to 90-degree rotations.

## API / constraints

`geomlib_compute_cross_field(mesh, out)` and
`geomlib_compute_orientation_field(mesh, out)` returning per-vertex data
(orientation field: `directions`, `frame_x`, `frame_y`).
`geomlib_transport_angle(mesh, a, b, &angle)` exposes the connection.
C11, wasm32 safe.

## Acceptance

`tests/test_cross_field.cpp`:

- legacy cross field: finite angles, 90-degree quotient;
- orientation field on sphere, torus and cylinder: finite, unit length,
  tangent to the surface, deterministic;
- transport is antisymmetric modulo 90 degrees;
- the residual `theta_i - theta_j - delta_ij` (mod 90 degrees) is reported per
  mesh and bounded; it is not zero because a cross field is not parallel --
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
