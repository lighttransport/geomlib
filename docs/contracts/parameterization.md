# Contract: parameterization completion

**Status:** implemented (Wave 1).

## Sources (papers only)

- Tutte, "How to draw a graph", Proc. LMS 1963 — harmonic/Tutte embedding.
- Levy, Petitjean, Ray, Maillot, "Least Squares Conformal Maps for Automatic
  Texture Atlas Generation", SIGGRAPH 2002 — free-boundary LSCM.
- Liu, Zhang, Gotsman, Gu, "A Local/Global Approach to Mesh Parameterization",
  SGP 2008 — ARAP UV.

## Specification

- `geomlib_parameterize_harmonic`: cotangent stiffness solve with Dirichlet
  boundary pinned to a circle/square, solved with the sparse CG solver.
- `geomlib_parameterize_lscm_free`: one complex conformality equation per
  triangle, solved as a real sparse least-squares system with two pinned
  vertices (removed translation/rotation/scale nullspace).
- LSCM is conformal only with a natural boundary, which is its default. With a
  circle or square it is the harmonic map. The system is factorized; the iterative
  solver is only the fallback for singular systems, because it is inaccurate on
  large meshes (a flat 16,200-triangle sheet came out distorted).
- The quad pipeline still starts from the iterative solver, through the internal
  `geomlib_parameterize_lscm_iterative`. With the accurate UVs the P5 stage with the
  MIQ field drops from 1,304 to 100 quads on a 64x32 torus, so its grid choice has
  to become stable first.
- `geomlib_parameterize_arap`: local best-fit rotations and a global sparse
  least-squares solve, initialized from the harmonic solution with a uniform
  local tangent frame per vertex and rest edges scaled to the [0,1] atlas.
- Distortion statistics now report angle RMS, L2/Linf stretch and area RMS.

## Cutting to a topological disk

- `geomlib_compute_cut_graph()` builds a tree-cotree cut graph from the
  interior edge graph: a primal spanning tree plus the leftover generators
  (edges outside both the primal tree and a dual spanning tree), one per
  handle and per extra boundary component (2g + b - 1), then prunes dangling
  edges down to the 2-core (keeping at least one edge).
- `geomlib_cut_mesh()` duplicates vertices per corner sector across the seam
  edges and returns the mapping from cut vertices to input vertices. The
  result is a disk with Euler characteristic 1.
- Limitation: when a seam vertex has cut degree 1, the disk boundary visits it
  twice (a pinched boundary). This is the standard representation of a tree
  cut; corner-based UVs are needed downstream.

Papers: Eppstein, "Dynamic generators of topologically embedded graphs"
(tree-cotree); Erickson and Whittlesey, "Greedy optimal homotopy generators
and shortest non-contractible cycles".

## API / constraints

C11, double precision, uses the Wave 0 sparse module. WASM: yes.

## Acceptance

`tests/test_parameterization.cpp`: a triangulated disk, no flipped triangles,
exact boundary pins, correct pin positions, flip detection, LSCM of flat sheets is
an exact similarity; WASM smoke covers
harmonic and ARAP.

## Lean target

Discrete conformal-energy identities are future work; L2 in-circle axioms are
formalized in `formal/GeomLibFormal/Delaunay.lean`.
