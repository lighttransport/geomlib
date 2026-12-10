# Contract: Consistent point-cloud normal orientation

**Status:** implemented (Wave 4).

## Source (papers only)

- Hugues Hoppe, Tony DeRose, Tom Duchamp, John McDonald, Werner Stuetzle,
  "Surface Reconstruction from Unorganized Points", SIGGRAPH 1992.
- Gavin Barill, Neil Dickson, Ryan Schmidt, David I.W. Levin, Alec Jacobson,
  "Fast Winding Numbers for Soups and Clouds", SIGGRAPH 2018 (dipole field of
  oriented points; used as a description of the field only).

## Specification

Input: points and unoriented normals (zero normals allowed). Output: normals
flipped in place so they are consistent, and outward for closed components.

- Riemannian graph: the symmetric kNN graph (k = 10 by default), united with
  the Euclidean MST when `use_emst` is set (this makes the graph connected).
- Edge cost `1 − |n̂_i·n̂_j| + 1e-4·|p_i−p_j|/mean_edge`. The length term
  breaks ties on planar regions.
- Components are processed in order of decreasing seed z. The seed is the
  highest unvisited point, and its normal is flipped to `n_z >= 0`. Prim's
  MST then grows from the seed, and each new vertex is flipped to agree
  with its tree parent. A zero normal passes its parent's reference on.
- Global vote (`global_refine`): areas `a_i = 2πr_i²/k`, with r_i the
  k-th-neighbour distance. Up to `vote_samples` points per component are
  evaluated. The vote sums `w(p−εn̂) − w(p+εn̂)` over them, where
  `w(q) = Σ a_j (p_j−q)·n̂_j / (4π|p_j−q|³)` runs over the same component
  and ε = r_i. A negative sum flips the whole component.
- Degeneracies: count 0 → success; fewer than k+1 points → k shrinks.

## API

`geomlib_normal_orient_params_default`, `geomlib_normal_orient`,
`geomlib_normal_estimate_orient` (PCA on the k nearest neighbours, smallest
eigenvector, then orient). Return codes `GEOMLIB_NORMAL_ORIENT_*`.

## Acceptance

`tests/test_normal_orient.cpp`:
- Fibonacci sphere (2000 points) with half its exact normals flipped at
  random: all end up outward, in 1 component.
- Torus (R=1, r=0.35) with random flips, and with every normal inward: all
  end up outward.
- `estimate_orient` on a sphere (worst n·n_true > 0.95) and on a torus: all
  outward.
- Two disjoint spheres without the EMST: 2 components, both outward.

## Lean target

Not applicable.

## WASM

Yes. The EMST is O(n²) (geomlib_mst, Prim on the complete graph), so disable
`use_emst` for large clouds.
