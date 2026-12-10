# Contract: Robust 3D convex hull

**Status:** implemented.

## 1. Bibliographic source (paper only)

- C. B. Barber, D. P. Dobkin, H. Huhdanpaa, "The Quickhull Algorithm for
  Convex Hulls", ACM Transactions on Mathematical Software 22(4), 469-483, 1996.
  https://doi.org/10.1145/235815.235821
- J. R. Shewchuk, "Adaptive Precision Floating-Point Arithmetic and Fast
  Robust Geometric Predicates", Discrete & Computational Geometry 18(3), 1997
  (expansion arithmetic for the exact orientation sign).

No CGAL, libigl, Geogram or qhull source was consulted.

## 2. Specification

- Input: `count >= 4` finite `geomlib_vec3` points (float coordinates are
  promoted exactly to double).
- Output: `geomlib_hull3d` holding a closed, outward-wound triangle mesh
  (`(b-a)x(c-a)` points outward) and `input_index[i]`, the input index of hull
  vertex `i`.
- Invariants: for every face `(a,b,c)` and every input point `p`,
  `orient3d(a,b,c,p) <= 0` exactly; every edge is shared by exactly two faces
  in opposite directions; `V - E + F = 2`.
- Coplanar facets are triangulated; points lying exactly on the current hull
  (on a face, edge or equal to a vertex) are never inserted, so duplicates are
  merged and face-interior points are dropped. A vertex inserted early may end
  up exactly coplanar with its neighbours (still a valid non-strict hull).
- Degeneracy: if the points do not span 3D the call returns
  `GEOMLIB_HULL3D_ERROR_DEGENERATE` with an empty mesh and
  `degeneracy` = `POINT`, `COLLINEAR` or `PLANAR`.
- Algorithm: initial tetrahedron from extreme points (float heuristic,
  exactly validated); each face keeps an outside set; the furthest point of a
  set (float distance, heuristic only) becomes the apex; strictly visible
  faces are collected by BFS over adjacency; the horizon cone replaces them;
  orphaned points are re-tested exactly against the new faces only.

## 3. Derivation notes

No tables. Orientation sign: floating-point filter with bound
`16 eps * permanent`, then an exact expansion determinant of the 2-component
exact differences (TWO-SUM / fma TWO-PRODUCT / GROW / SCALE-EXPANSION).
The shared `geomlib_pred_orient3d` is not used for this decision because it
rounds `b-a` before its exact stage (exact only when the difference is
representable).

## 4. API

```c
void geomlib_hull3d_init(geomlib_hull3d *hull);
void geomlib_hull3d_free(geomlib_hull3d *hull);
int  geomlib_hull3d_compute(const geomlib_vec3 *points, size_t count,
                            geomlib_hull3d *hull);
```

Return codes equal the `GEOMLIB_MESH_*` codes (0 success, 1 memory,
2 invalid, 3 degenerate). `geomlib_compute_convex_hull` (collision module)
now delegates to this function, keeping its API and error codes.

## 5. Acceptance

`tests/test_hull3d.cpp`: random cubes (100-1700 points), 2000 points on a
sphere, 6^3 integer grid with 50 duplicates (exactly 8 vertices, volume 125),
500 points rounded onto a tetrahedron face; brute-force exact containment of
every input point against every face, directed-edge pairing, Euler
characteristic 2, positive volume, index mapping; coincident / collinear /
planar / too-few / NULL inputs. `tests/test_collision.cpp` and
`tests/test_convex_decomposition.cpp` still pass through the delegation.

## 6. Lean target

Not yet formalized (candidate: "all points on the non-positive side of every
face" for the exact predicate model).

## 7. WASM capability

Yes. Pure C11, uses `fma` (exact by IEEE-754 in wasm32), no threads.
