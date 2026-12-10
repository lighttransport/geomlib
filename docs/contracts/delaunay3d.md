# Contract: 3D Delaunay tetrahedralization

**Status:** implemented.

## 1. Bibliographic source (paper only)

- A. Bowyer, "Computing Dirichlet tessellations", The Computer Journal 24(2),
  162-166, 1981.
- D. F. Watson, "Computing the n-dimensional Delaunay tessellation with
  application to Voronoi polytopes", The Computer Journal 24(2), 167-172, 1981.
- N. Amenta, S. Choi, G. Rote, "Incremental constructions con BRIO",
  SoCG 2003 (biased randomized insertion order).
- O. Devillers, S. Pion, M. Teillaud, "Walking in a triangulation",
  IJFCS 13(2), 2002 (stochastic visibility walk).
- J. R. Shewchuk, "Adaptive Precision Floating-Point Arithmetic and Fast
  Robust Geometric Predicates", DCG 18(3), 1997; ghost-simplex treatment of
  the hull as in Shewchuk's Delaunay lecture notes.

No CGAL, libigl, Geogram or TetGen source was consulted.

## 2. Specification

- Input: `count >= 4` finite points, a 64-bit seed.
- Output: `tets` (4 input indices per tet, `orient3d > 0`), `neighbors`
  (tet opposite vertex `i`, `-1` on the hull), `vertex_of` (each input maps to
  itself, or to the first inserted exact duplicate).
- Invariants: no input point lies strictly inside any tet circumsphere
  (exact insphere); all tets positively oriented; adjacency symmetric; the
  tets tile the convex hull (volumes sum to the hull volume).
- Hull handling: ghost tets `(a,b,c,INF)` close the hull, no super-tetrahedron.
- **Degeneracy rule (documented choice, no symbolic perturbation):** a tet is in
  conflict with point `p` only if `p` is *strictly* inside its circumsphere;
  a ghost tet conflicts if `p` is strictly beyond its hull face, or exactly
  on the face plane and strictly inside the face circumcircle (decided by the
  insphere of the adjacent real tet, whose sphere cuts the plane in that
  circle). Under this rule the cavity is connected and star-shaped from `p`,
  and a boundary face is never coplanar with `p`, so no flat tet is created.
  Cospherical input (grids, points on a sphere) yields *a* valid Delaunay
  tetrahedralization; which one may depend on the seed. Exact duplicates are
  merged. Input with all points coplanar returns
  `GEOMLIB_DELAUNAY3D_ERROR_DEGENERATE`.
- Insertion order: Fisher-Yates shuffle (PCG32), rounds of halving size from
  the end (minimum round 64), each round Morton-sorted by
  `geomlib_spatial_sort3`. Location: stochastic visibility walk from the last
  created tet (exhaustive fallback after `64 + 4 T` steps, never observed).

## 3. Derivation notes

No tables. insphere is evaluated on coordinates translated to the query
point, expanded along the lifted column: filter bound `32 eps * permanent`,
exact fallback with expansion arithmetic on the exact 2-component
differences. The shared `geomlib_pred_insphere` / `geomlib_pred_orient3d`
round `|p|^2` and `b-a` before their exact stage (exact only when those are
representable, e.g. small integer grids) and their exact path is ~150 us per
call, so local exact versions are used; they agree with the shared ones on
200k representable test cases and resolve 1e-30 perturbations the shared
ones cannot.

## 4. API

```c
void geomlib_delaunay3d_init(geomlib_delaunay3d *dt);
void geomlib_delaunay3d_free(geomlib_delaunay3d *dt);
int  geomlib_delaunay3d_build(const geomlib_vec3 *points, size_t count,
                              uint64_t seed, geomlib_delaunay3d *dt);
```

Codes: 0 success, 1 memory, 2 invalid, 3 degenerate (coplanar),
4 internal (topology invariant violated; not observed).

## 5. Acceptance

`tests/test_delaunay3d.cpp`: random cubes of 200/500/1000 points; all 78
integer points of `x^2+y^2+z^2 = 169` (exactly cospherical) with and without
the centre; 6^3 grid with 40 duplicates (two seeds); 8^3 anisotropic grid;
12x12 planar grid with two apexes. Each run checks brute-force exact
empty-sphere, positive orientation, adjacency, duplicate mapping, and that
tet volumes equal the `geomlib_hull3d` volume (relative 1e-9). Coplanar,
too-few, NULL and single-tet inputs. Throughput: about 100k random points in
2.2 s (single thread, -O2).

## 6. Lean target

Not yet formalized (candidate: star-shapedness of the strict conflict region).

## 7. WASM capability

Yes. Pure C11 + `fma`, no threads, deterministic for a given seed.
