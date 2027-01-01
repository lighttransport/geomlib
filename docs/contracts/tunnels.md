# Contract: removal of tunnels

**Status:** implemented.

## Sources (papers only)

- Guskov, Wood, "Topological Noise Removal", Graphics Interface 2001.
- Erickson, Har-Peled, "Optimally Cutting a Surface into a Disk", DCG 31, 2004 (shortest loops).
- Busaryev, Cabello, Chen, Dey, Wang, "Annotating Simplices with a Homology Basis and Its
  Applications", SWAT 2012 (labels).

## Specification

`geomlib_remove_tunnels` lowers the genus by cutting along loops of edges up to `max_length`.

1. The mesh must be manifold and oriented. Open rims count as if they were capped.
2. A spanning tree of the vertices and one of the faces leave 2 edges per tunnel. They get random
   256-bit labels; all others follow, so that labels cancel out around each face. A loop whose
   labels cancel splits the surface and is never cut (wrong with chance 2^-64 per loop).
3. From every vertex, paths of up to half of `max_length` find the shortest loop that does not
   cancel. Loops are taken shortest first if they share no faces and their labels are
   independent, so that even all cuts of a round together split nothing off.
   Centers a quarter of `max_length` apart first look for any such loop within three quarters;
   vertices near a center without one are skipped, which changes no result.
   With `preserve_regular`, reserve the shortest independent loop and its adjacent faces
   without cutting if it has at least 12 vertices and its projected circularity
   (4π times vector area magnitude divided by squared length) is at least 0.85.
   Set `preserve_regular_tunnels` on the cleanup parameters to use this rule in mesh
   cleanup or point and splat reconstruction. It defaults to false.
   For explicit protection, supply a borrowed array of finite, ordered mesh-space
   boxes in `protected_regions` with `protected_region_count`. The tunnel pass
   skips a cut if any incident triangle of the loop overlaps a box. The moved
   rim vertices and cap vertices stay within the one-ring, so they are covered.
   Enclose the whole handle to cover alternate cuts. A box that overlaps only an
   empty corner of the loop's bounding box does not protect it. Other cleanup
   and remeshing stages can still change it.
4. Both sides of a cut are capped with the triangulation of least bending, and their rims move
   apart by 0.2 of the way to their neighbors. If a cap crosses a face, 0.5 and 0.05 are tried;
   then the place is avoided and counted in `blocked`.
5. Rounds follow until nothing is found.

Every cut removes one tunnel, by cutting a handle off or by filling a hole, whichever loop is
shorter. Only vertices on the loops move. The number of parts and rims stays. Results do not
depend on the number of threads. C11, wasm32 safe.

## Limits

Lengths follow edges, which is up to a fifth longer than the true girth. The circularity
heuristic can protect round noise or miss intentional slots. Caps leave shallow pits. Loops of over 512
vertices stay.

## Acceptance

 `tests/test_tunnels.cpp`: a ball with 50 small rings on it, half with thin tubes and half with
 narrow holes, returns to genus 0; a torus keeps its hole until loops around its tube are
 allowed; vertices elsewhere stay to the bit; no crossings; rims stay; same result for one and
 four threads; bad input is refused; protection boxes cover adjacent handles, irregular slots
 and later remeshing, and empty bounding-box corners do not protect.

## Lean target

Not yet formalized.
