# Contract: volumetric repair

**Status:** implemented.

## Sources (papers only)

- Ju, Losasso, Schaefer, Warren, "Dual Contouring of Hermite Data", SIGGRAPH 2002.
- Nielson, "Dual Marching Cubes", IEEE Visualization 2004, and Schaefer, Ju, Warren,
  "Manifold Dual Contouring", IEEE TVCG 2007 (one vertex per sheet of a cell).
- Jacobson, Kavan, Sorkine-Hornung, "Robust Inside-Outside Segmentation using Generalized
  Winding Numbers", SIGGRAPH 2013.
- Portaneri, Rouxel-Labbé, Hemmer, Cohen-Steiner, Alliez, "Alpha Wrapping with an Offset",
  SIGGRAPH 2022 (what a wrap should do; the method here is another one).

## Specification

Output: a closed, oriented manifold mesh around the solid that the input means.

- **Grid.** `cells` cubes along the longest side of the bounding box. Only cells that the
  input or the output passes through are stored, in hash tables, starting from the cells of
  the input faces and following the surface.
- **Inside, by winding.** Grid points with a winding number above 0.5. Overlaps merge, holes are
  closed by the 0.5 surface. Needs faces that mostly agree.
- **Inside, by wrapping.** A ball of radius `alpha` moves in from far away without touching the
  input. A grid point is outside if it lies within `alpha` of a place of the center and sees it.
  Openings narrower than the ball are closed, winding does not matter, inner walls disappear,
  and creases sharper than the ball are filled up to its radius.
- **Automatic.** Wrap if winding numbers next to the faces are not close to whole numbers for
  more than 5% of them, or are negative.
- **Thin parts.** Where the input passes between two outside points an odd number of times (a
  sheet), or an even number with faces parallel to each other (a thin wall), both points become inside, so sheets and walls below one cell stay, one to two cells
  thick.
- **Surface.** Crossings of grid edges are intersections with the input, with the normal of the
  face there. Each sheet of a cell gets one vertex, where the planes meet best: in the
  cell, or up to half a cell beside it on sharp edges. Smooth spots move to the closest point of the input. Faces of the grid where two
  sheets would share an edge get vertices of their own, so the result is always manifold.
- **Crossing faces** are searched; their vertices back off towards the mean of their crossings.
- **Cavities** are filled unless `keep_cavities`.

Results do not depend on the number of threads.

## Limits

Details, gaps and handles below one cell can change. The tip of a corner that no grid line
passes is cut by a fraction of a cell. Vertices near their cells do not rule
out crossing faces; what is left after backing off is counted. `max_memory` bounds the
working memory, not the input.

## Acceptance

`tests/test_volume_repair.cpp`: every broken shape becomes one closed manifold part of the
right topology without crossing faces, within a cell of the visible input; a turned box keeps
sharp edges; sheets stay; soups never give an open or non-manifold mesh; threads do not
change the result; memory limits hold.

## Lean target

Not yet formalized.
