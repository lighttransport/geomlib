# Contract: surface repair

**Status:** implemented.

## Sources (papers only)

- Barequet, Kumar, "Repairing CAD Models", IEEE Visualization 1997 (matching borders).
- Guéziec, Taubin, Lazarus, Horn, "Cutting and Stitching", IEEE TVCG 2001.
- Botsch, Kobbelt, "A Robust Procedure to Eliminate Degenerate Faces from Triangle Meshes",
  VMV 2001 (needles and caps).
- Barequet, Sharir, "Filling gaps in the boundary of a polyhedron", CAGD 1995, and Liepa,
  "Filling Holes in Meshes", SGP 2003 (least bending, then least area).

## Specification

For meshes that are mostly good: what is fine is not touched. Steps, in order:

1. Weld points closer than `weld`, drop repeated and degenerate faces.
2. Close gaps up to `gap`: border vertices that are each other's nearest merge halfway,
   unless they are less than three border edges apart; a border vertex next to the inside of
   another border edge splits that edge. Repeated until nothing changes, 16 rounds at most.
3. Drop faces that share no edge and only hang on others by a corner (counted as small
   parts). Detach faces from edges of three or more faces, and give every fan of a vertex its own
   vertex. If holes are to be filled, a rim that meets itself at a vertex loses the tip of one
   side, half an edge long, so that the two sides do not stay in touch there.
4. Drop parts whose bounding box is smaller than `min_part`, and hidden parts: those of which
   no sampled point sees the outside on either side.
5. Orient each part, then turn it so that it faces out: closed parts by their volume, open
   ones by rays. One-sided surfaces are cut open where faces still disagree.
6. Remove slivers, whose height is below `sliver` times their longest edge: collapse the short
   edge or flip the long one, never changing the topology.
7. Fill holes of up to `max_hole_edges`: with `geomlib_fill_holes`, and where a rim has no
   simple outline in a plane, by the triangulation of the rim that bends least. If fills
   cross faces, all rims are triangulated that way instead when that crosses less.

Lengths are fractions of the diagonal of the bounding box. The report counts parts, open
edges, edges of too many faces, faces that disagree, pinched vertices and crossing pairs.

`geomlib_repair_nonmanifold_edges` visits over-used edges in the order of their vertex
indices and detaches the last face of each until two are left, in O(n log n).

## Limits

Parts that cross stay so: see volume_repair.md. Fills may cross other faces. Rays sample, so a
part seen only through a small opening can count as hidden.

## Acceptance

`tests/test_surface_repair.cpp`: gaps, T-junctions, holes, crumbs, flipped faces, hidden parts
and inner walls give one closed part facing out; a clean mesh keeps its vertices and faces;
soups never crash and never leave an edge of three faces.

## Lean target

Not yet formalized.
