# Contract: simplification of textured meshes

**Status:** implemented.

## Sources (papers only)

- Garland, Heckbert, "Simplifying Surfaces with Color and Texture using Quadric Error Metrics",
  IEEE Visualization 1998 (quadrics over position and UV together).
- Hoppe, "New Quadric Metric for Simplifying Meshes with Appearance Attributes", 1999 (seams as
  several sets of attributes per point).
- Cohen, Olano, Manocha, "Appearance-Preserving Simplification", SIGGRAPH 1998 (texture shift
  measured through the UV map).

## Specification

`geomlib_make_lods` simplifies a mesh with UVs to one or more face counts, in one run. All
levels use the texture of the input.

1. Vertices at exactly the same position are one point. An edge whose faces use different
   vertices is a seam. Input needs no welding.
2. A collapse moves a point into a neighbor. Vertices are never changed, so each level holds a
   subset of the input vertices (`source`), bit for bit, with UVs and normals.
3. Points on seams and rims only move along them, on both sides at once. Points where seams
   meet or end, and those of edges with three faces, stay. No chart, part, rim or hole goes.
4. Order: quadric error in five dimensions, UV scaled by the mean size of a texture unit on the
   surface. Outlines of charts and the mesh weigh in as lines.
5. A collapse is refused if it turns a face by more than 72 degrees or a UV triangle over; if an
   outline of a chart would pass over a vertex of another outline; or if limits are exceeded.
6. Every removed vertex stays assigned to the face that covers its UV, or is closest to it. There
   the error is the distance across the face, and the texture shift the distance along it, or
   outside the outline, in texels. Both are measured against the input, not step by step.

Only existing overlaps of UVs stay; none are added. The input must be indexed with UVs. C11,
wasm32 safe, one thread.

## Limits

Shift and error are measured at the input vertices, not between them. Charts that overlap on
purpose keep most of their outlines. Meshes with many seams stop early: see `triangle_count` of
the levels.

## Acceptance

`tests/test_decimate_textured.cpp`: the atlases of a blob, a double torus, a shell, a beveled box
and an open patch at 50, 25 and 10% of their faces have no new overlaps or flips and the same
charts; shifts stay below the limit; colors are closer than with plain simplification and UVs
looked up afterwards.

## Lean target

Not yet formalized.
