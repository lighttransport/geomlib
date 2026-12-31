# Contract: quality texture atlas

**Status:** implemented. The older segmentation and packing modes are described in
[wave1.md](wave1.md); they and the defaults are unchanged.

## Sources (papers only)

- Levy et al., "Least Squares Conformal Maps for Automatic Texture Atlas Generation",
  SIGGRAPH 2002 (charts, packing by shape).
- Sander et al., "Multi-Chart Geometry Images", SGP 2003 (chart growth by normals).
- Wang et al., "PartUV: Part-Based UV Unwrapping of 3D Meshes", 2025 (few charts under a
  limit on distortion; idea only, no learned parts).
- [slim.md](slim.md) for the map itself.

## Specification

**Charts** (`GEOMLIB_ATLAS_SEG_MERGE`)

- Face normals are averaged 8 times over neighbors that face the same way.
- Disks grow face by face, those closest to the mean normal first, within
  `normal_threshold`. A face joins over one edge if its third vertex is new to the chart, or
  over two edges if the third edge is. So every chart is a disk at any time, for any input.
  Charts end at boundaries, at edges of three or more faces, where the winding changes and
  between `face_labels`.
- Charts are merged, smallest first, with the neighbor that has the largest share of their
  border and the smallest crease. Two disks may merge if they meet along a single path only,
  the mean crease along it is below `crease_angle`, and the result unfolds within
  `distortion_threshold`. Pieces below 2% of the larger chart skip that trial until they
  add up to 10%.

**Map** (`GEOMLIB_PARAM_SLIM`). Every final chart is unfolded and checked: no fold, no
crossing boundary, and 99% of its area stretched less than `distortion_threshold` (the
larger of s1 and 1/s2, in the units of the surface). A chart that fails is split into two or
more disks and tried again. Single triangles always pass, so this ends.

**Packing** (`GEOMLIB_ATLAS_PACK_BITMAP`). Charts are drawn as every cell they touch and
placed largest first, at the lowest free row in the best of four turns. Cells are one texel
up to 512 texels a side, and 2, 4, ... texels beyond. `padding_pixels` is a lower bound for the free
texels between charts; half of it stays free at the border. Without `texels_per_unit` the
scale is searched to within about 1%. Charts on page p have u in [p, p + 1].

## Limits

- Charts have no seams inside, so a tube takes two charts.
- Vertices that are not welded are seams.
- Trial maps make this much slower than the other modes.

## Acceptance

`tests/test_atlas_quality.cpp`, with an independent check of the UVs
(`tests/asset_fixtures.h`): no overlap, no fold, padding kept, stretch within the limit, on
a beveled box, genus 2, a thin shell, an open scan patch and noisy blobs; fixed texel
density; several pages; labels; soups, non-manifold and degenerate input.

## Lean target

Not yet formalized. That the growth rule keeps a disk is a candidate.
