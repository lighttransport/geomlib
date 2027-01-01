# Contract: point preparation

**Status:** implemented.

## Sources (papers only)

- Hoppe, DeRose, Duchamp, McDonald, Stuetzle, "Surface Reconstruction from Unorganized
  Points", SIGGRAPH 1992 (normals from neighbors, spanning tree for their signs).
- Kerbl, Kopanas, Leimkühler, Drettakis, "3D Gaussian Splatting for Real-Time Radiance Field
  Rendering", SIGGRAPH 2023 (what a splat is).
- Huang, Yu, Chen, Geiger, Gao, "2D Gaussian Splatting for Geometrically Accurate Radiance
  Fields", SIGGRAPH 2024 (the shortest axis of a flat splat as its normal).

## Specification

`geomlib_prepare_points` makes a new cloud, ready for reconstruction:

1. Drop points that are not finite, and all but the first at the same place.
2. The spacing of a point is the root of the mean squared distance to its `neighbors` nearest.
   Twice: drop points whose spacing is more than `outlier` times the lower quartile of that of
   their neighbors, or that lie off the plane of their neighbors by more than 0.7 times their
   spacing and `outlier` times the scatter of the neighbors about it.
3. Link neighbors closer than 3 times the smaller spacing of both. Drop groups with less
   than `min_group` of the points, and groups whose neighborhoods mostly fill space instead of
   a surface while their mean spacing (geometric) is over 3 times that of the largest group.
   The largest group always stays.
4. Normals: kept if given and `normals` says so, else the direction of least spread of the
   neighbors. Where the noise is so large next to the spacing that most neighborhoods are not
   flat (scatter above 0.45 of the width), they come from a cloud averaged over cells of about
   four points, and so on until they are, and go back to all points from the nearest 4.
   Clouds of 250,000 points or more take their signs from such a cloud in any case. Signs spread by `geomlib_normal_orient` without its Euclidean spanning tree. Then, at 256
   points of each linked group, the winding numbers of the group just behind and just in front
   are added up: near 1 if the group faces out, near -1 if not. The pull of close points is
   bounded. A point whose part in that sum has the same sign for over 80 % of the places by
   weight is sure of its side. Signs spread once more from the sure points, best fitting
   neighbors first, and that result stays if neighbors then fit better.
   For single-view scans, `viewpoint` can point to a finite scanner position in the
   coordinates of the cloud. After estimation or reorientation, each linked group turns
   together if its normals have negative mean dot product with the unit directions to
   the scanner. Ties retain the existing side. For multi-view scans, `point_viewpoints`
   can point to one finite scanner position per point of the cloud; each point votes
   toward its own origin. Uniform per-point origins give the same result as `viewpoint`.
   Supplying both is an error. On multiscale clouds the vote takes place at the level
   that supplies the signs, with a coarse point using the origin of its nearest fine
   point. AUTO keeps supplied normals as given.
   Without a viewpoint, a linked group whose mean normal weighted by squared
   spacing has length above 0.75 faces the positive direction of its dominant
   axis. Exact ties favor Z, then Y, then X. Less aligned groups keep the
   winding decision.
   `disagreement` is the share of neighbor pairs on the same side of a surface, that is with
   normals within 60 degrees up to sign, whose signs differ.
5. Confidences are kept, or 1.

`geomlib_splats_to_points` turns splats into points with unsigned normals:

1. Drop splats that are not finite, fainter than `min_opacity`, longer than `max_size` times
   the diagonal of the box that holds the middle 90 % of the centers along each axis, or whose
   second axis is shorter than `min_width` times the first. Then drop floaters by steps 2 and 3
   above on the centers, with the default limits.
2. Every splat gets points in proportion to the area of the disk of its two longer axes times
   its opacity, at least 1 and at most 64, `density` for the median one, spread evenly over
   the ellipse of one standard deviation.
3. The normal is the shortest axis, averaged over the 8 nearest centers. When at least
   75% of neighbor axes agree within 30 degrees up to sign across the cloud, exclude
   neighbors outside that angle to preserve sharp rims. The confidence is the opacity
   times one minus the ratio of the shortest to the second
   axis, at least 0.05.
4. `source`, if asked for, tells the splat of each point.

`geomlib_point_spacing` gives the spacing by itself. Results do not depend on the number of
threads. C11, wasm32 safe.

## Limits

Signs can be wrong between sheets that are closer together than the points on them, and in
 sharp pockets seen by few splats. The axis convention for open sheets depends
 on the coordinate frame. Only an external cue such as a viewpoint, per-point
 scanner origins or signed normals can distinguish intended front from back. A
 dense group of outliers larger than `min_group` stays. The sign step runs on
 one thread.

## Acceptance

 `tests/test_point_prepare.cpp`: outliers go and at most 1 % of the good points with them; at
 least 99 % of normals point outward on closed shapes in every capture; floaters among splats
 go; signs right for five samples of every shape and a pocket; hills and pits get one side; same result for one and four threads; bad input is refused; per-point origins match a single viewpoint, orient rotated disconnected patches and noisy coarse-level patches, and refuse mixed or non-finite scanner inputs.

## Lean target

Not yet formalized.
