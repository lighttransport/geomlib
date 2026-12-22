# Contract: feature-preserving point-set processing

**Status:** implemented (Wave 3).

## Sources (papers only)

- Paris, Kopf, Lang, "A Direct Approach to Bilateral Filtering of Point Sets",
  Eurographics 2007.
- Schrapp et al., "Automatic Measurement of Individual Trees" / standard
  statistical outlier removal in point-cloud processing.

## Approach

Bilateral smoothing averages neighbouring points with weights combining
spatial Gaussian distance and normal similarity, optionally estimating normals
first. Outlier removal ranks points by mean squared k-NN distance and drops the
top `fraction`, compacting positions, normals and confidences.

Neighbours come from an exact k-d tree search (`src/geomlib_nearest.c`, shared
with normal estimation) that gives the same result as comparing all pairs,
including the order of equal distances. 100,000 points: smoothing about 4 s with
normal estimation and two iterations, outlier removal about 0.6 s.

Limits: non-finite points are rejected by smoothing and removed first by outlier
removal. Outlier removal ranks by the mean squared distance to the `k` nearest
neighbours. Until 2026-12-22 it ignored `k` and always used four.

## API / constraints

`geomlib_pointcloud_bilateral_smooth(cloud, params)` and
`geomlib_pointcloud_remove_outliers(cloud, fraction, k)`.
C11, wasm32 safe.

## Acceptance

`tests/test_pointset.cpp`: noisy plane points reduce mean |z| from 0.012 to
0.0006; a distant outlier is removed. WASM smoke denoises a point cloud.

## Lean target

Not yet formalized.
