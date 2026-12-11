# TSDF fusion (voxel-hashed)

1. **Bibliographic source**
   - B. Curless, M. Levoy, "A Volumetric Method for Building Complex Models from Range Images", SIGGRAPH 1996.
   - R. A. Newcombe et al., "KinectFusion: Real-Time Dense Surface Mapping and Tracking", ISMAR 2011.
   - M. Niessner et al., "Real-time 3D Reconstruction at Scale using Voxel Hashing", ACM TOG (SIGGRAPH Asia) 2013 (block hashing).
   - W. E. Lorensen, H. E. Cline, "Marching Cubes", SIGGRAPH 1987 (extraction, reused from `geomlib_sdf`).
2. **Specification**
   - Inputs: pinhole intrinsics (fx, fy, cx, cy, width, height), camera-to-world rigid pose (column-major `geomlib_mat4`, OpenCV camera frame: x right, y down, z forward), row-major float depth image holding camera-frame z (<= 0 or non-finite = no data), voxel size, truncation μ, max weight, optional max depth.
   - Voxel (i,j,k) center = ((i,j,k)+0.5)·voxel_size. Voxels are grouped in 8³ blocks found through an open-addressing spatial hash; blocks are allocated only along each pixel ray in z ∈ [d−μ, d+μ] (memory ∝ observed surface). Bounded mode clips blocks/voxels to an AABB; dense mode pre-allocates every block in the AABB and visits all of them each frame.
   - Update (projective, per voxel): project the voxel center with nearest-pixel lookup; sdf = d − z_cam; skip if sdf < −μ; tsdf = min(sdf, μ); running average D ← (W·D + tsdf)/(W+1), W ← min(W+1, W_max). Stored values are metric.
   - Integration is parallel over touched blocks (`geomlib_parallel_for`); each voxel belongs to exactly one block, so writes are disjoint.
   - Mesh extraction: copy blocks to a dense `geomlib_sdf` over their bounds (unobserved = +μ), run `geomlib_sdf_to_mesh`, then drop every triangle whose cell (identified by its centroid) has any corner with weight < min_weight, so no surface appears at observed/unobserved boundaries.
   - Ray cast: march with step max(½·voxel, ½·tsdf) through trilinear samples whose 8 corners are observed; return the first + → − crossing by linear interpolation, normal = normalized central-difference gradient.
   - Degeneracies: invalid parameters / non-finite pose → `GEOMLIB_TSDF_ERROR_INVALID`; empty volume extracts an empty mesh.
3. **Derivation notes** — No tables; marching-cubes tables are those already in `geomlib_sdf`. Hash: multiplicative xor of block coordinates (Teschner et al. 2003 primes) followed by an integer finalizer.
4. **API** — `geomlib_tsdf_params_default`, `geomlib_tsdf_init/free`, `geomlib_tsdf_integrate`, `geomlib_tsdf_get_voxel`, `geomlib_tsdf_sample`, `geomlib_tsdf_raycast`, `geomlib_tsdf_bounds`, `geomlib_tsdf_to_sdf`, `geomlib_tsdf_extract_mesh`, `geomlib_tsdf_to_vdb_sparse` (tinyvdb `tvdb_sparse_grid` export, only with `GEOMLIB_HAVE_TINYVDB`, else `GEOMLIB_TSDF_ERROR_UNAVAILABLE`). See `include/geomlib/geomlib_tsdf.h`.
5. **Acceptance** (`tests/test_tsdf.cpp`) — eight analytic depth maps (160×120) of a sphere R = 0.5; voxel 0.02, μ = 4 voxels: every extracted vertex within 1 voxel of the sphere, mean error < ¼ voxel, in both sparse and dense-bounded modes; sparse block count below the bounding-box count; ray cast hits within ½ voxel with normal·exact > 0.98; a missing ray reports no hit; tinyvdb export matches voxel lookups.
6. **Lean target** — none (numerical fusion); the running average is a convex combination, bounded by ±μ.
7. **WASM capability** — yes (serial `geomlib_parallel_for`); the tinyvdb export is native-only unless tinyvdb is built for WASM.

## Sparse extraction (tinyvdb)

`geomlib_tsdf_extract_mesh_sparse` builds a standard float 5/4/3 tinyvdb tree
from the observed voxels, using the transform "index i at i * voxel_size",
and contours it with `tvdb_grid_volume_to_mesh`. Unobserved space is the
+truncation background. Vertices are shifted by +0.5 voxel to the TSDF
voxel-center convention. Triangles whose cell touches an unobserved voxel are
dropped, as on the dense path.

`geomlib_tsdf_extract_mesh` falls back to this path when the dense bounding
box exceeds 4e8 voxels. Accuracy is the same as the dense path, but the
triangulation differs between the two marching-cubes implementations, so
triangle counts are not comparable; surface area agrees within 1%. Without
`GEOMLIB_HAVE_TINYVDB` the function returns `GEOMLIB_TSDF_ERROR_UNAVAILABLE`.
