# Swept volume of a rigid motion

1. **Bibliographic source**
   - K. Abdel-Malek, D. Blackmore, K. Joy, "Swept Volumes: Foundations, Perspectives, and Applications", Int. J. Shape Modeling 2006 (survey; union-of-instances definition).
   - Y. J. Kim, G. Varadhan, M. C. Lin, D. Manocha, "Fast Swept Volume Approximation of Complex Polyhedral Models", SPM 2003 (distance-field / isosurface approximation).
   - K. Shoemake, "Animating Rotation with Quaternion Curves", SIGGRAPH 1985 (slerp).
   - K. Shoemake / S. W. Shepperd, "Quaternion from rotation matrix", J. Guidance and Control 1978.
2. **Specification**
   - Inputs: closed triangle mesh (local frame), array of rigid local-to-world poses (column-major `geomlib_mat4`), voxel size, padding, max step (voxels), pose cap.
   - Field: S(x) = min_k d(T_k⁻¹x), d = signed mesh SDF (`geomlib_mesh_to_sdf`, trilinear, sampled at the same voxel size, padded); outside its domain d is replaced by the distance to the mesh AABB (a positive lower bound). S is exact outside the swept solid and negative inside.
   - Adaptive sampling: segment k→k+1 is split into n = ⌈(|Δt| + θ·(|c|+r)) / (max_step·voxel)⌉ sub-poses (linear translation, quaternion slerp), where θ is the relative rotation angle and (c, r) the local bounding sphere; this bounds the motion of every mesh point between evaluated poses by max_step voxels (default ½).
   - Grid: dense voxel-center grid over the posed AABB corners plus (padding+1) voxels; evaluated in parallel over (y,z) rows with bounding-sphere pruning (skip pose if |x − c_k| − r ≥ current min).
   - Output: zero isosurface via `geomlib_sdf_extract_surface` (marching cubes).
   - Errors: invalid inputs, or subdivision exceeding max_poses → `GEOMLIB_SWEPT_ERROR_INVALID`; grids above 5e8 voxels → `GEOMLIB_SWEPT_ERROR_MEMORY`.
3. **Derivation notes** — no tables; motion bound from |R₁x + t₁ − R₀x − t₀| ≤ |Δt| + θ|x|.
4. **API** — `geomlib_swept_volume_params_default`, `geomlib_swept_volume_sdf`, `geomlib_swept_volume_mesh`, `geomlib_swept_volume_to_vdb_sparse` (narrow band into tinyvdb `tvdb_sparse_grid` when `GEOMLIB_HAVE_TINYVDB`, else `GEOMLIB_SWEPT_ERROR_UNAVAILABLE`). The evaluation itself is pure geomlib in both configurations, so results are identical.
5. **Acceptance** (`tests/test_swept_volume.cpp`) — sphere R = 0.5 swept from x = −1 to 1 with two poses: vertices within one voxel (0.03) of the analytic capsule, volume within 2% of πR²L + 4/3πR³; sphere (r = 0.4) offset 1 from the z axis rotated by π: vertices within one voxel of half-torus ∪ end spheres, volume within 2% of Pappus π²r²·1 + 4/3πr³; single pose reproduces the mesh volume; invalid inputs rejected; tinyvdb export agrees with the analytic capsule SDF.
6. **Lean target** — none.
7. **WASM capability** — yes (serial); tinyvdb export native-only.

## Sparse path (tinyvdb)

`geomlib_swept_volume_mesh_sparse` (and `geomlib_swept_volume_mesh` when the
dense grid would exceed 5e8 cells) never allocates the bounding box:

1. The subdivided poses form one triangle soup whose faces seed
   `tvdb_mesh_to_level_set`'s narrow band of (max(padding,1)+1) voxels.
2. Through the level-set `evaluate` hook, each candidate voxel gets the exact
   S = min over poses of the local mesh SDF (the dense path's evaluator). It
   gets neither the soup's closest-face distance, which is too small inside
   the union because of buried faces and biases the contour inward, nor the
   soup's winding number, which is costly on large soups.
3. `tvdb_grid_volume_to_mesh` contours the band. Memory follows the swept
   surface.

Without `GEOMLIB_HAVE_TINYVDB` the function returns
`GEOMLIB_SWEPT_ERROR_UNAVAILABLE`.
