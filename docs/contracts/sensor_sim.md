# LiDAR and depth-camera simulation

1. **Bibliographic source**
   - Pinhole camera model: R. Hartley, A. Zisserman, *Multiple View Geometry in Computer Vision*, 2nd ed., 2004, ch. 6.
   - Spinning multi-beam LiDAR geometry as described in public sensor data sheets (e.g. 16/32/64-channel units: per-channel elevation, uniform azimuth steps).
   - Box–Muller transform: G. E. P. Box, M. E. Muller, "A Note on the Generation of Random Normal Deviates", Ann. Math. Stat. 1958.
   - Lambertian return intensity ∝ cos(incidence) (e.g. Kashani et al., "A Review of LIDAR Radiometric Processing", Sensors 2015).
2. **Specification**
   - Scene: a `geomlib_accel` (lightrt wide BVH or built-in BVH); rays are traced with `geomlib_accel_trace_batch` (parallel) with t ∈ [min_range, max_range].
   - Spinning LiDAR (x forward, y left, z up): beam (ring r, column c) = (cos e cos a, cos e sin a, sin e), a = offset + 2πc/H, e = explicit per-channel angle or uniform in [vmin, vmax]. Raster (solid-state): a = hfov(½ − c/(C−1)), e = vfov(½ − r/(R−1)). Depth camera (OpenCV frame): ray through pixel center ((u+½−cx)/fx, (v+½−cy)/fy, 1), normalized; depth = range·d_z.
   - Noise: for each ray index i, a PCG32 stream (seed, i): first a dropout draw (uniform < p ⇒ invalid), then range += σ·N(0,1) (Box–Muller); non-positive noisy ranges are invalid. Deterministic and independent of thread count.
   - Intensity (optional): reflectivity·|n_geo · d|, with the geometric face normal.
   - Output: per-ray range, valid flag, primitive id, sensor- and world-frame points (from the noisy range), optional intensity, and for cameras a depth image (0 = invalid).
3. **Derivation notes** — no tables or constants beyond 2π.
4. **API** — `geomlib_sensor_noise_default`, `geomlib_sensor_scan_init/free`, `geomlib_sensor_scan_valid_count`, `geomlib_lidar_spinning_direction`, `geomlib_lidar_raster_direction`, `geomlib_sensor_simulate_spinning`, `geomlib_sensor_simulate_raster`, `geomlib_sensor_simulate_depth`. See `include/geomlib/geomlib_sensor_sim.h`.
5. **Acceptance** (`tests/test_sensor_sim.cpp`) — 16×360 spinning LiDAR inside an 8×6×4 box room with a rotated pose matches analytic slab ranges (< 1e-3) and world points; head-on beams give intensity 1; short max range gives no returns; 64×1024 scan with σ = 0.02, dropout 0.1: mean error within 4 standard errors, s.d. within 2%, dropout within 0.01, bitwise identical with 1 thread; raster scan vs analytic; depth camera matches single-ray `geomlib_accel_trace_ray` per pixel (hit set identical, range/depth < 1e-5).
6. **Lean target** — none.
7. **WASM capability** — yes (built-in BVH backend, serial batches).
