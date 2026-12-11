/* TSDF fusion tests: analytic sphere depth maps from several poses. */
#include <geomlib/geomlib_tsdf.h>

#include <math.h>
#include <stdio.h>
#include <string.h>
#include <vector>

#if defined(GEOMLIB_HAVE_TINYVDB)
#include "tinyvdb_sparse.h"
#endif

static int g_fail = 0;
#define CHECK(c) do { if (!(c)) { fprintf(stderr, "FAIL %s:%d %s\n", __FILE__, __LINE__, #c); ++g_fail; } } while (0)

static const float R = 0.5f;
static const geomlib_vec3 C = {0.1f, -0.05f, 0.02f};

static geomlib_vec3 sub(geomlib_vec3 a, geomlib_vec3 b) { return {a.x - b.x, a.y - b.y, a.z - b.z}; }
static geomlib_vec3 cross(geomlib_vec3 a, geomlib_vec3 b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}
static float dot(geomlib_vec3 a, geomlib_vec3 b) { return a.x * b.x + a.y * b.y + a.z * b.z; }
static geomlib_vec3 norm(geomlib_vec3 a) {
    float l = sqrtf(dot(a, a));
    return {a.x / l, a.y / l, a.z / l};
}

/* OpenCV camera (x right, y down, z forward) looking from eye at target. */
static geomlib_mat4 look_at(geomlib_vec3 eye, geomlib_vec3 target, geomlib_vec3 up) {
    geomlib_vec3 z = norm(sub(target, eye));
    geomlib_vec3 x = norm(cross(z, up));
    geomlib_vec3 y = cross(z, x);
    geomlib_mat4 m;
    memset(&m, 0, sizeof(m));
    m.m[0] = x.x; m.m[1] = x.y; m.m[2] = x.z;
    m.m[4] = y.x; m.m[5] = y.y; m.m[6] = y.z;
    m.m[8] = z.x; m.m[9] = z.y; m.m[10] = z.z;
    m.m[12] = eye.x; m.m[13] = eye.y; m.m[14] = eye.z; m.m[15] = 1.0f;
    return m;
}

/* Depth (camera z) of the analytic sphere at each pixel center; 0 = miss. */
static void render(const geomlib_tsdf_intrinsics &in, const geomlib_mat4 &m, std::vector<float> &depth) {
    depth.assign((size_t)in.width * in.height, 0.0f);
    geomlib_vec3 eye = {m.m[12], m.m[13], m.m[14]};
    for (uint32_t v = 0; v < in.height; v++)
        for (uint32_t u = 0; u < in.width; u++) {
            float rx = ((float)u + 0.5f - in.cx) / in.fx, ry = ((float)v + 0.5f - in.cy) / in.fy;
            geomlib_vec3 d = {m.m[0] * rx + m.m[4] * ry + m.m[8], m.m[1] * rx + m.m[5] * ry + m.m[9],
                              m.m[2] * rx + m.m[6] * ry + m.m[10]};
            /* |eye + s d - C|^2 = R^2, s = camera z since d has unit z component. */
            geomlib_vec3 oc = sub(eye, C);
            double a = dot(d, d), b = 2.0 * dot(oc, d), c = dot(oc, oc) - R * R;
            double disc = b * b - 4 * a * c;
            if (disc < 0) continue;
            double s = (-b - sqrt(disc)) / (2 * a);
            if (s > 0) depth[(size_t)v * in.width + u] = (float)s;
        }
}

int main() {
    geomlib_tsdf_intrinsics in = {200.0f, 200.0f, 80.0f, 60.0f, 160, 120};
    const float vs = 0.02f;
    geomlib_tsdf_params p = geomlib_tsdf_params_default();
    p.voxel_size = vs;
    p.truncation = 4 * vs;
    p.max_weight = 50.0f;

    const geomlib_vec3 eyes[] = {{2, 0, 0}, {-2, 0, 0}, {0, 2, 0.1f}, {0, -2, 0.1f}, {0.1f, 0.2f, 2},
                                 {0.1f, 0.2f, -2}, {1.4f, 1.4f, 0.5f}, {-1.4f, -1.2f, -0.6f}};
    std::vector<geomlib_mat4> poses;
    for (const geomlib_vec3 &e : eyes) {
        geomlib_vec3 eye = {e.x + C.x, e.y + C.y, e.z + C.z};
        geomlib_vec3 up = fabsf(e.z) > 1.5f ? geomlib_vec3{0, 1, 0} : geomlib_vec3{0, 0, 1};
        poses.push_back(look_at(eye, C, up));
    }

    for (int mode = 0; mode < 2; mode++) {
        geomlib_tsdf_params pm = p;
        if (mode == 1) {
            pm.use_bounds = true;
            pm.dense = true;
            pm.bounds.min = {C.x - 0.7f, C.y - 0.7f, C.z - 0.7f};
            pm.bounds.max = {C.x + 0.7f, C.y + 0.7f, C.z + 0.7f};
        }
        geomlib_tsdf t;
        CHECK(geomlib_tsdf_init(&t, &pm) == GEOMLIB_TSDF_SUCCESS);
        std::vector<float> depth;
        for (const geomlib_mat4 &m : poses) {
            render(in, m, depth);
            CHECK(geomlib_tsdf_integrate(&t, &in, &m, depth.data()) == GEOMLIB_TSDF_SUCCESS);
        }
        CHECK(t.block_count > 0);
        if (mode == 0) {
            /* Sparse: memory near surface only (sphere shell vs. full bbox). */
            size_t dense_blocks = (size_t)pow(ceil(1.2 / (vs * 8)) + 1, 3);
            printf("sparse blocks=%zu (bbox would be ~%zu)\n", t.block_count, dense_blocks);
            CHECK(t.block_count < dense_blocks);
        }

        geomlib_trimesh mesh;
        CHECK(geomlib_tsdf_extract_mesh(&t, 1.0f, &mesh) == GEOMLIB_TSDF_SUCCESS);
        CHECK(mesh.triangle_count > 1000);
        float max_err = 0.0f;
        double mean = 0.0;
        for (size_t i = 0; i < mesh.vertex_count; i++) {
            float e = fabsf(sqrtf(dot(sub(mesh.vertices[i], C), sub(mesh.vertices[i], C))) - R);
            if (e > max_err) max_err = e;
            mean += e;
        }
        mean /= mesh.vertex_count ? (double)mesh.vertex_count : 1.0;
        printf("mode %d: blocks=%zu verts=%zu tris=%zu max_err=%g mean_err=%g (voxel %g)\n", mode,
               t.block_count, mesh.vertex_count, mesh.triangle_count, max_err, mean, vs);
        CHECK(max_err <= vs);
        CHECK(mean <= 0.25 * vs);

        /* Sparse (tinyvdb) extraction: same accuracy, comparable size. */
        geomlib_trimesh sm;
        memset(&sm, 0, sizeof(sm));
        int sr = geomlib_tsdf_extract_mesh_sparse(&t, 1.0f, &sm);
#if defined(GEOMLIB_HAVE_TINYVDB)
        CHECK(sr == GEOMLIB_TSDF_SUCCESS);
        if (sr == GEOMLIB_TSDF_SUCCESS) {
            float smax = 0.0f;
            double smean = 0.0;
            for (size_t i = 0; i < sm.vertex_count; i++) {
                float e = fabsf(sqrtf(dot(sub(sm.vertices[i], C), sub(sm.vertices[i], C))) - R);
                if (e > smax) smax = e;
                smean += e;
            }
            smean /= sm.vertex_count ? (double)sm.vertex_count : 1.0;
            double sa = 0, da = 0;
            for (size_t f = 0; f < sm.triangle_count; f++) {
                geomlib_vec3 a = sm.vertices[sm.indices[3*f]], b = sm.vertices[sm.indices[3*f+1]], c = sm.vertices[sm.indices[3*f+2]];
                sa += 0.5 * geomlib_vec3_length(geomlib_vec3_cross(sub(b, a), sub(c, a)));
            }
            for (size_t f = 0; f < mesh.triangle_count; f++) {
                geomlib_vec3 a = mesh.vertices[mesh.indices[3*f]], b = mesh.vertices[mesh.indices[3*f+1]], c = mesh.vertices[mesh.indices[3*f+2]];
                da += 0.5 * geomlib_vec3_length(geomlib_vec3_cross(sub(b, a), sub(c, a)));
            }
            printf("mode %d sparse: verts=%zu tris=%zu max_err=%g mean_err=%g area=%g (dense %g)\n", mode,
                   sm.vertex_count, sm.triangle_count, smax, smean, sa, da);
            CHECK(smax <= vs);
            CHECK(smean <= 0.25 * vs);
            /* Triangulations differ between the MC implementations; the
             * surface (area) must not. */
            CHECK(fabs(sa / da - 1.0) < 0.02);
        }
#else
        CHECK(sr == GEOMLIB_TSDF_ERROR_UNAVAILABLE);
#endif

#if defined(GEOMLIB_HAVE_TINYVDB)
        if (mode == 0) {
            /* A second observation 20 units away: the dense box (~1e9 voxels)
             * is refused and extract_mesh falls back to the sparse path. */
            geomlib_tsdf far;
            CHECK(geomlib_tsdf_init(&far, &pm) == GEOMLIB_TSDF_SUCCESS);
            std::vector<float> dimg;
            for (int rep = 0; rep < 2; rep++)
                for (const geomlib_mat4 &m0 : poses) {
                    geomlib_mat4 m = m0;
                    m.m[12] += 20.0f * rep; m.m[13] += 20.0f * rep; m.m[14] += 20.0f * rep;
                    render(in, m0, dimg);
                    CHECK(geomlib_tsdf_integrate(&far, &in, &m, dimg.data()) == GEOMLIB_TSDF_SUCCESS);
                }
            geomlib_sdf big;
            CHECK(geomlib_tsdf_to_sdf(&far, 1.0f, &big, NULL) == GEOMLIB_TSDF_ERROR_MEMORY);
            geomlib_trimesh fm;
            CHECK(geomlib_tsdf_extract_mesh(&far, 1.0f, &fm) == GEOMLIB_TSDF_SUCCESS);
            printf("far pair (sparse fallback): tris=%zu (one sphere %zu)\n", fm.triangle_count,
                   sm.triangle_count);
            CHECK(fm.triangle_count == 2 * sm.triangle_count);
            geomlib_trimesh_free(&fm);
            geomlib_tsdf_free(&far);
        }
#endif
        if (sm.vertices) geomlib_trimesh_free(&sm);
        /* Ray cast from outside toward the center. */
        geomlib_vec3 o = {C.x + 1.5f, C.y + 0.1f, C.z - 0.05f};
        geomlib_vec3 d = sub(C, o);
        float th = 0;
        geomlib_vec3 hp, hn;
        CHECK(geomlib_tsdf_raycast(&t, o, d, 5.0f, 1.0f, &th, &hp, &hn));
        float re = fabsf(sqrtf(dot(sub(hp, C), sub(hp, C))) - R);
        geomlib_vec3 en = norm(sub(hp, C));
        printf("raycast t=%g radial_err=%g normal_dot=%g\n", th, re, dot(hn, en));
        CHECK(re < 0.5f * vs);
        CHECK(dot(hn, en) > 0.98f);
        /* A ray that misses. */
        geomlib_vec3 o2 = {C.x + 1.5f, C.y + 2.0f, C.z};
        CHECK(!geomlib_tsdf_raycast(&t, o2, geomlib_vec3{-1, 0, 0}, 5.0f, 1.0f, NULL, NULL, NULL));

        /* Inside the sphere, observed voxels near the surface are negative. */
        float val;
        geomlib_vec3 inner = {C.x + R - 1.5f * vs, C.y, C.z};
        CHECK(geomlib_tsdf_sample(&t, inner, 1.0f, &val) && val < 0.0f);

#if defined(GEOMLIB_HAVE_TINYVDB)
        tvdb_sparse_grid sg;
        tvdb_sparse_grid_init(&sg);
        CHECK(geomlib_tsdf_to_vdb_sparse(&t, 1.0f, &sg) == GEOMLIB_TSDF_SUCCESS);
        CHECK(sg.count > 0);
        bool agree = true;
        for (size_t i = 0; i < sg.count; i += 97) {
            float v2, w2;
            agree &= geomlib_tsdf_get_voxel(&t, sg.coords[i].x, sg.coords[i].y, sg.coords[i].z, &v2, &w2) &&
                     v2 == sg.values[i];
        }
        CHECK(agree);
        tvdb_sparse_grid_free(&sg);
#else
        CHECK(geomlib_tsdf_to_vdb_sparse(&t, 1.0f, NULL) == GEOMLIB_TSDF_ERROR_UNAVAILABLE);
#endif
        geomlib_trimesh_free(&mesh);
        geomlib_tsdf_free(&t);
    }

    /* Invalid parameters. */
    geomlib_tsdf t;
    geomlib_tsdf_params bad = p;
    bad.voxel_size = 0;
    CHECK(geomlib_tsdf_init(&t, &bad) == GEOMLIB_TSDF_ERROR_INVALID);
    bad = p;
    bad.dense = true;
    CHECK(geomlib_tsdf_init(&t, &bad) == GEOMLIB_TSDF_ERROR_INVALID);
    CHECK(geomlib_tsdf_init(&t, &p) == GEOMLIB_TSDF_SUCCESS);
    geomlib_trimesh empty;
    CHECK(geomlib_tsdf_extract_mesh(&t, 1.0f, &empty) == GEOMLIB_TSDF_SUCCESS && empty.triangle_count == 0);
    geomlib_trimesh_free(&empty);
    geomlib_tsdf_free(&t);

    if (g_fail) { fprintf(stderr, "%d failure(s)\n", g_fail); return 1; }
    printf("test_tsdf: all passed\n");
    return 0;
}
