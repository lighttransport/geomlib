/* Swept volume tests: sphere along a line (capsule) and along a half circle
 * (half torus + sphere, Pappus). */
#include <geomlib/geomlib_swept_volume.h>

#include "test_groups.h"
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <vector>

#if defined(GEOMLIB_HAVE_TINYVDB)
#include "tinyvdb_sparse.h"
#endif

static int g_fail = 0;
TEST_GROUPS("line", "rotation", "sparse", "single");
#define CHECK(c) do { ++g_checks_run; if (!(c)) { fprintf(stderr, "FAIL %s:%d %s\n", __FILE__, __LINE__, #c); ++g_fail; } } while (0)

static const double PI = 3.14159265358979323846;

static geomlib_mat4 pose(float ang_z, float tx, float ty, float tz) {
    geomlib_mat4 m;
    memset(&m, 0, sizeof(m));
    float c = cosf(ang_z), s = sinf(ang_z);
    m.m[0] = c; m.m[1] = s; m.m[4] = -s; m.m[5] = c; m.m[10] = 1;
    m.m[12] = tx; m.m[13] = ty; m.m[14] = tz; m.m[15] = 1;
    return m;
}

static double mesh_volume(const geomlib_trimesh &m) {
    double v = 0;
    for (size_t f = 0; f < m.triangle_count; f++) {
        geomlib_vec3 a = m.vertices[m.indices[3 * f]], b = m.vertices[m.indices[3 * f + 1]],
                     c = m.vertices[m.indices[3 * f + 2]];
        v += (double)a.x * (b.y * c.z - b.z * c.y) - (double)a.y * (b.x * c.z - b.z * c.x) +
             (double)a.z * (b.x * c.y - b.y * c.x);
    }
    return fabs(v) / 6.0;
}

/* Volume of a polyhedral UV sphere is slightly below 4/3 pi R^3; use the mesh's own. */
int main(int argc, char **argv) {
    test_groups_init(argc, argv);
    const float R = 0.5f;
    geomlib_trimesh sphere;
    CHECK(geomlib_create_sphere(&sphere, R, 64, 32) == GEOMLIB_MESH_SUCCESS);
    double vs_ratio = mesh_volume(sphere) / (4.0 / 3.0 * PI * R * R * R);
    printf("sphere mesh volume ratio=%g\n", vs_ratio);

    geomlib_swept_volume_params p = geomlib_swept_volume_params_default();
    p.voxel_size = 0.03f;

    /* ---- capsule: segment (-1,0,0) -> (1,0,0) given by only two poses ---- */
    if (test_group("line")) {
        geomlib_mat4 poses[2] = {pose(0, -1, 0, 0), pose(0, 1, 0, 0)};
        geomlib_sdf sdf;
        size_t ne = 0;
        CHECK(geomlib_swept_volume_sdf(&sphere, poses, 2, &p, &sdf, &ne) == GEOMLIB_SWEPT_SUCCESS);
        printf("capsule: evaluated poses=%zu grid=%ux%ux%u\n", ne, sdf.resolution[0], sdf.resolution[1],
               sdf.resolution[2]);
        CHECK(ne >= (size_t)(2.0 / (0.5 * p.voxel_size)));
        geomlib_trimesh m;
        CHECK(geomlib_sdf_extract_surface(&sdf, &m) == GEOMLIB_MESH_SUCCESS);
        CHECK(m.triangle_count > 1000);
        float max_err = 0;
        for (size_t i = 0; i < m.vertex_count; i++) {
            geomlib_vec3 v = m.vertices[i];
            float cx = fmaxf(-1.0f, fminf(1.0f, v.x));
            float d = sqrtf((v.x - cx) * (v.x - cx) + v.y * v.y + v.z * v.z) - R;
            max_err = fmaxf(max_err, fabsf(d));
        }
        double vol = mesh_volume(m);
        double exact = PI * R * R * 2.0 + 4.0 / 3.0 * PI * R * R * R;
        printf("capsule: verts=%zu max_err=%g volume=%g exact=%g rel=%g\n", m.vertex_count, max_err, vol,
               exact, vol / exact - 1);
        CHECK(max_err < p.voxel_size);
        CHECK(fabs(vol / exact - 1) < 0.02);

#if defined(GEOMLIB_HAVE_TINYVDB)
        tvdb_sparse_grid sg;
        tvdb_sparse_grid_init(&sg);
        CHECK(geomlib_swept_volume_to_vdb_sparse(&sdf, 2 * p.voxel_size, &sg) == GEOMLIB_SWEPT_SUCCESS);
        CHECK(sg.count > 0 && sg.count < sdf.total_voxels);
        bool ok = true;
        for (size_t i = 0; i < sg.count; i += 31) {
            float wx = sg.ox + (sg.coords[i].x + 0.5f) * sg.voxel_size;
            float cx = fmaxf(-1.0f, fminf(1.0f, wx));
            float wy = sg.oy + (sg.coords[i].y + 0.5f) * sg.voxel_size;
            float wz = sg.oz + (sg.coords[i].z + 0.5f) * sg.voxel_size;
            float d = sqrtf((wx - cx) * (wx - cx) + wy * wy + wz * wz) - R;
            ok &= fabsf(d - sg.values[i]) < p.voxel_size;
        }
        CHECK(ok);
        tvdb_sparse_grid_free(&sg);
#else
        CHECK(geomlib_swept_volume_to_vdb_sparse(&sdf, 0.1f, NULL) == GEOMLIB_SWEPT_ERROR_UNAVAILABLE);
#endif
        geomlib_trimesh_free(&m);
        geomlib_sdf_free(&sdf);
    }

    /* ---- rotation: sphere of radius 0.4 centered at (1,0,0) local, rotated
     * 0..pi about z: half torus (Pappus) plus one full sphere of end caps. ---- */
    if (test_group("rotation")) {
        const float r2 = 0.4f;
        geomlib_trimesh s2;
        CHECK(geomlib_create_sphere(&s2, r2, 64, 32) == GEOMLIB_MESH_SUCCESS);
        for (size_t i = 0; i < s2.vertex_count; i++) s2.vertices[i].x += 1.0f;
        geomlib_mat4 poses[3] = {pose(0, 0, 0, 0), pose((float)PI / 2, 0, 0, 0), pose((float)PI, 0, 0, 0)};
        geomlib_trimesh m;
        CHECK(geomlib_swept_volume_mesh(&s2, poses, 3, &p, &m) == GEOMLIB_SWEPT_SUCCESS);
        double vol = mesh_volume(m);
        double exact = PI * r2 * r2 * PI * 1.0 + 4.0 / 3.0 * PI * r2 * r2 * r2;
        float max_err = 0;
        for (size_t i = 0; i < m.vertex_count; i++) {
            geomlib_vec3 v = m.vertices[i];
            /* Distance to the half-circle path of the center (y >= 0 half). */
            float d;
            if (v.y >= 0) {
                float rho = sqrtf(v.x * v.x + v.y * v.y);
                d = sqrtf((rho - 1) * (rho - 1) + v.z * v.z);
            } else {
                float d1 = sqrtf((v.x - 1) * (v.x - 1) + v.y * v.y + v.z * v.z);
                float d2 = sqrtf((v.x + 1) * (v.x + 1) + v.y * v.y + v.z * v.z);
                d = fminf(d1, d2);
            }
            max_err = fmaxf(max_err, fabsf(d - r2));
        }
        printf("half torus: verts=%zu max_err=%g volume=%g exact=%g rel=%g\n", m.vertex_count, max_err, vol,
               exact, vol / exact - 1);
        CHECK(max_err < p.voxel_size);
        CHECK(fabs(vol / exact - 1) < 0.02);
        geomlib_trimesh_free(&m);
        geomlib_trimesh_free(&s2);
    }

    /* ---- sparse (tinyvdb) path: capsule and rotation, same analytic volumes ---- */
    if (test_group("sparse")) {
        geomlib_mat4 cap[2] = {pose(0, -1, 0, 0), pose(0, 1, 0, 0)};
        geomlib_trimesh m;
        size_t ne = 0;
        int rc = geomlib_swept_volume_mesh_sparse(&sphere, cap, 2, &p, &m, &ne);
#if defined(GEOMLIB_HAVE_TINYVDB)
        CHECK(rc == GEOMLIB_SWEPT_SUCCESS);
        if (rc == GEOMLIB_SWEPT_SUCCESS) {
            double exact = (PI * R * R * 2.0 + 4.0 / 3.0 * PI * R * R * R) * vs_ratio;
            double vol = mesh_volume(m);
            float max_err = 0;
            for (size_t i = 0; i < m.vertex_count; i++) {
                geomlib_vec3 v = m.vertices[i];
                float cx = fmaxf(-1.0f, fminf(1.0f, v.x));
                float d = sqrtf((v.x - cx) * (v.x - cx) + v.y * v.y + v.z * v.z) - R;
                max_err = fmaxf(max_err, fabsf(d));
            }
            printf("sparse capsule: poses=%zu tris=%zu vol=%g exact=%g max_err=%g\n", ne,
                   m.triangle_count, vol, exact, max_err);
            CHECK(fabs(vol / exact - 1) < 0.02);
            CHECK(max_err < p.voxel_size);
            geomlib_trimesh_free(&m);
        }
        const float r2 = 0.4f;
        geomlib_trimesh s2;
        CHECK(geomlib_create_sphere(&s2, r2, 64, 32) == GEOMLIB_MESH_SUCCESS);
        for (size_t i = 0; i < s2.vertex_count; i++) s2.vertices[i].x += 1.0f;
        geomlib_mat4 rot[3] = {pose(0, 0, 0, 0), pose((float)PI / 2, 0, 0, 0), pose((float)PI, 0, 0, 0)};
        CHECK(geomlib_swept_volume_mesh_sparse(&s2, rot, 3, &p, &m, &ne) == GEOMLIB_SWEPT_SUCCESS);
        double vol = mesh_volume(m);
        double exact = (PI * r2 * r2 * PI * 1.0 + 4.0 / 3.0 * PI * r2 * r2 * r2) * vs_ratio;
        printf("sparse rotation: poses=%zu vol=%g exact=%g\n", ne, vol, exact);
        CHECK(fabs(vol / exact - 1) < 0.02);
        geomlib_trimesh_free(&m);
        geomlib_trimesh_free(&s2);

        /* Long diagonal sweep: the dense bounding grid (~1e9 cells) is
         * refused, geomlib_swept_volume_mesh falls back to the sparse path. */
        geomlib_mat4 lng[2] = {pose(0, -15, -15, -15), pose(0, 15, 15, 15)};
        geomlib_sdf big;
        CHECK(geomlib_swept_volume_sdf(&sphere, lng, 2, &p, &big, NULL) == GEOMLIB_SWEPT_ERROR_MEMORY);
        CHECK(geomlib_swept_volume_mesh(&sphere, lng, 2, &p, &m) == GEOMLIB_SWEPT_SUCCESS);
        double L = sqrt(3.0) * 30.0;
        double lexact = (PI * R * R * L + 4.0 / 3.0 * PI * R * R * R) * vs_ratio;
        double lvol = mesh_volume(m);
        printf("long sweep (sparse fallback): tris=%zu vol=%g exact=%g\n", m.triangle_count, lvol, lexact);
        CHECK(fabs(lvol / lexact - 1) < 0.02);
        geomlib_trimesh_free(&m);
#else
        (void)ne;
        CHECK(rc == GEOMLIB_SWEPT_ERROR_UNAVAILABLE);
#endif
    }

    /* ---- single pose reproduces the mesh; invalid input ---- */
    if (test_group("single")) {
        geomlib_mat4 one = pose(0, 0, 0, 0);
        geomlib_trimesh m;
        CHECK(geomlib_swept_volume_mesh(&sphere, &one, 1, &p, &m) == GEOMLIB_SWEPT_SUCCESS);
        double rel = mesh_volume(m) / mesh_volume(sphere) - 1;
        printf("single pose: rel volume=%g\n", rel);
        CHECK(fabs(rel) < 0.02);
        geomlib_trimesh_free(&m);
        geomlib_swept_volume_params bad = p;
        bad.voxel_size = 0;
        CHECK(geomlib_swept_volume_mesh(&sphere, &one, 1, &bad, &m) == GEOMLIB_SWEPT_ERROR_INVALID);
        CHECK(geomlib_swept_volume_mesh(&sphere, &one, 0, &p, &m) == GEOMLIB_SWEPT_ERROR_INVALID);
        bad = p;
        bad.max_poses = 10;
        geomlib_mat4 far2[2] = {pose(0, 0, 0, 0), pose(0, 10, 0, 0)};
        CHECK(geomlib_swept_volume_mesh(&sphere, far2, 2, &bad, &m) == GEOMLIB_SWEPT_ERROR_INVALID);
    }

    geomlib_trimesh_free(&sphere);
    test_groups_report();
    if (g_fail) { fprintf(stderr, "%d failure(s)\n", g_fail); return 1; }
    printf("test_swept_volume: all passed\n");
    return 0;
}
