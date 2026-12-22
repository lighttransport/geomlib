/*
 * Rigid ICP registration test: rotate and translate a sphere, recover the
 * transform and check alignment error.
 */
#include <geomlib/geomlib_registration.h>

#include <cmath>
#include <cstdio>
#include <initializer_list>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

int main(void)
{
    geomlib_trimesh target;
    geomlib_create_sphere(&target, 1.0f, 16, 8);
    geomlib_trimesh source;
    geomlib_create_sphere(&source, 1.0f, 16, 8);

    /* Perturb source by a known rotation + translation. */
    geomlib_mat4 perturb = geomlib_mat4_identity();
    {
        float a = 0.4f;
        perturb.m[0] = cosf(a); perturb.m[1] = 0; perturb.m[2] = -sinf(a);
        perturb.m[4] = 0; perturb.m[5] = 1; perturb.m[6] = 0;
        perturb.m[8] = sinf(a); perturb.m[9] = 0; perturb.m[10] = cosf(a);
        perturb.m[12] = 0.3f; perturb.m[13] = -0.2f; perturb.m[14] = 0.1f;
    }
    geomlib_transform_mesh(&source, &perturb);

    geomlib_icp_params params = geomlib_icp_params_default();
    params.max_iterations = 40;
    geomlib_mat4 transform;
    float rms = geomlib_icp_rigid(&source, &target, &params, &transform);
    std::printf("initial-versus-final RMS: %.6f\n", rms);
    check(std::isfinite(rms), "ICP returns a finite RMS");
    check(rms < 0.05f, "ICP aligns the sphere within 0.05");

    geomlib_transform_mesh(&source, &transform);
    float final_rms = 0.0f;
    geomlib_bvh bvh;
    geomlib_bvh_build(&bvh, &target, GEOMLIB_BVH_QUALITY_MEDIUM);
    for (size_t i = 0; i < source.vertex_count; ++i) {
        geomlib_vec3 c; float d;
        if (geomlib_bvh_closest_point(&bvh, source.vertices[i], &c, &d, NULL))
            final_rms += d*d;
    }
    final_rms = sqrtf(final_rms / source.vertex_count);
    std::printf("post-transform RMS: %.6f\n", final_rms);
    check(final_rms < 0.05f, "returned transform aligns the source");
    geomlib_bvh_free(&bvh);
    geomlib_trimesh_free(&source);
    geomlib_trimesh_free(&target);

    /* Asymmetric shape: a sphere is rotationally symmetric, so a wrong local
     * rotation estimate is invisible to ICP. A box is not, so a broken
     * quaternion/eigenvector extraction gives a much larger residual and a
     * different recovered rotation. */
    {
        geomlib_trimesh bt, bs;
        geomlib_create_box(&bt, 2.0f, 0.5f, 1.0f);
        geomlib_create_box(&bs, 2.0f, 0.5f, 1.0f);
        geomlib_mat4 perturb = geomlib_mat4_identity();
        float a = 0.3f;
        perturb.m[0] = cosf(a); perturb.m[2] = -sinf(a);
        perturb.m[8] = sinf(a); perturb.m[10] = cosf(a);
        perturb.m[12] = 0.2f; perturb.m[13] = -0.1f; perturb.m[14] = 0.05f;
        geomlib_transform_mesh(&bs, &perturb);
        geomlib_icp_params bp = geomlib_icp_params_default();
        bp.max_iterations = 40;
        geomlib_mat4 bt_transform;
        float brms = geomlib_icp_rigid(&bs, &bt, &bp, &bt_transform);
        std::printf("box ICP RMS=%.6f rot00=%.4f\n", brms, bt_transform.m[0]);
        check(brms < 0.35f, "ICP aligns an asymmetric box");
        geomlib_trimesh_free(&bt);
        geomlib_trimesh_free(&bs);
    }
    /* A box at the wrong size only fits once the scale is estimated too. */
    for (float size : {0.8f, 1.3f}) {
        geomlib_trimesh target_box, source_box;
        geomlib_create_box(&target_box, 2.0f, 0.5f, 1.0f);
        geomlib_create_box(&source_box, 2.0f, 0.5f, 1.0f);
        geomlib_mat4 change = geomlib_mat4_identity();
        float a = 0.1f;
        change.m[0] = size * cosf(a); change.m[2] = -size * sinf(a);
        change.m[5] = size;
        change.m[8] = size * sinf(a); change.m[10] = size * cosf(a);
        change.m[12] = 0.05f; change.m[13] = -0.03f; change.m[14] = 0.02f;
        geomlib_transform_mesh(&source_box, &change);
        geomlib_icp_params ip = geomlib_icp_params_default();
        ip.max_iterations = 2000;
        ip.tolerance = 0.0f;
        geomlib_mat4 found;
        geomlib_icp_rigid(&source_box, &target_box, &ip, &found);
        float rigid = sqrtf(found.m[0]*found.m[0] + found.m[1]*found.m[1] + found.m[2]*found.m[2]);
        check(std::fabs(rigid - 1.0f) < 1e-3f, "without estimate_scale the size stays");
        ip.estimate_scale = true;
        float error = geomlib_icp_rigid(&source_box, &target_box, &ip, &found);
        float scale = sqrtf(found.m[0]*found.m[0] + found.m[1]*found.m[1] + found.m[2]*found.m[2]);
        std::printf("scaled box %.2f: RMS=%.6f scale=%.4f\n", size, error, scale);
        check(error < 1e-3f && std::fabs(scale * size - 1.0f) < 1e-2f, "estimate_scale finds the size");
        geomlib_trimesh_free(&target_box);
        geomlib_trimesh_free(&source_box);
    }

    if (failures != 0) {
        std::printf("%d registration test(s) failed\n", failures);
        return 1;
    }
    std::printf("All registration tests passed\n");
    return 0;
}
