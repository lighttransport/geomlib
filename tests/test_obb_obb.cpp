/*
 * OBB-OBB: identical, separated and rotated overlap.
 */
#include <geomlib/geomlib_obb_obb.h>

#include <cmath>
#include <cstdio>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

static void axis_aligned(geomlib_obb *b, geomlib_vec3 c)
{
    b->center = c;
    b->axes[0] = geomlib_vec3_create(1, 0, 0);
    b->axes[1] = geomlib_vec3_create(0, 1, 0);
    b->axes[2] = geomlib_vec3_create(0, 0, 1);
    b->half_extents = geomlib_vec3_create(1, 1, 1);
}

int main(void)
{
    geomlib_obb a, b;
    axis_aligned(&a, geomlib_vec3_create(0, 0, 0));
    axis_aligned(&b, geomlib_vec3_create(0, 0, 0));

    int hit = geomlib_obb_obb_overlap(&a, &b);
    std::printf("obb-obb identical=%d\n", hit);
    check(hit == 1, "coincident OBBs overlap");

    axis_aligned(&b, geomlib_vec3_create(5, 0, 0));
    check(geomlib_obb_obb_overlap(&a, &b) == 0, "separated OBBs do not overlap");

    float s = (float)(std::sqrt(2.0) / 2.0);
    axis_aligned(&b, geomlib_vec3_create(0, 0, 0));
    b.axes[0] = geomlib_vec3_create(s, s, 0);
    b.axes[1] = geomlib_vec3_create(-s, s, 0);
    hit = geomlib_obb_obb_overlap(&a, &b);
    check(hit == 1, "rotated overlapping OBB is detected");

    /* Touching faces: A at origin, B shifted by exactly the sum of half
     * extents along x. The separating distance equals ra+rb, which must count
     * as overlap (d > ra+rb, strict). */
    axis_aligned(&a, geomlib_vec3_create(0, 0, 0));
    axis_aligned(&b, geomlib_vec3_create(2, 0, 0));
    check(geomlib_obb_obb_overlap(&a, &b) == 1, "touching faces overlap");
    axis_aligned(&b, geomlib_vec3_create(2.001f, 0, 0));
    check(geomlib_obb_obb_overlap(&a, &b) == 0, "a hair beyond touching is separated");

    /* Edge-edge separation: two skewed boxes whose projections overlap on all
     * six face axes but are separated by a cross (edge x edge) axis. Only the
     * 9 cross-product axes catch this, so a 12-axis (face-only) SAT would
     * wrongly report overlap. */
    {
        geomlib_obb A, B;
        A.center = geomlib_vec3_create(0, 0, 0);
        A.axes[0] = geomlib_vec3_create(-0.152964f, -0.988231f, 0.001006f);
        A.axes[1] = geomlib_vec3_create(-0.933934f, 0.144227f, -0.327057f);
        A.axes[2] = geomlib_vec3_create(0.323062f, -0.050968f, -0.945004f);
        A.half_extents = geomlib_vec3_create(1.0f, 0.3f, 0.2f);

        B.center = geomlib_vec3_create(-0.666f, 0.84f, -0.78f);
        B.axes[0] = geomlib_vec3_create(-0.496166f, -0.612357f, 0.615498f);
        B.axes[1] = geomlib_vec3_create(-0.777707f, 0.628625f, -0.001509f);
        B.axes[2] = geomlib_vec3_create(-0.385993f, -0.479425f, -0.788137f);
        B.half_extents = geomlib_vec3_create(0.8f, 0.25f, 0.9f);

        check(geomlib_obb_obb_overlap(&A, &B) == 0,
              "edge-edge separated boxes (only a cross axis separates them)");
    }
    if (failures != 0) {
        std::printf("%d OBB-OBB test(s) failed\n", failures);
        return 1;
    }
    std::printf("All OBB-OBB tests passed\n");
    return 0;
}
