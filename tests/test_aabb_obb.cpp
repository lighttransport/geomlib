/*
 * AABB-OBB: identical boxes, separation and a rotated overlap.
 */
#include <geomlib/geomlib_aabb_obb.h>

#include <cmath>
#include <cstdio>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

int main(void)
{
    geomlib_vec3 lo = geomlib_vec3_create(0, 0, 0);
    geomlib_vec3 hi = geomlib_vec3_create(2, 2, 2);
    geomlib_obb box;
    box.center = geomlib_vec3_create(1, 1, 1);
    box.axes[0] = geomlib_vec3_create(1, 0, 0);
    box.axes[1] = geomlib_vec3_create(0, 1, 0);
    box.axes[2] = geomlib_vec3_create(0, 0, 1);
    box.half_extents = geomlib_vec3_create(1, 1, 1);

    int hit = geomlib_aabb_obb_overlap(lo, hi, &box);
    std::printf("aabb-obb identical=%d\n", hit);
    check(hit == 1, "coincident AABB and OBB overlap");

    box.center = geomlib_vec3_create(6, 1, 1);
    hit = geomlib_aabb_obb_overlap(lo, hi, &box);
    check(hit == 0, "separated boxes do not overlap");

    float s = (float)(std::sqrt(2.0) / 2.0);
    box.center = geomlib_vec3_create(1, 1, 1);
    box.axes[0] = geomlib_vec3_create(s, s, 0);
    box.axes[1] = geomlib_vec3_create(-s, s, 0);
    box.half_extents = geomlib_vec3_create(1, 0.5f, 1);
    hit = geomlib_aabb_obb_overlap(lo, hi, &box);
    check(hit == 1, "rotated overlapping box is detected");

    /* Half-extent sensitivity: the AABB [0,2]^3 has centre (1,1,1) and half
     * extent 1. An axis-aligned OBB of half extent 1 whose centre is 2.5 away
     * on x is separated (1+1 = 2 < 2.5), while at exactly 2 away it touches.
     * A wrong AABB half extent (e.g. full extent) reports the 2.5 case as
     * overlapping. */
    {
        geomlib_obb bb;
        bb.axes[0] = geomlib_vec3_create(1, 0, 0);
        bb.axes[1] = geomlib_vec3_create(0, 1, 0);
        bb.axes[2] = geomlib_vec3_create(0, 0, 1);
        bb.half_extents = geomlib_vec3_create(1, 1, 1);
        bb.center = geomlib_vec3_create(3.5f, 1, 1);
        check(geomlib_aabb_obb_overlap(lo, hi, &bb) == 0,
              "OBB 0.5 beyond touching is separated");
        bb.center = geomlib_vec3_create(3.0f, 1, 1);
        check(geomlib_aabb_obb_overlap(lo, hi, &bb) == 1,
              "OBB touching the AABB face overlaps");
    }

    /* Rotated box separated only along an edge-edge (cross) axis: the AABB is
     * [-1,1]^3 and the OBB is rotated 45 deg about x and shifted diagonally to
     * (1.4,1.4,1.4). Separation is decided by fabs(dot3(delta, cross_axis)),
     * whose y term a dot3 sign mutation changes; the axis-aligned tests above
     * never reach a cross axis. */
    {
        geomlib_vec3 lo2 = geomlib_vec3_create(-1, -1, -1), hi2 = geomlib_vec3_create(1, 1, 1);
        float s = (float)(std::sqrt(2.0) / 2.0);
        geomlib_obb ob;
        ob.axes[0] = geomlib_vec3_create(1, 0, 0);
        ob.axes[1] = geomlib_vec3_create(0, s, s);
        ob.axes[2] = geomlib_vec3_create(0, -s, s);
        ob.half_extents = geomlib_vec3_create(0.5f, 0.5f, 0.5f);
        ob.center = geomlib_vec3_create(1.4f, 1.4f, 1.4f);
        std::printf("aabb-obb diagonal=%d\n", geomlib_aabb_obb_overlap(lo2, hi2, &ob));
        check(geomlib_aabb_obb_overlap(lo2, hi2, &ob) == 0,
              "diagonally separated rotated OBB (cross axis) does not overlap");
        ob.center = geomlib_vec3_create(1.0f, 1.0f, 1.0f);
        check(geomlib_aabb_obb_overlap(lo2, hi2, &ob) == 1,
              "the same rotated OBB near the corner overlaps");
    }
    if (failures != 0) {
        std::printf("%d AABB-OBB test(s) failed\n", failures);
        return 1;
    }
    std::printf("All AABB-OBB tests passed\n");
    return 0;
}
