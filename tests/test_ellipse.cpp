/*
 * Ellipse: axis-aligned implicit values and containment under rotation.
 */
#include <geomlib/geomlib_ellipse.h>

#include <cmath>
#include <cstdio>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

int main(void)
{
    geomlib_vec2 o = geomlib_vec2_create(0, 0);
    double v = geomlib_ellipse_implicit(
        geomlib_vec2_create(1, 0), o, 2.0f, 1.0f, 0.0f);
    std::printf("ellipse implicit at (1,0)=%.4f\n", v);
    check(std::fabs(v - 0.25) < 1e-9, "axis-aligned implicit value");
    check(geomlib_point_in_ellipse(geomlib_vec2_create(1, 0), o, 2, 1, 0),
          "interior point");
    check(!geomlib_point_in_ellipse(geomlib_vec2_create(0, 2), o, 2, 1, 0),
          "point beyond the minor axis is outside");
    check(geomlib_point_in_ellipse(geomlib_vec2_create(2, 0), o, 2, 1, 0),
          "boundary point is inside");

    float a = (float)(3.14159265358979323846 / 4.0);
    float s = (float)(std::sqrt(2.0) / 2.0);
    check(geomlib_point_in_ellipse(
              geomlib_vec2_create(1.5f * s, 1.5f * s), o, 2, 1, a),
          "point on the rotated major axis is inside");
    check(!geomlib_point_in_ellipse(
              geomlib_vec2_create(1.5f * s, -1.5f * s), o, 2, 1, a),
          "point on the rotated minor axis is outside");

    /* Exact implicit value of a rotated ellipse: the rotation x = c*dx + s*dy
     * must be a proper rotation. At 45 degrees the point (2,0) on a (a=2,b=1)
     * ellipse has implicit value 2.5; a broken rotation (c/dx) gives 2.03125. */
    {
        double vi = geomlib_ellipse_implicit(geomlib_vec2_create(2, 0), o, 2, 1, a);
        std::printf("rotated implicit at (2,0)=%.6f expect 2.5\n", vi);
        check(std::fabs(vi - 2.5) < 1e-5, "rotated ellipse implicit value is exact");
    }
    /* Point with both dx and dy non-zero: the cross term s*dy in the rotation
     * x = c*dx + s*dy is only exercised here (the (2,0) point above has dy=0).
     * At 45 deg the point (1,1) on an (a=2,b=1) ellipse has implicit 0.5;
     * a c*dx - s*dy sign mutation gives 0.0. */
    {
        double vi = geomlib_ellipse_implicit(geomlib_vec2_create(1, 1), o, 2, 1, a);
        std::printf("rotated implicit at (1,1)=%.6f expect 0.5\n", vi);
        check(std::fabs(vi - 0.5) < 1e-5, "rotation cross term s*dy is exercised");
    }
    if (failures != 0) {
        std::printf("%d ellipse test(s) failed\n", failures);
        return 1;
    }
    std::printf("All ellipse tests passed\n");
    return 0;
}
