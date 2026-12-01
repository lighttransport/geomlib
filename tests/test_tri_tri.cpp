/*
 * Triangle-triangle intersection: coplanar crossing segment, disjoint case
 * and perpendicular case.
 */
#include <geomlib/geomlib_tri_tri.h>

#include <cmath>
#include <cstdio>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

int main(void)
{
    geomlib_vec3 a0 = geomlib_vec3_create(-1, -1, 0);
    geomlib_vec3 a1 = geomlib_vec3_create(1, -1, 0);
    geomlib_vec3 a2 = geomlib_vec3_create(0, 1, 0);
    geomlib_vec3 b0 = geomlib_vec3_create(-1, 1, 0);
    geomlib_vec3 b1 = geomlib_vec3_create(1, 1, 0);
    geomlib_vec3 b2 = geomlib_vec3_create(0, -1, 0);

    geomlib_tri_tri_result r = geomlib_triangle_intersection(a0, a1, a2, b0, b1, b2);
    std::printf("tri tri hit=%d seg=(%.3f,%.3f)-(%.3f,%.3f)\n",
                r.intersects, r.p0.x, r.p0.y, r.p1.x, r.p1.y);
    float ylo = r.p0.y < r.p1.y ? r.p0.y : r.p1.y;
    float yhi = r.p0.y < r.p1.y ? r.p1.y : r.p0.y;
    check(r.intersects == 1 &&
          std::fabs(r.p0.x) < 1e-3f && std::fabs(r.p1.x) < 1e-3f &&
          std::fabs(ylo + 1.0f) < 1e-3f && std::fabs(yhi - 1.0f) < 1e-3f,
          "coplanar crossing triangles intersect");
    check(std::fabs(r.p0.z) < 1e-4f && std::fabs(r.p1.z) < 1e-4f,
          "segment lies in the plane");

    geomlib_vec3 up = geomlib_vec3_create(0, 0, 5);
    r = geomlib_triangle_intersection(
        a0, a1, a2,
        geomlib_vec3_add(b0, up), geomlib_vec3_add(b1, up),
        geomlib_vec3_add(b2, up));
    check(r.intersects == 0, "disjoint triangles do not intersect");

    r = geomlib_triangle_intersection(
        a0, a1, a2,
        geomlib_vec3_create(0, -2, -2), geomlib_vec3_create(0, -2, 2),
        geomlib_vec3_create(0, 2, 0));
    std::printf("tri tri perp hit=%d\n", r.intersects);
    check(r.intersects == 1, "perpendicular triangles intersect");

    /* Tilted planes not through the origin: the plane constant dot3(nA,A[0])
     * uses the y term, which the coplanar z=0 triangles above leave zero. The
     * exact intersection segment pins the correct dot product. */
    r = geomlib_triangle_intersection(
        geomlib_vec3_create(0, 1, 0), geomlib_vec3_create(2, 1, 1),
        geomlib_vec3_create(0, 3, 1),
        geomlib_vec3_create(1, 0.5f, -0.5f), geomlib_vec3_create(1, 2.5f, 0.5f),
        geomlib_vec3_create(1.5f, 1.5f, 2));
    std::printf("tri tri tilted hit=%d p1=(%.3f,%.3f,%.3f)\n",
                r.intersects, r.p1.x, r.p1.y, r.p1.z);
    check(r.intersects == 1 &&
          std::fabs(r.p1.x - 1.214f) < 2e-3f &&
          std::fabs(r.p1.y - 1.786f) < 2e-3f &&
          std::fabs(r.p1.z - 1.000f) < 2e-3f,
          "tilted-plane intersection segment endpoint is correct");

    if (failures != 0) {
        std::printf("%d tri-tri test(s) failed\n", failures);
        return 1;
    }
    std::printf("All tri-tri tests passed\n");
    return 0;
}
