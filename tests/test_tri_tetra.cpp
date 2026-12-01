/*
 * Triangle-tetrahedron: crossing, inside, vertex-in-triangle and separated.
 */
#include <geomlib/geomlib_tri_tetra.h>

#include <cstdio>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

int main(void)
{
    geomlib_vec3 v0 = geomlib_vec3_create(0, 0, 0);
    geomlib_vec3 v1 = geomlib_vec3_create(1, 0, 0);
    geomlib_vec3 v2 = geomlib_vec3_create(0, 1, 0);
    geomlib_vec3 v3 = geomlib_vec3_create(0, 0, 1);

    /* Triangle cutting through the tetrahedron. */
    int hit = geomlib_triangle_tetrahedron_intersect(
        geomlib_vec3_create(-1, 0.3f, 0.3f), geomlib_vec3_create(2, 0.3f, 0.3f),
        geomlib_vec3_create(-1, 0.8f, 0.3f), v0, v1, v2, v3);
    std::printf("tri-tetra crossing=%d\n", hit);
    check(hit == 1, "cutting triangle intersects");

    /* Triangle entirely inside. */
    hit = geomlib_triangle_tetrahedron_intersect(
        geomlib_vec3_create(0.1f, 0.1f, 0.1f),
        geomlib_vec3_create(0.3f, 0.1f, 0.1f),
        geomlib_vec3_create(0.1f, 0.3f, 0.1f), v0, v1, v2, v3);
    check(hit == 1, "interior triangle intersects");

    /* Tetrahedron vertex inside an external triangle: use the face x+y+z=1
     * triangle itself, which shares vertices with the solid. */
    hit = geomlib_triangle_tetrahedron_intersect(v1, v2, v3, v0, v1, v2, v3);
    check(hit == 1, "shared face intersects");

    /* Far away. */
    hit = geomlib_triangle_tetrahedron_intersect(
        geomlib_vec3_create(5, 5, 5), geomlib_vec3_create(6, 5, 5),
        geomlib_vec3_create(5, 6, 5), v0, v1, v2, v3);
    check(hit == 0, "distant triangle misses");

    /* A tetra vertex lying in a large triangle's plane, inside it: the contact
     * is decided by point_in_tri3d's barycentric denominator d00*d11-d01^2.
     * For this skewed triangle the d00*d11 form is positive while d00/d11-d01^2
     * is negative, so a * -> / mutation flips den's sign, the den>1e-14 guard
     * rejects, and the intersection is missed (1 -> 0). */
    {
        geomlib_vec3 o = geomlib_vec3_create(0, 0, 0);
        geomlib_vec3 e1 = geomlib_vec3_create(3.31f, 5.26f, 8.65f);
        geomlib_vec3 e2 = geomlib_vec3_create(7.20f, -8.22f, 7.46f);
        geomlib_vec3 n = geomlib_vec3_cross(e1, e2);
        geomlib_vec3 pv = geomlib_vec3_create(0.3f*3.31f + 0.3f*7.20f,
                                              0.3f*5.26f + 0.3f*-8.22f,
                                              0.3f*8.65f + 0.3f*7.46f);
        geomlib_vec3 t1 = geomlib_vec3_create(pv.x + n.x*0.01f, pv.y + n.y*0.01f, pv.z + n.z*0.01f);
        geomlib_vec3 t2 = geomlib_vec3_create(pv.x + n.x*0.02f, e2.x*0.1f, e2.y*0.1f);
        geomlib_vec3 t3 = geomlib_vec3_create(pv.x, pv.y + n.y*0.02f, pv.z);
        hit = geomlib_triangle_tetrahedron_intersect(o, e1, e2, pv, t1, t2, t3);
        std::printf("tri-tetra den-sensitive=%d\n", hit);
        check(hit == 1, "coplanar-inside tetra vertex intersects skewed triangle");
    }
    if (failures != 0) {
        std::printf("%d tri-tetra test(s) failed\n", failures);
        return 1;
    }
    std::printf("All tri-tetra tests passed\n");
    return 0;
}
