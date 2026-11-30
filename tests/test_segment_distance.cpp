/*
 * Segment distance: crossing segments give zero, parallel segments give the
 * separation, and skew segments give a positive distance with valid params.
 */
#include <geomlib/geomlib_segment_distance.h>

#include <cmath>
#include <cstdio>

static int failures=0;
static void check(bool ok,const char*name)
{
    if(!ok){std::printf("FAIL %s\n",name);failures++;}
}

int main(void)
{
    geomlib_segment_distance d;
    int rc=geomlib_segment_closest_points(
        geomlib_vec3_create(-1,0,0),geomlib_vec3_create(1,0,0),
        geomlib_vec3_create(0,-1,0),geomlib_vec3_create(0,1,0),&d);
    std::printf("cross rc=%d d=%.5f s=%.2f t=%.2f\n",rc,d.distance,d.s,d.t);
    check(rc==GEOMLIB_MESH_SUCCESS && d.distance<1e-5f,"crossing segments touch");

    rc=geomlib_segment_closest_points(
        geomlib_vec3_create(0,0,0),geomlib_vec3_create(1,0,0),
        geomlib_vec3_create(0,2,0),geomlib_vec3_create(1,2,0),&d);
    std::printf("parallel rc=%d d=%.5f\n",rc,d.distance);
    check(rc==GEOMLIB_MESH_SUCCESS && std::fabs(d.distance-2.0f)<1e-4f,
          "parallel separation is 2");

    rc=geomlib_segment_closest_points(
        geomlib_vec3_create(-1,0,0),geomlib_vec3_create(1,0,0),
        geomlib_vec3_create(0,0,1),geomlib_vec3_create(0,0,3),&d);
    std::printf("skew rc=%d d=%.5f s=%.2f t=%.2f\n",rc,d.distance,d.s,d.t);
    check(rc==GEOMLIB_MESH_SUCCESS && std::fabs(d.distance-1.0f)<1e-4f &&
          d.s>=0.0f && d.s<=1.0f && d.t>=0.0f && d.t<=1.0f,
          "skew distance is 1 with valid parameters");

    /* Closest point falls on an endpoint (t clamped to 1): seg1 is the x-axis
     * [0,1]; seg2 is the vertical line x=2, y in [-1,1]. Closest pair is
     * (1,0,0) and (2,0,0), distance 1, with s=1 (endpoint of seg1), t=0.5. */
    rc=geomlib_segment_closest_points(
        geomlib_vec3_create(0,0,0),geomlib_vec3_create(1,0,0),
        geomlib_vec3_create(2,-1,0),geomlib_vec3_create(2,1,0),&d);
    std::printf("endpoint clamp rc=%d d=%.5f s=%.3f t=%.3f\n",rc,d.distance,d.s,d.t);
    check(rc==GEOMLIB_MESH_SUCCESS && std::fabs(d.distance-1.0f)<1e-4f &&
          std::fabs(d.s-1.0f)<1e-4f && std::fabs(d.t-0.5f)<1e-4f,
          "closest point clamps to a segment endpoint");

    /* Corner-to-corner: seg1 x[0,1], seg2 vertical at x=2, y in [1,3]. Closest
     * pair is (1,0,0)-(2,1,0), distance sqrt(2). */
    rc=geomlib_segment_closest_points(
        geomlib_vec3_create(0,0,0),geomlib_vec3_create(1,0,0),
        geomlib_vec3_create(2,1,0),geomlib_vec3_create(2,3,0),&d);
    std::printf("corner rc=%d d=%.5f\n",rc,d.distance);
    check(rc==GEOMLIB_MESH_SUCCESS && std::fabs(d.distance-1.41421356f)<1e-4f,
          "corner-to-corner distance is sqrt(2)");

    /* The unconstrained closest point on the infinite seg2 line lies beyond
     * seg2's far endpoint, so t must clamp to 1. seg1 = x-axis [0,1] at y=0;
     * seg2 = vertical x=0.5, y in [-2,-1]. Closest pair (0.5,0,0)-(0.5,-1,0):
     * distance 1, s=0.5, t=1. */
    rc=geomlib_segment_closest_points(
        geomlib_vec3_create(0,0,0),geomlib_vec3_create(1,0,0),
        geomlib_vec3_create(0.5f,-2,0),geomlib_vec3_create(0.5f,-1,0),&d);
    std::printf("t-clamp rc=%d d=%.5f s=%.3f t=%.3f\n",rc,d.distance,d.s,d.t);
    check(rc==GEOMLIB_MESH_SUCCESS && std::fabs(d.distance-1.0f)<1e-4f &&
          std::fabs(d.s-0.5f)<1e-4f && std::fabs(d.t-1.0f)<1e-4f,
          "t clamps to 1 when the closest point is past the far endpoint");
    if(failures!=0){std::printf("%d segment distance test(s) failed\n",failures);return 1;}
    std::printf("All segment distance tests passed\n");
    return 0;
}
