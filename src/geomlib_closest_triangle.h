/* Private inline kernel shared by scalar queries and BVH leaves. */
#ifndef GEOMLIB_CLOSEST_TRIANGLE_H
#define GEOMLIB_CLOSEST_TRIANGLE_H
#include "geomlib/geomlib_linalg.h"
#include <float.h>

static inline geomlib_vec3 cp_add(geomlib_vec3 va, geomlib_vec3 vb) {
    geomlib_vec3 v;
    v.x = va.x + vb.x;
    v.y = va.y + vb.y;
    v.z = va.z + vb.z;
    return v;
}

static inline geomlib_vec3 cp_sub(geomlib_vec3 va, geomlib_vec3 vb) {
    geomlib_vec3 v;
    v.x = va.x - vb.x;
    v.y = va.y - vb.y;
    v.z = va.z - vb.z;
    return v;
}

static inline geomlib_vec3 cp_mul(geomlib_vec3 v, float s) {
    geomlib_vec3 result;
    result.x = v.x * s;
    result.y = v.y * s;
    result.z = v.z * s;
    return result;
}

static inline float cp_dot(geomlib_vec3 va, geomlib_vec3 vb) {
    return va.x * vb.x + va.y * vb.y + va.z * vb.z;
}

static inline geomlib_vec3 cp_triangle(
    geomlib_vec3 p,
    geomlib_vec3 a,
    geomlib_vec3 b,
    geomlib_vec3 c
) {
    /* Explicit closest projection onto the three edges and the triangle plane,
     * in extended precision. The Voronoi-region d*d determinants cancel to zero
     * in float on long thin (needle) triangles, collapsing the answer to a
     * vertex; evaluating the same candidates directly has no such cancellation. */
    long double ax = a.x, ay = a.y, az = a.z;
    long double abx = (long double)b.x - ax, aby = (long double)b.y - ay, abz = (long double)b.z - az;
    long double acx = (long double)c.x - ax, acy = (long double)c.y - ay, acz = (long double)c.z - az;
    long double apx = (long double)p.x - ax, apy = (long double)p.y - ay, apz = (long double)p.z - az;
    double best2 = DBL_MAX;
    geomlib_vec3 best = a;
    long double bp = (long double)p.x, bq = (long double)p.y, br = (long double)p.z;
#define CP_CONSIDER(cx, cy, cz) do { \
        long double _x = (cx), _y = (cy), _z = (cz); \
        long double _dx = bp - _x, _dy = bq - _y, _dz = br - _z; \
        double _dd = (double)(_dx * _dx + _dy * _dy + _dz * _dz); \
        if (_dd < best2) { \
            best2 = _dd; \
            best.x = (float)_x; best.y = (float)_y; best.z = (float)_z; \
        } \
    } while (0)
    CP_CONSIDER(ax, ay, az);
    CP_CONSIDER((double)b.x, (double)b.y, (double)b.z);
    CP_CONSIDER((double)c.x, (double)c.y, (double)c.z);
    long double lP = abx * abx + aby * aby + abz * abz;
    long double lR = acx * acx + acy * acy + acz * acz;
    long double ld1 = abx * apx + aby * apy + abz * apz;
    long double ld2 = acx * apx + acy * apy + acz * apz;
    if (lP > 0.0L) {
        long double v = ld1 / lP;
        if (v < 0.0L) v = 0.0L; else if (v > 1.0L) v = 1.0L;
        CP_CONSIDER(ax + abx * v, ay + aby * v, az + abz * v);
    }
    if (lR > 0.0L) {
        long double w = ld2 / lR;
        if (w < 0.0L) w = 0.0L; else if (w > 1.0L) w = 1.0L;
        CP_CONSIDER(ax + acx * w, ay + acy * w, az + acz * w);
    }
    long double bcx = (long double)c.x - b.x, bcy = (long double)c.y - b.y, bcz = (long double)c.z - b.z;
    long double u0 = bp - b.x, u1 = bq - b.y, u2 = br - b.z;
    long double bc2 = bcx * bcx + bcy * bcy + bcz * bcz;
    if (bc2 > 0.0L) {
        long double t = (u0 * bcx + u1 * bcy + u2 * bcz) / bc2;
        if (t < 0.0L) t = 0.0L; else if (t > 1.0L) t = 1.0L;
        CP_CONSIDER((long double)b.x + bcx * t, (long double)b.y + bcy * t, (long double)b.z + bcz * t);
    }
    long double lQ = abx * acx + aby * acy + abz * acz;
    long double lden = lP * lR - lQ * lQ;
    if (lden > 0.0L) {
        long double v = (lR * ld1 - lQ * ld2) / lden;
        long double w = (lP * ld2 - lQ * ld1) / lden;
        if (v >= 0.0L && w >= 0.0L && v + w <= 1.0L) {
            CP_CONSIDER(ax + abx * v + acx * w,
                        ay + aby * v + acy * w,
                        az + abz * v + acz * w);
        }
    }
#undef CP_CONSIDER
    return best;
}

#endif
