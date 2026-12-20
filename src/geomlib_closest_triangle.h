/* Private inline kernel shared by scalar queries and BVH leaves. */
#ifndef GEOMLIB_CLOSEST_TRIANGLE_H
#define GEOMLIB_CLOSEST_TRIANGLE_H
#include "geomlib/geomlib_linalg.h"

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
    /* Voronoi-region classification of p against vertices, edges and face. */
    geomlib_vec3 ab = cp_sub(b, a), ac = cp_sub(c, a);
    geomlib_vec3 ap = cp_sub(p, a);
    float d1 = cp_dot(ab, ap), d2 = cp_dot(ac, ap);
    geomlib_vec3 bp, cp;
    float d3, d4, d5, d6, va, vb, vc, v, w, denom;
    if (d1 <= 0.0f && d2 <= 0.0f) return a;
    bp = cp_sub(p, b);
    d3 = cp_dot(ab, bp);
    d4 = cp_dot(ac, bp);
    if (d3 >= 0.0f && d4 <= d3) return b;
    vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0f && d1 >= 0.0f && d3 <= 0.0f) {
        v = d1 / (d1 - d3);
        return cp_add(a, cp_mul(ab, v));
    }
    cp = cp_sub(p, c);
    d5 = cp_dot(ab, cp);
    d6 = cp_dot(ac, cp);
    if (d6 >= 0.0f && d5 <= d6) return c;
    vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0f && d2 >= 0.0f && d6 <= 0.0f) {
        w = d2 / (d2 - d6);
        return cp_add(a, cp_mul(ac, w));
    }
    va = d3 * d6 - d5 * d4;
    if (va <= 0.0f && (d4 - d3) >= 0.0f && (d5 - d6) >= 0.0f) {
        w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        return cp_add(b, cp_mul(cp_sub(c, b), w));
    }
    denom = va + vb + vc;
    if (!(denom > 0.0f)) return a; /* degenerate triangle */
    v = vb / denom;
    w = vc / denom;
    return cp_add(a, cp_add(cp_mul(ab, v), cp_mul(ac, w)));
}

#endif
