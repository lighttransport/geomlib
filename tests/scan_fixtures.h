/* Points and splats as scanners and captures give them, sampled from shapes with an exact
 * signed distance, and the distance of a mesh from its shape. Shared by the reconstruction
 * tests and tools/asset_bench. */
#ifndef GEOMLIB_SCAN_FIXTURES_H
#define GEOMLIB_SCAN_FIXTURES_H

#include "broken_fixtures.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <random>
#include <string>
#include <vector>

namespace scan {

using broken::v3;

struct shape {
    const char *name;
    std::function<float(geomlib_vec3)> distance;   /* negative inside */
    float reach;                                   /* the shape lies in a cube of this half size */
    int parts, chi;
};

inline geomlib_vec3 normal_at(const shape &s, geomlib_vec3 p)
{
    const float e = 1e-3f;
    return geomlib_vec3_normalize(v3(s.distance(v3(p.x + e, p.y, p.z)) - s.distance(v3(p.x - e, p.y, p.z)),
                                     s.distance(v3(p.x, p.y + e, p.z)) - s.distance(v3(p.x, p.y - e, p.z)),
                                     s.distance(v3(p.x, p.y, p.z + e)) - s.distance(v3(p.x, p.y, p.z - e))));
}

inline float box_distance(geomlib_vec3 p, geomlib_vec3 half)
{
    float x = std::fabs(p.x) - half.x, y = std::fabs(p.y) - half.y, z = std::fabs(p.z) - half.z;
    return geomlib_vec3_length(v3(std::fmax(x, 0.f), std::fmax(y, 0.f), std::fmax(z, 0.f))) +
           std::fmin(std::fmax(x, std::fmax(y, z)), 0.f);
}

inline std::vector<shape> shapes()
{
    return {
        {"ball", [](geomlib_vec3 p) { return geomlib_vec3_length(p) - 1.0f; }, 1.1f, 1, 2},
        {"torus", [](geomlib_vec3 p) { return std::hypot(std::hypot(p.x, p.y) - 0.8f, p.z) - 0.3f; }, 1.2f, 1, 0},
        {"box", [](geomlib_vec3 p) { return box_distance(p, v3(0.9f, 0.6f, 0.4f)); }, 1.0f, 1, 2},
        {"plate", [](geomlib_vec3 p) { return box_distance(p, v3(1.0f, 0.7f, 0.05f)) - 0.02f; }, 1.1f, 1, 2},
        {"pair", [](geomlib_vec3 p) {
             return std::fmin(geomlib_vec3_length(v3(p.x + 0.55f, p.y, p.z)) - 0.5f,
                              geomlib_vec3_length(v3(p.x - 0.55f, p.y, p.z)) - 0.4f); }, 1.1f, 2, 4},
    };
}

inline geomlib_vec3 color_at(geomlib_vec3 p)
{
    return v3(0.5f + 0.4f * std::sin(3 * p.x), 0.5f + 0.4f * std::sin(3 * p.y + 1), 0.5f + 0.4f * std::sin(3 * p.z + 2));
}

struct cloud {
    std::vector<geomlib_vec3> points, normals, colors;   /* the true normals */

    void add(const shape &s, geomlib_vec3 p, geomlib_vec3 off)
    {
        normals.push_back(normal_at(s, p));
        colors.push_back(color_at(p));
        points.push_back(geomlib_vec3_add(p, off));
    }
    void pointcloud(geomlib_pointcloud *out, bool with_normals) const
    {
        geomlib_pointcloud_init(out, points.size());
        for (size_t i = 0; i < points.size(); ++i) {
            geomlib_vec3 n = normals[i];
            geomlib_pointcloud_add_point(out, points[i], with_normals ? &n : NULL, 1.0f);
        }
    }
};

struct source {
    std::mt19937 bits;
    explicit source(uint32_t seed) : bits(seed) {}
    float uniform() { return (float)(bits() >> 8) / 16777216.0f; }
    float normal()
    {
        return std::sqrt(-2.0f * std::log(1.0f - uniform())) * std::cos(6.2831853f * uniform());
    }
    geomlib_vec3 ball()
    {
        for (;;) {
            geomlib_vec3 p = v3(2 * uniform() - 1, 2 * uniform() - 1, 2 * uniform() - 1);
            if (geomlib_vec3_length(p) <= 1.0f) return p;
        }
    }
    /* Evenly on the surface: points of a thin shell go to their closest place on it. */
    geomlib_vec3 on(const shape &s)
    {
        for (;;) {
            geomlib_vec3 p = v3(2 * uniform() - 1, 2 * uniform() - 1, 2 * uniform() - 1);
            p = geomlib_vec3_mul(p, s.reach);
            float d = s.distance(p);
            if (std::fabs(d) > 0.015f) continue;
            for (int k = 0; k < 3; ++k)
                p = geomlib_vec3_sub(p, geomlib_vec3_mul(normal_at(s, p), s.distance(p)));
            if (std::fabs(s.distance(p)) < 1e-4f) return p;
        }
    }
};

/* How a cloud was captured */
inline std::vector<std::string> captures()
{
    return {"even", "uneven", "noise", "outliers", "missing", "sheets"};
}

const float noise = 0.01f;        /* standard deviation of "noise" */
const float sheet_gap = 0.02f;    /* between the two scans of "sheets" */

inline cloud capture(const shape &s, const std::string &how, size_t n, uint32_t seed = 1)
{
    source r(seed);
    cloud c;
    while (c.points.size() < n) {
        geomlib_vec3 p = r.on(s), off = v3(0, 0, 0);
        /* 1 to 25 from one end to the other */
        if (how == "uneven" && r.uniform() > std::pow(0.04f, 0.5f + 0.5f * p.x / s.reach)) continue;
        if (how == "missing" && (geomlib_vec3_length(geomlib_vec3_sub(p, v3(s.reach * 0.8f, 0.3f, 0))) < 0.3f ||
                                 geomlib_vec3_length(geomlib_vec3_sub(p, v3(-0.3f, -0.6f, 0.4f))) < 0.2f)) continue;
        if (how == "noise") off = geomlib_vec3_mul(v3(r.normal(), r.normal(), r.normal()), noise);
        if (how == "sheets" && c.points.size() % 2) off = v3(0, 0, sheet_gap);
        c.add(s, p, off);
    }
    if (how == "outliers")
        for (size_t i = 0; i < n / 50; ++i) {
            geomlib_vec3 p = geomlib_vec3_mul(r.ball(), 1.8f * s.reach);
            c.add(s, p, v3(0, 0, 0));
        }
    return c;
}

struct splats {
    std::vector<float> position, scale, rotation, opacity, color;
    size_t real = 0;     /* the first ones are on the surface, the others are not */
    size_t count() const { return opacity.size(); }

    void add(geomlib_vec3 p, geomlib_vec3 s, geomlib_vec3 n, float o)
    {
        /* Turns the z axis to n */
        float q[4] = {1 + n.z, -n.y, n.x, 0};
        if (q[0] < 1e-3f) { q[0] = 0; q[1] = 1; q[2] = 0; }
        geomlib_vec3 c = color_at(p);
        position.insert(position.end(), {p.x, p.y, p.z});
        scale.insert(scale.end(), {s.x, s.y, s.z});
        rotation.insert(rotation.end(), q, q + 4);
        opacity.push_back(o);
        color.insert(color.end(), {c.x, c.y, c.z});
    }
};

const float splat_scatter = 0.006f;   /* of the centers off the surface, standard deviation */

/* Flat splats on the surface, then faint fog, floaters, needles and a few huge ones. */
inline splats capture_splats(const shape &s, size_t n, uint32_t seed = 1)
{
    source r(seed);
    splats out;
    float size = 1.2f * s.reach * 2.0f / std::sqrt((float)n);
    for (size_t i = 0; i < n; ++i) {
        geomlib_vec3 p = r.on(s), m = normal_at(s, p);
        geomlib_vec3 tilt = geomlib_vec3_mul(r.ball(), 0.15f);
        float w = size * (0.6f + r.uniform());
        p = geomlib_vec3_add(p, geomlib_vec3_mul(m, splat_scatter * r.normal()));
        m = geomlib_vec3_normalize(geomlib_vec3_add(m, tilt));
        if (r.uniform() < 0.5f) m = geomlib_vec3_mul(m, -1);
        out.add(p, v3(w, w * (0.5f + 0.5f * r.uniform()), 0.1f * w), m, 0.5f + 0.5f * r.uniform());
    }
    out.real = n;
    for (size_t i = 0; i < n / 20; ++i) {
        geomlib_vec3 p = geomlib_vec3_mul(r.ball(), 1.6f * s.reach), d = geomlib_vec3_normalize(r.ball());
        int kind = (int)(i % 4);
        float w = size * (0.5f + r.uniform());
        if (kind == 0) out.add(p, v3(3 * w, 3 * w, 2 * w), d, 0.05f * r.uniform());
        if (kind == 1) out.add(p, v3(w, w, 0.7f * w), d, 0.9f);
        if (kind == 2) out.add(p, v3(0.05f * w, 0.05f * w, 8 * w), d, 0.8f);
        if (kind == 3) out.add(p, v3(0.5f * s.reach, 0.4f * s.reach, 0.3f * s.reach), d, 0.3f);
    }
    return out;
}

struct fit {
    double mean = 0, worst = 0;     /* of the mesh from the shape */
    double back = 0, gap = 0;       /* of the shape from the mesh: mean and worst */
};

inline fit compare(const geomlib_trimesh &m, const shape &s)
{
    fit f;
    double area = 0;
    source r(77);
    if (!m.triangle_count) return f;
    for (size_t t = 0; t < m.triangle_count; ++t) {
        geomlib_vec3 a, b, c;
        geomlib_trimesh_get_triangle_vertices(&m, t, &a, &b, &c);
        double w = 0.5 * geomlib_vec3_length(geomlib_vec3_cross(geomlib_vec3_sub(b, a), geomlib_vec3_sub(c, a)));
        double d = std::fabs(s.distance(geomlib_vec3_mul(geomlib_vec3_add(geomlib_vec3_add(a, b), c), 1 / 3.0f)));
        f.mean += w * d;
        area += w;
        f.worst = std::fmax(f.worst, d);
    }
    f.mean /= area;
    geomlib_accel *accel = geomlib_accel_create(&m, GEOMLIB_ACCEL_AUTO);
    for (int i = 0; i < 4000; ++i) {
        geomlib_vec3 q;
        float d = 0;
        uint32_t face;
        geomlib_accel_closest_point(accel, r.on(s), &q, &d, &face);
        f.back += d / 4000;
        f.gap = std::fmax(f.gap, (double)d);
    }
    geomlib_accel_free(accel);
    return f;
}

}  // namespace scan

#endif
