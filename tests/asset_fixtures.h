/* Shapes and UV checks shared by the atlas and bake tests and tools/asset_bench. */
#ifndef GEOMLIB_ASSET_FIXTURES_H
#define GEOMLIB_ASSET_FIXTURES_H

#include "geomlib/geomlib.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <utility>
#include <vector>

namespace asset {

/* Zero set of f (negative inside) over [-1.5, 1.5]^3, n cells per side. */
inline bool isosurface(int n, const std::function<float(geomlib_vec3)> &f, geomlib_trimesh *out)
{
    geomlib_sdf g;
    std::memset(&g, 0, sizeof(g));
    float h = 3.0f / (float)n;
    g.voxel_size = h;
    g.resolution[0] = g.resolution[1] = g.resolution[2] = (uint32_t)n;
    g.origin = geomlib_vec3_create(-1.5f, -1.5f, -1.5f);
    g.extent = geomlib_vec3_create(3, 3, 3);
    g.bounds.min = g.origin;
    g.bounds.max = geomlib_vec3_create(1.5f, 1.5f, 1.5f);
    g.total_voxels = (size_t)n * n * n;
    std::vector<float> values(g.total_voxels);
    size_t at = 0;
    for (int z = 0; z < n; ++z)
        for (int y = 0; y < n; ++y)
            for (int x = 0; x < n; ++x)
                values[at++] = f(geomlib_vec3_create(-1.5f + h * (x + 0.5f), -1.5f + h * (y + 0.5f),
                                                     -1.5f + h * (z + 0.5f)));
    g.values = values.data();
    geomlib_trimesh raw;
    if (geomlib_sdf_extract_surface(&g, &raw) != GEOMLIB_MESH_SUCCESS) return false;
    int rc = geomlib_soup_to_mesh(raw.vertices, raw.vertex_count, raw.indices,
                                  raw.triangle_count * 3, h * 1e-3f, out);
    geomlib_trimesh_free(&raw);
    if (rc != GEOMLIB_MESH_SUCCESS) return false;
    double volume = 0;
    for (size_t t = 0; t < out->triangle_count; ++t) {
        geomlib_vec3 a, b, c;
        geomlib_trimesh_get_triangle_vertices(out, t, &a, &b, &c);
        volume += geomlib_vec3_dot(a, geomlib_vec3_cross(b, c));
    }
    if (volume < 0) geomlib_reverse_orientation(out);
    geomlib_trimesh_compute_normals(out);
    return true;
}

/* A lumpy ball with bumps at the scale of a few cells, as generated meshes have. */
inline bool blob(int n, float noise, geomlib_trimesh *out)
{
    return isosurface(n, [noise](geomlib_vec3 p) {
        float r = geomlib_vec3_length(p);
        float low = 0.15f * std::sin(3 * p.x + 1) * std::sin(2.5f * p.y) * std::cos(3 * p.z);
        float high = noise * std::sin(23 * p.x + 3 * p.y) * std::sin(21 * p.y + 1) *
                     std::sin(25 * p.z + 2 * p.x);
        return r - 1.0f - low - high;
    }, out);
}

inline bool genus2(int n, geomlib_trimesh *out)
{
    return isosurface(n, [](geomlib_vec3 p) {
        auto ring = [&](float cx) {
            float q = std::hypot(p.x - cx, p.y) - 0.5f;
            return std::hypot(q, p.z) - 0.2f;
        };
        return std::min(ring(-0.6f), ring(0.6f));
    }, out);
}

inline bool shell(int n, geomlib_trimesh *out)
{
    return isosurface(n, [](geomlib_vec3 p) {
        float s = std::fabs(geomlib_vec3_length(p) - 1.0f) - 0.07f;
        return std::max(s, p.z - 0.3f);
    }, out);
}

/* Box with flat bevels, triangulated coarsely: long thin faces. */
inline bool bevel_box(geomlib_trimesh *out)
{
    std::vector<geomlib_vec3> p;
    std::vector<uint32_t> tri;
    const float a = 1.0f, b = 0.9f;
    auto quad = [&](geomlib_vec3 q0, geomlib_vec3 q1, geomlib_vec3 q2, geomlib_vec3 q3) {
        geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(q1, q0), geomlib_vec3_sub(q2, q0));
        if (geomlib_vec3_dot(n, geomlib_vec3_add(q0, q2)) < 0) std::swap(q1, q3);
        uint32_t s = (uint32_t)p.size();
        p.insert(p.end(), {q0, q1, q2, q3});
        tri.insert(tri.end(), {s, s + 1, s + 2, s, s + 2, s + 3});
    };
    auto at = [](int axis, float x, float y, float z) {
        float v[3];
        v[axis] = x; v[(axis + 1) % 3] = y; v[(axis + 2) % 3] = z;
        return geomlib_vec3_create(v[0], v[1], v[2]);
    };
    for (int k = 0; k < 3; ++k) {
        for (float s : {-1.0f, 1.0f}) {
            quad(at(k, s * a, -b, -b), at(k, s * a, b, -b), at(k, s * a, b, b), at(k, s * a, -b, b));
            for (float t : {-1.0f, 1.0f})
                quad(at(k, s * a, t * b, -b), at(k, s * a, t * b, b), at(k, s * b, t * a, b),
                     at(k, s * b, t * a, -b));
        }
    }
    for (int c = 0; c < 8; ++c) {
        float x = c & 1 ? 1.f : -1.f, y = c & 2 ? 1.f : -1.f, z = c & 4 ? 1.f : -1.f;
        geomlib_vec3 q[3] = {geomlib_vec3_create(x * a, y * b, z * b),
                             geomlib_vec3_create(x * b, y * a, z * b),
                             geomlib_vec3_create(x * b, y * b, z * a)};
        geomlib_vec3 n = geomlib_vec3_cross(geomlib_vec3_sub(q[1], q[0]), geomlib_vec3_sub(q[2], q[0]));
        if (geomlib_vec3_dot(n, q[0]) < 0) std::swap(q[1], q[2]);
        for (auto &v : q) { tri.push_back((uint32_t)p.size()); p.push_back(v); }
    }
    if (geomlib_soup_to_mesh(p.data(), p.size(), tri.data(), tri.size(), 1e-5f, out)) return false;
    geomlib_trimesh_compute_normals(out);
    return true;
}

/* Open height field with noise and an irregular outline. */
inline bool scan_patch(int n, geomlib_trimesh *out)
{
    std::vector<geomlib_vec3> p;
    std::vector<uint32_t> tri;
    uint32_t seed = 7;
    auto rnd = [&]() { seed = seed * 1664525u + 1013904223u; return (float)(seed >> 8) / 16777216.f - 0.5f; };
    for (int j = 0; j <= n; ++j)
        for (int i = 0; i <= n; ++i) {
            float x = 2.f * i / n - 1, y = 2.f * j / n - 1;
            p.push_back(geomlib_vec3_create(x + 0.3f / n * rnd(), y + 0.3f / n * rnd(),
                0.35f * std::sin(3 * x) * std::cos(2.5f * y) + 0.6f / n * rnd()));
        }
    for (int j = 0; j < n; ++j)
        for (int i = 0; i < n; ++i) {
            float x = 2.f * (i + .5f) / n - 1, y = 2.f * (j + .5f) / n - 1;
            float r = std::hypot(x, y), w = std::atan2(y, x);
            if (r > 0.85f + 0.1f * std::sin(7 * w)) continue;
            uint32_t a = (uint32_t)(j * (n + 1) + i), b = a + 1, c = a + (uint32_t)n + 1, d = c + 1;
            tri.insert(tri.end(), {a, b, d, a, d, c});
        }
    if (geomlib_soup_to_mesh(p.data(), p.size(), tri.data(), tri.size(), 0.0f, out)) return false;
    geomlib_trimesh_compute_normals(out);
    return true;
}

/* UV quality, computed from the mesh alone. */
struct uv_report {
    size_t flipped = 0;        /* triangles wound against the majority */
    size_t overlap = 0;        /* texel centers inside more than one triangle */
    size_t close = 0;          /* texels of different charts within `padding` texels */
    double coverage = 0;       /* UV area / number of pages */
    double stretch99 = 0;      /* 99% of the area stretches less: max(s1, 1/s2), one scale */
    double seam = 0;           /* length of the seams inside the surface */
};

inline uv_report check_uvs(const geomlib_trimesh &m, const geomlib_atlas &atlas, int size,
                           int padding, int pages = 1)
{
    uv_report r;
    std::vector<uint32_t> chart(m.triangle_count, 0);
    for (size_t c = 0; c < atlas.chart_count; ++c)
        for (size_t i = 0; i < atlas.charts[c].triangle_count; ++i)
            chart[atlas.charts[c].triangles[i]] = (uint32_t)c;
    double a3 = 0, a2 = 0;
    size_t positive = 0, negative = 0;
    auto uv_area = [&](size_t t) {
        geomlib_vec2 a = m.texcoords[m.indices[3 * t]], b = m.texcoords[m.indices[3 * t + 1]],
                     c = m.texcoords[m.indices[3 * t + 2]];
        return 0.5 * (((double)b.x - a.x) * ((double)c.y - a.y) - ((double)b.y - a.y) * ((double)c.x - a.x));
    };
    for (size_t t = 0; t < m.triangle_count; ++t) {
        double u = uv_area(t);
        a2 += std::fabs(u);
        a3 += geomlib_trimesh_triangle_area(&m, (uint32_t)t);
        if (u > 0) positive++; else if (u < 0) negative++;
    }
    r.flipped = std::min(positive, negative);
    r.coverage = a2 / pages;
    double k = a2 > 0 ? std::sqrt(a3 / a2) : 1;
    std::vector<std::pair<double, double>> stretch;
    for (size_t t = 0; t < m.triangle_count; ++t) {
        geomlib_vec3 p0, p1, p2;
        geomlib_trimesh_get_triangle_vertices(&m, t, &p0, &p1, &p2);
        geomlib_vec3 e1 = geomlib_vec3_sub(p1, p0), e2 = geomlib_vec3_sub(p2, p0);
        double l = geomlib_vec3_length(e1), area = 0.5 * geomlib_vec3_length(geomlib_vec3_cross(e1, e2));
        if (!(area > 1e-12)) continue;
        double x2 = geomlib_vec3_dot(e1, e2) / l, y2 = 2 * area / l;
        geomlib_vec2 a = m.texcoords[m.indices[3 * t]], b = m.texcoords[m.indices[3 * t + 1]],
                     c = m.texcoords[m.indices[3 * t + 2]];
        double j00 = k * (b.x - a.x) / l, j10 = k * (b.y - a.y) / l;
        double j01 = (k * (c.x - a.x) - j00 * x2) / y2, j11 = (k * (c.y - a.y) - j10 * x2) / y2;
        double s = j00 * j00 + j01 * j01 + j10 * j10 + j11 * j11, d = std::fabs(j00 * j11 - j01 * j10);
        double p = std::sqrt(s + 2 * d), q = std::sqrt(std::max(0.0, s - 2 * d));
        double s1 = (p + q) / 2, s2 = std::fabs(p - q) / 2;
        stretch.push_back({s2 > 1e-9 ? std::max(s1, 1 / s2) : 1e9, area});
    }
    std::sort(stretch.begin(), stretch.end());
    double seen = 0;
    for (auto &s : stretch) { r.stretch99 = s.first; if ((seen += s.second) >= 0.99 * a3) break; }

    std::vector<int32_t> owner((size_t)size * size * pages, -1);
    for (size_t t = 0; t < m.triangle_count; ++t) {
        double x[3], y[3];
        int page = (int)std::floor((m.texcoords[m.indices[3 * t]].x + m.texcoords[m.indices[3 * t + 1]].x +
                                    m.texcoords[m.indices[3 * t + 2]].x) / 3);
        if (page < 0 || page >= pages) continue;
        for (int i = 0; i < 3; ++i) {
            geomlib_vec2 u = m.texcoords[m.indices[3 * t + i]];
            x[i] = ((double)u.x - page) * size - 0.5; y[i] = (double)u.y * size - 0.5;
        }
        double w = (x[1] - x[0]) * (y[2] - y[0]) - (y[1] - y[0]) * (x[2] - x[0]);
        if (w == 0) continue;
        int x0 = std::max(0, (int)std::ceil(std::min({x[0], x[1], x[2]})));
        int x1 = std::min(size - 1, (int)std::floor(std::max({x[0], x[1], x[2]})));
        int y0 = std::max(0, (int)std::ceil(std::min({y[0], y[1], y[2]})));
        int y1 = std::min(size - 1, (int)std::floor(std::max({y[0], y[1], y[2]})));
        for (int j = y0; j <= y1; ++j)
            for (int i = x0; i <= x1; ++i) {
                bool in = true;
                for (int e = 0; e < 3 && in; ++e) {
                    int f = (e + 1) % 3;
                    double s = ((x[f] - x[e]) * (j - y[e]) - (y[f] - y[e]) * (i - x[e])) / w;
                    in = s > 1e-6;
                }
                if (!in) continue;
                int32_t &o = owner[((size_t)page * size + j) * size + i];
                if (o >= 0) r.overlap++;
                o = (int32_t)chart[t];
            }
    }
    for (int page = 0; page < pages && padding > 0; ++page)
        for (int j = 0; j < size; ++j)
            for (int i = 0; i < size; ++i) {
                int32_t o = owner[((size_t)page * size + j) * size + i];
                bool bad = false;
                for (int dy = 0; o >= 0 && dy <= padding && !bad; ++dy)
                    for (int dx = -padding; dx <= padding && !bad; ++dx) {
                        if (i + dx < 0 || i + dx >= size || j + dy >= size) continue;
                        int32_t q = owner[((size_t)page * size + j + dy) * size + i + dx];
                        bad = q >= 0 && q != o;
                    }
                if (bad) r.close++;
            }

    using key = std::pair<std::vector<float>, std::vector<float>>;
    std::map<key, std::pair<uint32_t, bool>> edges;
    for (size_t t = 0; t < m.triangle_count; ++t)
        for (int e = 0; e < 3; ++e) {
            geomlib_vec3 a = m.vertices[m.indices[3 * t + e]], b = m.vertices[m.indices[3 * t + (e + 1) % 3]];
            std::vector<float> p{a.x, a.y, a.z}, q{b.x, b.y, b.z};
            if (q < p) std::swap(p, q);
            auto it = edges.insert({{p, q}, {chart[t], false}});
            if (!it.second && it.first->second.first != chart[t] && !it.first->second.second) {
                it.first->second.second = true;
                r.seam += geomlib_vec3_length(geomlib_vec3_sub(a, b));
            }
        }
    return r;
}

} // namespace asset
#endif
