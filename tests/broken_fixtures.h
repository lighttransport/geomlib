/* Broken meshes as generators and scanners make them, and a measure of what is wrong.
 * Shared by the repair tests and tools/asset_bench. */
#ifndef GEOMLIB_BROKEN_FIXTURES_H
#define GEOMLIB_BROKEN_FIXTURES_H

#include "asset_fixtures.h"

namespace broken {

struct soup {
    std::vector<geomlib_vec3> p;
    std::vector<uint32_t> tri;

    void tri3(geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c)
    {
        uint32_t s = (uint32_t)p.size();
        p.insert(p.end(), {a, b, c});
        tri.insert(tri.end(), {s, s + 1, s + 2});
    }
    /* Append a mesh, scaled and moved, with its faces turned over if asked for. */
    void add(const geomlib_trimesh &m, float scale, geomlib_vec3 move, bool turned = false)
    {
        uint32_t s = (uint32_t)p.size();
        for (size_t i = 0; i < m.vertex_count; ++i)
            p.push_back(geomlib_vec3_add(geomlib_vec3_mul(m.vertices[i], scale), move));
        for (size_t t = 0; t < m.triangle_count; ++t) {
            const uint32_t *v = &m.indices[3 * t];
            tri.insert(tri.end(), {s + v[0], s + v[turned ? 2 : 1], s + v[turned ? 1 : 2]});
        }
    }
    bool mesh(geomlib_trimesh *out) const
    {
        if (geomlib_trimesh_init(out, p.size(), tri.size() / 3)) return false;
        for (auto &v : p) geomlib_trimesh_add_vertex(out, v, NULL, NULL);
        for (size_t t = 0; t < tri.size(); t += 3)
            geomlib_trimesh_add_triangle(out, tri[t], tri[t + 1], tri[t + 2]);
        return true;
    }
};

struct random {
    uint32_t s;
    float operator()() { s = s * 1664525u + 1013904223u; return (float)(s >> 8) / 16777216.f; }
};

inline geomlib_vec3 v3(float x, float y, float z) { return geomlib_vec3_create(x, y, z); }

/* Unit ball, n cells per side, welded and facing out. */
inline geomlib_trimesh ball(int n)
{
    geomlib_trimesh m;
    asset::isosurface(n, [](geomlib_vec3 p) { return geomlib_vec3_length(p) - 1.0f; }, &m);
    return m;
}

/* Box with one grid of side counts per axis: sides that differ make T-junctions. */
inline void box(soup *s, geomlib_vec3 half, geomlib_vec3 center, const int count[3])
{
    const float h[3] = {half.x, half.y, half.z}, c[3] = {center.x, center.y, center.z};
    for (int k = 0; k < 3; ++k)
        for (int side = 0; side < 2; ++side)
            for (int j = 0; j < count[k]; ++j)
                for (int i = 0; i < count[k]; ++i) {
                    geomlib_vec3 q[4];
                    for (int e = 0; e < 4; ++e) {
                        float v[3], u = 2.f * (i + (e == 1 || e == 2)) / count[k] - 1,
                              w = 2.f * (j + (e >= 2)) / count[k] - 1;
                        int a = (k + 1) % 3, b = (k + 2) % 3;
                        v[k] = c[k] + (side ? h[k] : -h[k]);
                        v[a] = c[a] + h[a] * u;
                        v[b] = c[b] + h[b] * w;
                        q[e] = v3(v[0], v[1], v[2]);
                    }
                    if (!side) std::swap(q[1], q[3]);
                    s->tri3(q[0], q[1], q[2]);
                    s->tri3(q[0], q[2], q[3]);
                }
}

/* Two balls that run through each other. */
inline soup overlap(int n)
{
    soup s; geomlib_trimesh m = ball(n);
    s.add(m, 0.7f, v3(-0.4f, 0, 0)); s.add(m, 0.6f, v3(0.45f, 0.1f, 0));
    geomlib_trimesh_free(&m);
    return s;
}

/* A ball with others inside that nobody can see. */
inline soup hidden(int n)
{
    soup s; geomlib_trimesh m = ball(n);
    s.add(m, 1, v3(0, 0, 0)); s.add(m, 0.4f, v3(0.3f, 0, 0)); s.add(m, 0.2f, v3(-0.5f, 0.2f, 0));
    geomlib_trimesh_free(&m);
    return s;
}

/* A wall with an inner side: closed, but hollow. */
inline soup double_wall(int n)
{
    soup s; geomlib_trimesh m = ball(n);
    s.add(m, 1, v3(0, 0, 0)); s.add(m, 0.9f, v3(0, 0, 0), true);
    geomlib_trimesh_free(&m);
    return s;
}

/* Every third face or so faces the wrong way. */
inline soup flipped(int n)
{
    soup s; geomlib_trimesh m = ball(n); random r{11};
    s.add(m, 1, v3(0, 0, 0));
    for (size_t t = 0; t < s.tri.size(); t += 3) if (r() < 0.3f) std::swap(s.tri[t], s.tri[t + 1]);
    geomlib_trimesh_free(&m);
    return s;
}

/* A ball in eight pieces that lie `gap` off their place. */
inline soup gaps(int n, float gap)
{
    soup s; geomlib_trimesh m = ball(n);
    std::map<std::pair<int, uint32_t>, uint32_t> id;
    for (size_t t = 0; t < m.triangle_count; ++t) {
        const uint32_t *v = &m.indices[3 * t];
        geomlib_vec3 c = geomlib_vec3_add(geomlib_vec3_add(m.vertices[v[0]], m.vertices[v[1]]), m.vertices[v[2]]);
        int o = (c.x > 0) + 2 * (c.y > 0) + 4 * (c.z > 0);
        float d = gap / 1.7320508f;
        for (int k = 0; k < 3; ++k) {
            auto at = id.emplace(std::make_pair(o, v[k]), (uint32_t)s.p.size());
            if (at.second)
                s.p.push_back(geomlib_vec3_add(m.vertices[v[k]], v3(o & 1 ? d : -d, o & 2 ? d : -d, o & 4 ? d : -d)));
            s.tri.push_back(at.first->second);
        }
    }
    geomlib_trimesh_free(&m);
    return s;
}

/* A box whose sides do not agree on the vertices of their common edges. */
inline soup tjunctions()
{
    soup s; const int count[3] = {3, 4, 7};
    box(&s, v3(1, 0.8f, 0.6f), v3(0, 0, 0), count);
    return s;
}

/* A ball with holes of several sizes. */
inline soup holes(int n)
{
    soup s, out; geomlib_trimesh m = ball(n);
    s.add(m, 1, v3(0, 0, 0));
    geomlib_trimesh_free(&m);
    out.p = s.p;
    const geomlib_vec3 at[4] = {v3(1, 0, 0), v3(0, 1, 0), v3(-0.6f, -0.6f, 0.5f), v3(0, 0, -1)};
    const float size[4] = {0.25f, 0.15f, 0.1f, 0.2f};
    for (size_t t = 0; t < s.tri.size(); t += 3) {
        bool keep = true;
        for (int h = 0; h < 4; ++h)
            keep = keep && geomlib_vec3_length(geomlib_vec3_sub(s.p[s.tri[t]], at[h])) > size[h];
        if (keep) out.tri.insert(out.tri.end(), {s.tri[t], s.tri[t + 1], s.tri[t + 2]});
    }
    return out;
}

/* A ball among floating bits, closed and open. */
inline soup crumbs(int n)
{
    soup s; geomlib_trimesh m = ball(n); random r{5};
    s.add(m, 1, v3(0, 0, 0));
    for (int i = 0; i < 30; ++i) {
        geomlib_vec3 d = geomlib_vec3_normalize(v3(r() - 0.5f, r() - 0.5f, r() - 0.5f));
        geomlib_vec3 c = geomlib_vec3_mul(d, 1.08f + 0.1f * r());
        geomlib_vec3 q[4];
        const float o[4][3] = {{1, 1, 1}, {-1, -1, 1}, {-1, 1, -1}, {1, -1, -1}};
        for (int k = 0; k < 4; ++k) q[k] = geomlib_vec3_add(c, v3(0.01f * o[k][0], 0.01f * o[k][1], 0.01f * o[k][2]));
        s.tri3(q[0], q[1], q[2]);
        if (i % 3) { s.tri3(q[0], q[3], q[1]); s.tri3(q[0], q[2], q[3]); s.tri3(q[1], q[3], q[2]); }
    }
    geomlib_trimesh_free(&m);
    return s;
}

/* A ball with a handle of the given tube radius on it. */
inline soup handle(int n, float ring, float tube)
{
    soup s; geomlib_trimesh m = ball(n);
    s.add(m, 1, v3(0, 0, 0));
    geomlib_trimesh_free(&m);
    uint32_t base = (uint32_t)s.p.size();
    const uint32_t a = 24, b = 8;
    for (uint32_t i = 0; i < a; ++i)
        for (uint32_t j = 0; j < b; ++j) {
            float u = 6.2831853f * i / a, w = 6.2831853f * j / b, q = ring + tube * std::cos(w);
            s.p.push_back(v3(1 + q * std::cos(u), q * std::sin(u), tube * std::sin(w)));
        }
    for (uint32_t i = 0; i < a; ++i)
        for (uint32_t j = 0; j < b; ++j) {
            uint32_t i1 = (i + 1) % a, j1 = (j + 1) % b;
            uint32_t q0 = base + i * b + j, q1 = base + i1 * b + j, q2 = base + i1 * b + j1, q3 = base + i * b + j1;
            s.tri.insert(s.tri.end(), {q0, q1, q2, q0, q2, q3});
        }
    return s;
}

/* Three boxes that cross, with sharp edges, off the axes of any grid. */
inline soup cad()
{
    soup s; const int one[3] = {1, 1, 1};
    box(&s, v3(1, 0.4f, 0.3f), v3(0, 0, 0), one);
    box(&s, v3(0.25f, 0.9f, 0.2f), v3(0.4f, 0.2f, 0.05f), one);
    box(&s, v3(0.2f, 0.25f, 0.8f), v3(-0.5f, 0.05f, 0.2f), one);
    const float c1 = std::cos(0.4f), s1 = std::sin(0.4f), c2 = std::cos(0.7f), s2 = std::sin(0.7f);
    for (auto &p : s.p) {
        geomlib_vec3 q = v3(c1 * p.x - s1 * p.y, s1 * p.x + c1 * p.y, p.z);
        p = v3(q.x, c2 * q.y - s2 * q.z, s2 * q.y + c2 * q.z);
    }
    return s;
}

/* `parts` and `chi` are what a good repair gives. */
struct shape { const char *name; std::function<soup(int)> build; int parts, chi; };

inline std::vector<shape> all()
{
    return {{"overlap", overlap, 1, 2}, {"hidden", hidden, 1, 2}, {"double_wall", double_wall, 1, 2},
            {"flipped", flipped, 1, 2}, {"gaps", [](int n) { return gaps(n, 0.004f); }, 1, 2},
            {"tjunctions", [](int) { return tjunctions(); }, 1, 2}, {"holes", holes, 1, 2},
            {"crumbs", crumbs, 1, 2}, {"handle", [](int n) { return handle(n, 0.3f, 0.08f); }, 1, 0},
            {"cad", [](int) { return cad(); }, 1, 2}};
}

/* What is wrong with a mesh, from its indices and positions alone. */
struct report {
    int parts = 0, chi = 0;
    size_t open = 0, crowded = 0, turned = 0, pinched = 0, crossing = 0;
    double volume = 0;
    bool clean() const { return parts && !open && !crowded && !turned && !pinched && !crossing; }
};

inline report check(const geomlib_trimesh &m, bool intersections = true)
{
    report r;
    std::map<std::pair<uint32_t, uint32_t>, std::pair<int, int>> edges;
    std::vector<uint32_t> up(m.vertex_count), fan(3 * m.triangle_count);
    std::vector<char> used(m.vertex_count);
    std::function<uint32_t(std::vector<uint32_t> &, uint32_t)> root = [](std::vector<uint32_t> &u, uint32_t i) {
        while (u[i] != i) i = u[i] = u[u[i]];
        return i;
    };
    std::map<std::pair<uint32_t, uint32_t>, uint32_t> first;
    for (uint32_t i = 0; i < up.size(); ++i) up[i] = i;
    for (uint32_t i = 0; i < fan.size(); ++i) fan[i] = i;
    for (uint32_t c = 0; c < 3 * m.triangle_count; ++c) {
        uint32_t n = c - c % 3 + (c + 1) % 3, a = m.indices[c], b = m.indices[n];
        auto key = std::minmax(a, b);
        auto &e = edges[key];
        (a < b ? e.first : e.second)++;
        used[a] = 1;
        up[root(up, a)] = root(up, b);
        /* Corners at the same vertex on both sides of an edge belong to one fan. */
        auto at = first.emplace(std::make_pair(key.first, key.second), c);
        if (!at.second) {
            uint32_t o = at.first->second, on = o - o % 3 + (o + 1) % 3;
            uint32_t oa = m.indices[o] == a ? o : on, ob = m.indices[o] == a ? on : o;
            fan[root(fan, c)] = root(fan, oa);
            fan[root(fan, n)] = root(fan, ob);
        }
    }
    int vertices = 0;
    for (uint32_t i = 0; i < up.size(); ++i) { vertices += used[i]; r.parts += used[i] && root(up, i) == i; }
    std::vector<int> fans(m.vertex_count);
    for (uint32_t c = 0; c < fan.size(); ++c) if (root(fan, c) == c) fans[m.indices[c]]++;
    for (int f : fans) r.pinched += f > 1;
    for (auto &e : edges) {
        int n = e.second.first + e.second.second;
        r.open += n == 1; r.crowded += n > 2; r.turned += n == 2 && e.second.first != 1;
    }
    r.chi = vertices - (int)edges.size() + (int)m.triangle_count;
    for (size_t t = 0; t < m.triangle_count; ++t) {
        geomlib_vec3 a, b, c;
        geomlib_trimesh_get_triangle_vertices(&m, t, &a, &b, &c);
        r.volume += geomlib_vec3_dot(a, geomlib_vec3_cross(b, c)) / 6;
    }
    if (intersections) {
        geomlib_self_intersection x = geomlib_detect_self_intersections(&m);
        r.crossing = x.pair_count;
        geomlib_self_intersection_free(&x);
    }
    return r;
}

} // namespace broken

#endif
