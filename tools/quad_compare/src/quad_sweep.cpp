/*
 * quad_sweep - runs geomlib_quadrangulate_field over many shapes and prints one row
 * per run, so that two versions of the library can be compared row by row.
 *
 * Usage: quad_sweep [--part I N] [--tori N] [--only TEXT] [--no-time] [group ...]
 *        quad_sweep --holdout N [--part I N] [--only TEXT] [--no-time]
 *        quad_sweep --off-stdin [--distance] < triangles.off
 *   groups: tori turned closed parts open (default: all)
 *   --part I N   run only every Nth case, starting with case I (0-based)
 *   --tori N     number of random tori (default 300)
 *   --only TEXT  run only the cases with TEXT in their name
 *   --no-time    leave out the times, so that the output can be compared with diff
 *
 * `want` is area / size^2, the number of quads that the requested size asks for. `dev` is
 * the mean deviation of the corners from 90 degrees. `hash` covers all output bytes.
 *
 * Input with a boundary also gets: `corner`, the smallest sine of a corner angle, which is
 * negative for a dented quad; `cover`, the area of the output against the input;
 * `gap`, the largest distance between the two boundaries in quad sizes; `loops`, the
 * boundary loops of the output and of the input; `lost`, the input corners (under 135 or
 * over 225 degrees) without an output vertex. PAIRED marks the result of the pairing method.
 */
#include <geomlib/geomlib_io.h>
#include <geomlib/geomlib_mesh.h>
#include <geomlib/geomlib_quadremesh.h>
#include <geomlib/geomlib_random.h>
#include <geomlib/geomlib_sdf.h>
#include <geomlib/geomlib_accel.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <functional>
#include <map>
#include <string>
#include <tuple>
#include <vector>

namespace {

const double kPi = 3.14159265358979323846;

struct Mesh {
    std::vector<geomlib_vec3> v;
    std::vector<uint32_t> f;
};

struct Case {
    std::string group, name;
    std::function<Mesh()> make;
    double around = 0.0; /* tori: length around the tube, 0 = does not apply */
};

struct Totals {
    int runs = 0, failed = 0, open = 0, wrong_topology = 0, wrong_size = 0, skewed = 0, narrow = 0;
    int paired = 0, uncovered = 0, gap = 0, corners = 0, flat = 0;
    double seconds = 0.0, slowest = 0.0;
};

Mesh from_trimesh(geomlib_trimesh *t) {
    Mesh m;
    m.v.assign(t->vertices, t->vertices + t->vertex_count);
    m.f.assign(t->indices, t->indices + 3 * t->triangle_count);
    geomlib_trimesh_free(t);
    return m;
}

Mesh sphere(int segments, int rings) {
    geomlib_trimesh t;
    geomlib_create_sphere(&t, 1.0f, segments, rings);
    return from_trimesh(&t);
}

/* Tube around the y axis; `at(u, v)` gives the radius of the tube. */
Mesh torus(int nu, int nv, const std::function<double(double, double)> &at, double twist = 0.0) {
    Mesh m;
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            double u = 2.0 * kPi * i / nu, v = 2.0 * kPi * j / nv + twist * u, r = at(u, v);
            m.v.push_back(geomlib_vec3_create((float)((1.0 + r * std::cos(v)) * std::cos(u)),
                                              (float)(r * std::sin(v)),
                                              (float)((1.0 + r * std::cos(v)) * std::sin(u))));
        }
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            uint32_t a = (uint32_t)(i * nv + j), b = (uint32_t)(i * nv + (j + 1) % nv);
            uint32_t c = (uint32_t)((i + 1) % nu * nv + (j + 1) % nv), d = (uint32_t)((i + 1) % nu * nv + j);
            for (uint32_t k : {a, b, c, a, c, d}) m.f.push_back(k);
        }
    return m;
}

Mesh plain_torus(int nu, int nv, double r) {
    return torus(nu, nv, [r](double, double) { return r; });
}

/* Surface of a set of unit cubes, every cube face split into n x n squares. */
Mesh blocks(const std::vector<std::string> &rows, int n) {
    Mesh m;
    std::map<std::tuple<int, int, int>, uint32_t> ids;
    auto solid = [&](int x, int y, int z) {
        return z == 0 && y >= 0 && y < (int)rows.size() && x >= 0 && x < (int)rows[(size_t)y].size() &&
               rows[(size_t)y][(size_t)x] == '#';
    };
    auto id = [&](int x, int y, int z) {
        auto it = ids.emplace(std::make_tuple(x, y, z), (uint32_t)m.v.size());
        if (it.second)
            m.v.push_back(geomlib_vec3_create((float)x / (float)n, (float)y / (float)n, (float)z / (float)n));
        return it.first->second;
    };
    for (int y = 0; y < (int)rows.size(); ++y)
        for (int x = 0; x < (int)rows[(size_t)y].size(); ++x) {
            if (!solid(x, y, 0)) continue;
            for (int axis = 0; axis < 3; ++axis)
                for (int side = 0; side < 2; ++side) {
                    int c[3] = {x, y, 0}, o[3] = {x, y, 0};
                    o[axis] += side ? 1 : -1;
                    if (solid(o[0], o[1], o[2])) continue;
                    int p = (axis + 1) % 3, q = (axis + 2) % 3;
                    for (int i = 0; i < n; ++i)
                        for (int j = 0; j < n; ++j) {
                            uint32_t k[4];
                            const int di[4] = {0, 1, 1, 0}, dj[4] = {0, 0, 1, 1};
                            for (int e = 0; e < 4; ++e) {
                                int g[3] = {c[0] * n, c[1] * n, c[2] * n};
                                g[axis] += side * n;
                                g[p] += i + di[e];
                                g[q] += j + dj[e];
                                k[e] = id(g[0], g[1], g[2]);
                            }
                            if (!side) std::swap(k[1], k[3]);
                            for (int e : {0, 1, 2, 0, 2, 3}) m.f.push_back(k[e]);
                        }
                }
        }
    return m;
}

Mesh tetrahedron() {
    Mesh m;
    m.v = {{1, 1, 1}, {1, -1, -1}, {-1, 1, -1}, {-1, -1, 1}};
    m.f = {0, 1, 2, 0, 3, 1, 0, 2, 3, 1, 3, 2};
    return m;
}

Mesh octahedron() {
    Mesh m;
    m.v = {{1, 0, 0}, {0, 1, 0}, {-1, 0, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}};
    m.f = {0, 1, 4, 1, 2, 4, 2, 3, 4, 3, 0, 4, 1, 0, 5, 2, 1, 5, 3, 2, 5, 0, 3, 5};
    return m;
}

/* Smooth union of n tori in a row. */
Mesh ring_chain(int n, uint32_t res) {
    const float width = 1.2f * (float)(n - 1) + 2.9f, voxel = width / (float)res;
    geomlib_sdf sdf;
    std::memset(&sdf, 0, sizeof(sdf));
    sdf.resolution[0] = sdf.resolution[1] = sdf.resolution[2] = res;
    sdf.voxel_size = voxel;
    sdf.origin = geomlib_vec3_create(-0.5f * width, -0.5f * width, -0.5f * width);
    sdf.extent = geomlib_vec3_create(width, width, width);
    sdf.total_voxels = (size_t)res * res * res;
    sdf.bounds.min = sdf.origin;
    sdf.bounds.max = geomlib_vec3_create(0.5f * width, 0.5f * width, 0.5f * width);
    std::vector<float> values(sdf.total_voxels);
    for (uint32_t z = 0; z < res; ++z)
        for (uint32_t y = 0; y < res; ++y)
            for (uint32_t x = 0; x < res; ++x) {
                float best = 1e30f;
                for (int k = 0; k < n; ++k) {
                    float px = sdf.origin.x + voxel * (float)x - 1.2f * ((float)k - 0.5f * (float)(n - 1));
                    float py = sdf.origin.y + voxel * (float)y, pz = sdf.origin.z + voxel * (float)z;
                    float ring = std::sqrt(px * px + py * py) - 0.8f;
                    best = std::min(best, std::sqrt(ring * ring + pz * pz) - 0.45f);
                }
                values[((size_t)z * res + y) * res + x] = best;
            }
    sdf.values = values.data();
    geomlib_trimesh out;
    geomlib_trimesh_init(&out, 0, 0);
    if (geomlib_sdf_extract_surface(&sdf, &out) != GEOMLIB_MESH_SUCCESS)
        std::fprintf(stderr, "quad_sweep: surface extraction failed\n");
    return from_trimesh(&out);
}

Mesh warped(Mesh m, float amount) {
    for (geomlib_vec3 &p : m.v) {
        geomlib_vec3 q = p;
        p.x = q.x + amount * std::sin(3.0f * q.y + 1.0f);
        p.y = q.y + amount * std::sin(3.0f * q.z + 2.0f);
        p.z = q.z + amount * std::sin(3.0f * q.x + 0.5f);
    }
    return m;
}

Mesh bumpy(Mesh m, float amount) {
    for (geomlib_vec3 &p : m.v) {
        float s = 1.0f + amount * std::sin(5.0f * p.x) * std::cos(4.0f * p.y + 1.0f) * std::sin(3.0f * p.z + 0.5f);
        p = geomlib_vec3_mul(p, s);
    }
    return m;
}

Mesh stretched(Mesh m, float x, float y, float z) {
    for (geomlib_vec3 &p : m.v) p = geomlib_vec3_create(p.x * x, p.y * y, p.z * z);
    return m;
}

/* Turn by three angles, then scale and move. */
Mesh placed(Mesh m, double a, double b, double c, double scale, geomlib_vec3 move) {
    for (geomlib_vec3 &p : m.v) {
        double x = p.x, y = p.y, z = p.z, t;
        t = std::cos(a) * x - std::sin(a) * y; y = std::sin(a) * x + std::cos(a) * y; x = t;
        t = std::cos(b) * y - std::sin(b) * z; z = std::sin(b) * y + std::cos(b) * z; y = t;
        t = std::cos(c) * z - std::sin(c) * x; x = std::sin(c) * z + std::cos(c) * x; z = t;
        p = geomlib_vec3_create((float)(scale * x) + move.x, (float)(scale * y) + move.y, (float)(scale * z) + move.z);
    }
    return m;
}

Mesh joined(Mesh a, const Mesh &b, float dx) {
    uint32_t base = (uint32_t)a.v.size();
    for (geomlib_vec3 p : b.v) { p.x += dx; a.v.push_back(p); }
    for (uint32_t i : b.f) a.f.push_back(base + i);
    return a;
}

Mesh grid(int nu, int nv, bool wrap, const std::function<geomlib_vec3(double, double)> &at) {
    Mesh m;
    int cols = wrap ? nu : nu + 1;
    for (int j = 0; j <= nv; ++j)
        for (int i = 0; i < cols; ++i) m.v.push_back(at((double)i / nu, (double)j / nv));
    for (int j = 0; j < nv; ++j)
        for (int i = 0; i < nu; ++i) {
            uint32_t a = (uint32_t)(j * cols + i), b = (uint32_t)(j * cols + (i + 1) % cols);
            uint32_t c = (uint32_t)((j + 1) * cols + (i + 1) % cols), d = (uint32_t)((j + 1) * cols + i);
            for (uint32_t k : {a, b, c, a, c, d}) m.f.push_back(k);
        }
    return m;
}

/* The grid without the cells whose center fails `keep`. */
Mesh cut_out(const Mesh &in, const std::function<bool(geomlib_vec3)> &keep) {
    Mesh m;
    std::vector<uint32_t> id(in.v.size(), UINT32_MAX);
    for (size_t t = 0; t + 5 < in.f.size(); t += 6) { /* two triangles per cell: a b c, a c d */
        geomlib_vec3 c = geomlib_vec3_mul(geomlib_vec3_add(in.v[in.f[t]], in.v[in.f[t + 2]]), 0.5f);
        if (!keep(c)) continue;
        for (size_t k = t; k < t + 6; ++k) {
            uint32_t v = in.f[k];
            if (id[v] == UINT32_MAX) { id[v] = (uint32_t)m.v.size(); m.v.push_back(in.v[v]); }
            m.f.push_back(id[v]);
        }
    }
    return m;
}

Mesh flat_grid(int n, double size) {
    return grid(n, n, false, [size](double u, double v) {
        return geomlib_vec3_create((float)(size * u), (float)(size * v), 0.0f); });
}

/* Plate with round holes: the cells inside are removed and the rim is moved onto the circle. */
Mesh plate_with_holes(int n, const std::vector<std::pair<double, double>> &at, double r) {
    auto dist = [&](geomlib_vec3 p, size_t k) { return std::hypot(p.x - at[k].first, p.y - at[k].second); };
    Mesh m = cut_out(flat_grid(n, 1.0), [&](geomlib_vec3 c) {
        for (size_t k = 0; k < at.size(); ++k) if (dist(c, k) < r) return false;
        return true; });
    for (geomlib_vec3 &p : m.v)
        for (size_t k = 0; k < at.size(); ++k) {
            double d = dist(p, k);
            if (d < r + 0.71 / n && d > 1e-9) {
                p.x = (float)(at[k].first + (p.x - at[k].first) * r / d);
                p.y = (float)(at[k].second + (p.y - at[k].second) * r / d);
            }
        }
    return m;
}

/* Disk of rings around a center vertex; `at(u, r)` with u and r in 0..1. */
Mesh polar(int n, int rings, const std::function<geomlib_vec3(double, double)> &at) {
    Mesh m;
    m.v.push_back(at(0, 0));
    for (int r = 1; r <= rings; ++r)
        for (int i = 0; i < n; ++i) m.v.push_back(at((double)i / n, (double)r / rings));
    auto id = [n](int r, int i) { return (uint32_t)(1 + (r - 1) * n + i % n); };
    for (int i = 0; i < n; ++i)
        for (uint32_t k : {0u, id(1, i), id(1, i + 1)}) m.f.push_back(k);
    for (int r = 1; r < rings; ++r)
        for (int i = 0; i < n; ++i)
            for (uint32_t k : {id(r, i), id(r + 1, i), id(r + 1, i + 1), id(r, i), id(r + 1, i + 1), id(r, i + 1)})
                m.f.push_back(k);
    return m;
}

Mesh polygon(int sides, int per_side, int rings) {
    return polar(sides * per_side, rings, [sides](double u, double r) {
        double t = u * sides, k = std::floor(t), w = t - k, a = 2 * kPi * k / sides, b = 2 * kPi * (k + 1) / sides;
        return geomlib_vec3_create((float)(r * ((1 - w) * std::cos(a) + w * std::cos(b))),
                                   (float)(r * ((1 - w) * std::sin(a) + w * std::sin(b))), 0.0f);
    });
}

/* The mesh without the triangles whose center lies within r of one of the points. */
Mesh punched(const Mesh &in, const std::vector<geomlib_vec3> &at, float r) {
    Mesh m;
    std::vector<uint32_t> id(in.v.size(), UINT32_MAX);
    for (size_t t = 0; t < in.f.size(); t += 3) {
        geomlib_vec3 c = geomlib_vec3_mul(geomlib_vec3_add(geomlib_vec3_add(in.v[in.f[t]], in.v[in.f[t + 1]]),
                                                           in.v[in.f[t + 2]]), 1.0f / 3.0f);
        bool cut = false;
        for (geomlib_vec3 p : at) cut = cut || geomlib_vec3_length(geomlib_vec3_sub(c, p)) < r;
        if (cut) continue;
        for (size_t k = t; k < t + 3; ++k) {
            uint32_t v = in.f[k];
            if (id[v] == UINT32_MAX) { id[v] = (uint32_t)m.v.size(); m.v.push_back(in.v[v]); }
            m.f.push_back(id[v]);
        }
    }
    return m;
}

/* Square with a cut from the middle of one side to the center. */
Mesh slit(int n) {
    Mesh m = flat_grid(n, 1.0);
    const int row = n / 2;
    for (int i = 0; i < n / 2; ++i) {
        uint32_t v = (uint32_t)(row * (n + 1) + i), copy = (uint32_t)m.v.size();
        m.v.push_back(m.v[v]);
        for (size_t k = (size_t)row * (size_t)n * 6; k < m.f.size(); ++k) if (m.f[k] == v) m.f[k] = copy;
    }
    return m;
}

Mesh moebius(int nu, int nv) {
    Mesh m = grid(nu, nv, false, [](double u, double v) {
        double a = 2 * kPi * u, w = 0.6 * (v - 0.5), r = 1 + w * std::cos(0.5 * a);
        return geomlib_vec3_create((float)(r * std::cos(a)), (float)(r * std::sin(a)), (float)(w * std::sin(0.5 * a)));
    });
    for (uint32_t &k : m.f)
        if (k % (uint32_t)(nu + 1) == (uint32_t)nu)
            k = (uint32_t)(nv - (int)(k / (uint32_t)(nu + 1))) * (uint32_t)(nu + 1);
    return m;
}

/* Interior vertices of a flat grid moved at random. */
Mesh shaken(int n) {
    Mesh m = flat_grid(n, 1.0);
    geomlib_pcg32 rng;
    geomlib_pcg32_init(&rng, 5u, 3u);
    for (geomlib_vec3 &p : m.v) {
        float dx = (float)(geomlib_pcg32_nextd(&rng) - 0.5), dy = (float)(geomlib_pcg32_nextd(&rng) - 0.5);
        if (p.x > 0.0f && p.x < 1.0f) p.x += 0.5f * dx / (float)n;
        if (p.y > 0.0f && p.y < 1.0f) p.y += 0.5f * dy / (float)n;
    }
    return m;
}

struct Rim {
    std::vector<std::pair<uint32_t, uint32_t>> edges;
    int loops = 0;
};

/* Edges with one face, and their connected groups. */
Rim rim(const uint32_t *f, size_t faces, int corners, size_t vertices) {
    std::vector<std::pair<uint32_t, uint32_t>> e;
    for (size_t i = 0; i < faces; ++i)
        for (int k = 0; k < corners; ++k) {
            uint32_t a = f[i * (size_t)corners + (size_t)k], b = f[i * (size_t)corners + (size_t)((k + 1) % corners)];
            e.push_back({std::min(a, b), std::max(a, b)});
        }
    std::sort(e.begin(), e.end());
    Rim out;
    std::vector<uint32_t> up(vertices);
    for (size_t i = 0; i < vertices; ++i) up[i] = (uint32_t)i;
    auto root = [&](uint32_t v) { while (up[v] != v) v = up[v] = up[up[v]]; return v; };
    std::vector<uint8_t> on(vertices, 0);
    for (size_t i = 0, j; i < e.size(); i = j) {
        for (j = i; j < e.size() && e[j] == e[i]; ++j) {}
        if (j - i != 1) continue;
        out.edges.push_back(e[i]);
        on[e[i].first] = on[e[i].second] = 1;
        up[root(e[i].first)] = root(e[i].second);
    }
    for (size_t i = 0; i < vertices; ++i) out.loops += on[i] && root((uint32_t)i) == i;
    return out;
}

/* Largest distance of the vertices and edge centers of rim a from rim b. */
double rim_distance(const Rim &a, const geomlib_vec3 *va, const Rim &b, const geomlib_vec3 *vb) {
    double worst = 0.0;
    for (const auto &e : a.edges)
        for (geomlib_vec3 p : {va[e.first], va[e.second], geomlib_vec3_mul(geomlib_vec3_add(va[e.first], va[e.second]), 0.5f)}) {
            double best = 1e30;
            for (const auto &g : b.edges) {
                geomlib_vec3 d = geomlib_vec3_sub(vb[g.second], vb[g.first]), w = geomlib_vec3_sub(p, vb[g.first]);
                double l = geomlib_vec3_dot(d, d), t = l > 0.0 ? geomlib_vec3_dot(d, w) / l : 0.0;
                t = std::max(0.0, std::min(1.0, t));
                best = std::min(best, (double)geomlib_vec3_length(geomlib_vec3_sub(w, geomlib_vec3_mul(d, (float)t))));
            }
            worst = std::max(worst, best);
        }
    return worst;
}

/* Boundary vertices with an angle under 135 or over 225 degrees. */
std::vector<uint32_t> sharp_corners(const Mesh &m, const Rim &r) {
    std::vector<double> sum(m.v.size(), 0.0);
    std::vector<uint8_t> on(m.v.size(), 0);
    std::vector<uint32_t> out;
    for (const auto &e : r.edges) on[e.first] = on[e.second] = 1;
    for (size_t t = 0; t < m.f.size(); t += 3)
        for (size_t k = 0; k < 3; ++k) {
            geomlib_vec3 o = m.v[m.f[t + k]], a = geomlib_vec3_sub(m.v[m.f[t + (k + 1) % 3]], o);
            geomlib_vec3 b = geomlib_vec3_sub(m.v[m.f[t + (k + 2) % 3]], o);
            sum[m.f[t + k]] += std::atan2(geomlib_vec3_length(geomlib_vec3_cross(a, b)), geomlib_vec3_dot(a, b));
        }
    for (size_t v = 0; v < sum.size(); ++v)
        if (on[v] && std::fabs(sum[v] - kPi) > 0.25 * kPi + 1e-4) out.push_back((uint32_t)v);
    return out;
}

uint64_t hash_bytes(uint64_t h, const void *data, size_t n) {
    const unsigned char *p = (const unsigned char *)data;
    for (size_t i = 0; i < n; ++i) h = (h ^ p[i]) * 1099511628211ull;
    return h;
}

/* V - E + F, and whether every edge has two faces. */
int euler(const Mesh &m, bool *closed) {
    std::vector<std::pair<uint32_t, uint32_t>> e;
    std::vector<uint8_t> used(m.v.size(), 0);
    for (size_t i = 0; i < m.f.size(); ++i) {
        uint32_t a = m.f[i], b = m.f[i % 3 == 2 ? i - 2 : i + 1];
        used[a] = 1;
        e.push_back({std::min(a, b), std::max(a, b)});
    }
    std::sort(e.begin(), e.end());
    *closed = true;
    size_t edges = 0;
    for (size_t i = 0, j; i < e.size(); i = j, ++edges) {
        for (j = i; j < e.size() && e[j] == e[i]; ++j) {}
        if (j - i != 2) *closed = false;
    }
    return (int)std::count(used.begin(), used.end(), (uint8_t)1) - (int)edges + (int)(m.f.size() / 3);
}

/* Independent streams keep the inputs identical across different shard counts. */
Mesh holdout_mesh(int id) {
    geomlib_pcg32 rng;
    geomlib_pcg32_init(&rng, 1000000u + (uint64_t)id, 83u);
    auto draw = [&](double a, double b) { return a + (b - a) * geomlib_pcg32_nextd(&rng); };
    int n = (int)draw(14, 22);
    Mesh m;
    if (id % 4 == 0) {
        double u = draw(0, 2*kPi), v = draw(0, 2*kPi), r = draw(0.34, 0.46);
        geomlib_vec3 center = geomlib_vec3_create((float)((1 + r*std::cos(v))*std::cos(u)),
            (float)(r*std::sin(v)), (float)((1 + r*std::cos(v))*std::sin(u)));
        m = punched(plain_torus(2*n, n, r), {center}, (float)draw(0.26, 0.44));
    } else {
        double x = draw(0.44, 0.56), y = draw(0.44, 0.56), r = draw(0.105, 0.16);
        double warp = draw(-0.12, 0.12);
        m = cut_out(flat_grid(n, 1.0), [&](geomlib_vec3 c) {
            if (id % 4 == 1) return std::hypot(c.x - x, c.y - y) < 0.25 + r;
            if (id % 4 == 2) return std::hypot(c.x - x, c.y - y) > r;
            return std::hypot(std::fabs(c.x - x) - 0.217, c.y - y) > r;
        });
        for (auto &p : m.v) p.z = (float)(warp * std::sin(kPi*p.x) * std::sin(kPi*p.y));
    }
    double a = draw(0, 2*kPi), b = draw(0, 2*kPi), c = draw(0, 2*kPi);
    return placed(m, a, b, c, 1.0, geomlib_vec3_create(0, 0, 0));
}

// Sample vertices and triangle centroids in each direction. Report the
// largest distance in requested edge lengths. Crease samples also include
// the endpoints and midpoint of every source edge with a >=45 degree fold.
struct Samples {
    double peak = 0, sum = 0;
    size_t count = 0;
    bool add(const geomlib_accel *acc, geomlib_vec3 p, double size) {
        float distance;
        geomlib_vec3 closest;
        if (!geomlib_accel_closest_point(acc, p, &closest, &distance, nullptr) || !std::isfinite(distance))
            return false;
        peak = std::max(peak, distance / size);
        sum += distance / size;
        ++count;
        return true;
    }
};

bool sample_surface(const geomlib_trimesh &mesh, const geomlib_accel *acc, double size,
                    Samples &surface, Samples *creases) {
    std::map<std::pair<uint32_t, uint32_t>, geomlib_vec3> normals;
    for (size_t i = 0; i < mesh.vertex_count; ++i)
        if (!surface.add(acc, mesh.vertices[i], size)) return false;
    for (size_t i = 0; i < mesh.triangle_count; ++i) {
        const uint32_t *f = mesh.indices + 3 * i;
        geomlib_vec3 a = mesh.vertices[f[0]], b = mesh.vertices[f[1]], c = mesh.vertices[f[2]];
        auto center = geomlib_vec3_mul(geomlib_vec3_add(a, geomlib_vec3_add(b, c)), 1.0f / 3);
        if (!surface.add(acc, center, size)) return false;
        if (!creases) continue;
        auto n = geomlib_vec3_normalize(geomlib_vec3_cross(geomlib_vec3_sub(b, a), geomlib_vec3_sub(c, a)));
        for (int k = 0; k < 3; ++k) {
            auto edge = std::minmax(f[k], f[(k + 1) % 3]);
            auto entry = normals.emplace(edge, n);
            if (entry.second || geomlib_vec3_dot(entry.first->second, n) > std::cos(kPi / 4)) continue;
            auto u = mesh.vertices[edge.first], v = mesh.vertices[edge.second];
            if (!creases->add(acc, u, size) || !creases->add(acc, v, size) ||
                !creases->add(acc, geomlib_vec3_mul(geomlib_vec3_add(u, v), 0.5f), size)) return false;
        }
    }
    return true;
}

void report_distance(const geomlib_trimesh &in, const geomlib_quadmesh &q, double size) {
    std::vector<uint32_t> faces;
    for (size_t i = 0; i < q.quad_count; ++i) {
        const uint32_t *f = q.quads + 4 * i;
        faces.insert(faces.end(), {f[0], f[1], f[2], f[0], f[2], f[3]});
    }
    if (q.triangle_count) faces.insert(faces.end(), q.triangles, q.triangles + 3 * q.triangle_count);
    geomlib_trimesh out = {};
    out.vertices = q.vertices;
    out.vertex_count = q.vertex_count;
    out.indices = faces.data();
    out.triangle_count = faces.size() / 3;
    Samples forward, reverse, sharp;
    auto *source = geomlib_accel_create(&in, GEOMLIB_ACCEL_BUILTIN);
    auto *target = geomlib_accel_create(&out, GEOMLIB_ACCEL_BUILTIN);
    bool ok = source && target && size > 0 &&
              sample_surface(in, target, size, forward, &sharp) &&
              sample_surface(out, source, size, reverse, nullptr);
    geomlib_accel_free(source);
    geomlib_accel_free(target);
    if (!ok || !forward.count || !reverse.count) {
        std::printf(" DISTANCE_ERROR");
        return;
    }
    std::printf(" in_max=%.6f out_max=%.6f in_mean=%.6f out_mean=%.6f", forward.peak, reverse.peak,
                forward.sum / forward.count, reverse.sum / reverse.count);
    if (sharp.count) std::printf(" crease_max=%.6f crease_mean=%.6f", sharp.peak, sharp.sum / sharp.count);
}

void run(const Case &c, const Mesh &m, int miq, int p5, bool timing, std::map<std::string, Totals> &totals, bool distance = false) {
    geomlib_trimesh in;
    std::memset(&in, 0, sizeof(in));
    in.vertices = const_cast<geomlib_vec3 *>(m.v.data());
    in.vertex_count = m.v.size();
    in.indices = const_cast<uint32_t *>(m.f.data());
    in.triangle_count = m.f.size() / 3;
    double area = 0.0, size = 0.0;
    for (size_t t = 0; t < in.triangle_count; ++t) {
        geomlib_vec3 a = m.v[m.f[3 * t]], b = m.v[m.f[3 * t + 1]], d = m.v[m.f[3 * t + 2]];
        area += 0.5 * geomlib_vec3_length(geomlib_vec3_cross(geomlib_vec3_sub(b, a), geomlib_vec3_sub(d, a)));
        size += geomlib_vec3_length(geomlib_vec3_sub(b, a)) + geomlib_vec3_length(geomlib_vec3_sub(d, b)) +
                geomlib_vec3_length(geomlib_vec3_sub(a, d));
    }
    size /= 3.0 * (double)in.triangle_count;
    const double want = area / (size * size), fit = c.around / size;

    bool closed = false;
    const int chi = euler(m, &closed);
    geomlib_quadremesh_params p = geomlib_quadremesh_params_default();
    p.use_miq = miq;
    p.field_p5 = p5;
    geomlib_quadmesh q;
    geomlib_quadmesh_stats st;
    std::memset(&q, 0, sizeof(q));
    std::memset(&st, 0, sizeof(st));
    auto t0 = std::chrono::steady_clock::now();
    const int rc = geomlib_quadrangulate_field(&in, &p, &q);
    const double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    bool valid = rc == GEOMLIB_MESH_SUCCESS && geomlib_quadmesh_validate(&q, &st) == GEOMLIB_MESH_SUCCESS;
    /* A one-sided surface has no orientation. */
    if (rc == GEOMLIB_MESH_SUCCESS && c.name == "moebius")
        valid = st.is_manifold && st.min_scaled_jacobian > 1e-6f;
    uint64_t h = 14695981039346656037ull;
    h = hash_bytes(h, q.vertices, q.vertex_count * sizeof(geomlib_vec3));
    h = hash_bytes(h, q.quads, q.quad_count * 4 * sizeof(uint32_t));
    h = hash_bytes(h, q.triangles, q.triangle_count * 3 * sizeof(uint32_t));

    double cover = 0.0, gap = 0.0;
    int loops_in = 0, loops_out = 0, lost = 0;
    bool paired = false;
    if (!closed && valid) {
        const Rim ri = rim(m.f.data(), m.f.size() / 3, 3, m.v.size()), ro = rim(q.quads, q.quad_count, 4, q.vertex_count);
        loops_in = ri.loops;
        loops_out = ro.loops;
        gap = ro.edges.empty() || ri.edges.empty() ? 99.0 :
              std::max(rim_distance(ri, m.v.data(), ro, q.vertices), rim_distance(ro, q.vertices, ri, m.v.data())) / size;
        for (size_t i = 0; i < q.quad_count; ++i) {
            geomlib_vec3 k[4];
            for (size_t j = 0; j < 4; ++j) k[j] = q.vertices[q.quads[4 * i + j]];
            cover += 0.5 * geomlib_vec3_length(geomlib_vec3_cross(geomlib_vec3_sub(k[2], k[0]), geomlib_vec3_sub(k[3], k[1])));
        }
        cover /= area;
        for (uint32_t v : sharp_corners(m, ri)) {
            float best = 1e30f;
            for (size_t i = 0; i < q.vertex_count; ++i)
                best = std::min(best, geomlib_vec3_length(geomlib_vec3_sub(q.vertices[i], m.v[v])));
            lost += best > 1e-3 * size;
        }
        geomlib_quadremesh_params pp = geomlib_quadremesh_params_default();
        geomlib_quadmesh w;
        std::memset(&w, 0, sizeof(w));
        pp.output_mode = GEOMLIB_QUAD_OUTPUT_ALL_QUAD;
        pp.target_edge_length = 2.0f * (float)size;
        if (geomlib_remesh_to_quads(&in, &pp, &w) == GEOMLIB_MESH_SUCCESS)
            paired = w.quad_count == q.quad_count && w.vertex_count == q.vertex_count;
        geomlib_quadmesh_free(&w);
    }

    const double ratio = (double)q.quad_count / want;
    Totals &sum = totals[c.group + (closed ? "" : " (open input)") + (p5 ? " p5" : "") + (miq ? " miq" : " field")];
    std::string notes;
    sum.runs++;
    sum.seconds += sec;
    sum.slowest = std::max(sum.slowest, sec);
    if (!valid) { sum.failed++; notes += " FAILED"; }
    else {
        if (closed && st.boundary_edges) { sum.open++; notes += " OPEN"; }
        else if (st.euler_characteristic != chi) { sum.wrong_topology++; notes += " TOPOLOGY"; }
        if (ratio < 0.75 || ratio > 1.33) { sum.wrong_size++; notes += " SIZE"; }
        if (st.mean_angle_deviation > 15.0f) {
            if (c.around > 0.0 && fit < 3.5) { sum.narrow++; notes += " NARROW"; }
            else { sum.skewed++; notes += " SKEWED"; }
        }
        if (closed && c.group == "holdout") {
            if (q.triangle_count) notes += " MIXED";
            if (!(st.min_scaled_jacobian > 0.2f)) notes += " JACOBIAN";
            if (!(st.min_corner_jacobian > 0.2f)) notes += " DENT";
        }
        if (!closed) {
            if (paired) { sum.paired++; notes += " PAIRED"; }
            if (loops_in != loops_out && st.euler_characteristic == chi) { sum.wrong_topology++; notes += " LOOPS"; }
            if (cover < (c.group == "holdout" ? 0.98 : 0.97) || cover > 1.03) { sum.uncovered++; notes += " COVER"; }
            if (c.group == "holdout" && st.min_corner_jacobian <= 0.2f) notes += " DENT";
            if (c.group == "holdout" && q.triangle_count) notes += " MIXED";
            if (gap > 0.15) { sum.gap++; notes += " GAP"; }
            if (lost) { sum.corners++; notes += " CORNERS"; }
            if (!(st.min_scaled_jacobian > 0.2f)) { sum.flat++; notes += " JACOBIAN"; }
        }
    }
    std::printf("%-26s %-5s p5=%d rc=%d tri=%zu want=%.0f Q=%zu T=%zu ratio=%.2f chi=%d/%d bnd=%zu irr=%zu "
                "angles=%.0f..%.0f dev=%.1f jac=%.3f/%.3f hash=%016llx",
                c.name.c_str(), miq ? "miq" : "field", p5, rc, in.triangle_count, want, q.quad_count,
                q.triangle_count, ratio, st.euler_characteristic, chi, st.boundary_edges, st.irregular_vertices,
                st.min_angle, st.max_angle, st.mean_angle_deviation, st.min_scaled_jacobian,
                st.mean_scaled_jacobian, (unsigned long long)h);
    if (c.around > 0.0) std::printf(" fit=%.1f", fit);
    if (!closed) std::printf(" corner=%.2f cover=%.3f gap=%.2f loops=%d/%d lost=%d", st.min_corner_jacobian, cover, gap, loops_out, loops_in, lost);
    if (distance) {
#ifdef __linux__
        // ru_maxrss can include the Python archive reader's pre-exec
        // footprint. VmHWM belongs to this process image.
        if (auto *status = std::fopen("/proc/self/status", "r")) {
            char line[256];
            unsigned long peak;
            while (std::fgets(line, sizeof(line), status)) {
                if (std::sscanf(line, "VmHWM: %lu kB", &peak) != 1) continue;
                std::printf(" rss_kib=%lu", peak);
                break;
            }
            std::fclose(status);
        }
#endif
        if (valid && closed)
            std::printf(" corner=%.6f min_scaled=%.6f mean_scaled=%.6f mean_dev=%.6f",
                        st.min_corner_jacobian, st.min_scaled_jacobian, st.mean_scaled_jacobian,
                        st.mean_angle_deviation);
        if (valid) report_distance(in, q, size);
    }
    if (timing) std::printf(c.group == "holdout" ? " time=%.6f" : " time=%.3f", sec);
    std::printf("%s\n", notes.c_str());
    std::fflush(stdout);
    geomlib_quadmesh_free(&q);
}

std::vector<Case> make_cases(int tori) {
    std::vector<Case> out;
    auto add = [&](const char *group, const std::string &name, std::function<Mesh()> make, double around = 0.0) {
        out.push_back({group, name, std::move(make), around});
    };
    for (int i = 0; i < tori; ++i) {
        geomlib_pcg32 rng;
        geomlib_pcg32_init(&rng, 1000u + (uint64_t)i, 7u);
        auto uni = [&](double lo, double hi) { return lo + (hi - lo) * geomlib_pcg32_nextd(&rng); };
        int nu = (int)uni(10, 49), nv = (int)uni(6, 25);
        double r = uni(0.1, 0.7), uneven = i % 3 == 1 ? uni(0.05, 0.3) : 0.0, noise = i % 4 == 2 ? uni(0.01, 0.08) : 0.0;
        double twist = i % 5 == 3 ? (uni(0, 1) < 0.5 ? 1.0 : 2.0) : 0.0, wave = std::floor(uni(1, 5));
        float sx = i % 2 ? (float)uni(0.6, 1.8) : 1.0f;
        double a = uni(0, 6.28), b = uni(0, 6.28), c = uni(0, 6.28);
        uint64_t seed = (uint64_t)i;
        add("tori", "torus-" + std::to_string(i), [=]() {
            geomlib_pcg32 n;
            geomlib_pcg32_init(&n, seed, 11u);
            Mesh m = torus(nu, nv, [&](double u, double) {
                return r * (1.0 + uneven * std::sin(wave * u)) * (1.0 + noise * (2.0 * geomlib_pcg32_nextd(&n) - 1.0));
            }, twist);
            return placed(stretched(std::move(m), sx, 1.0f, 1.0f), a, b, c, 1.0, geomlib_vec3_create(0, 0, 0));
        }, 2.0 * kPi * r * (1.0 - uneven));
    }

    struct Shape { const char *name; std::function<Mesh()> make; };
    const std::vector<Shape> shapes = {
        {"sphere-16x8", [] { return sphere(16, 8); }},
        {"sphere-24x12", [] { return sphere(24, 12); }},
        {"sphere-32x16", [] { return sphere(32, 16); }},
        {"sphere-64x32", [] { return sphere(64, 32); }},
        {"ellipsoid", [] { return stretched(sphere(48, 24), 1.0f, 1.6f, 0.7f); }},
        {"bumpy", [] { return bumpy(sphere(48, 24), 0.15f); }},
        {"cube", [] { return blocks({"#"}, 6); }},
        {"torus-24x16", [] { return plain_torus(24, 16, 0.35); }},
        {"torus-64x32", [] { return plain_torus(64, 32, 0.35); }},
        {"genus2", [] { return ring_chain(2, 34); }},
        {"genus2-warp", [] { return warped(ring_chain(2, 34), 0.03f); }}};
    for (const Shape &s : shapes)
        for (int k = 0; k < 4; ++k) {
            const double a[4] = {0, 0.7, 1.5707963267948966, 2.5}, b[4] = {0, 0.4, 0, 1.1}, c[4] = {0, 0.9, 0, 2.2};
            const double scale[4] = {1, 1, 1, 7.5};
            auto make = s.make;
            add("turned", std::string(s.name) + "@" + std::to_string(k), [=]() {
                return placed(make(), a[k], b[k], c[k], scale[k],
                              geomlib_vec3_create(k == 3 ? 3.0f : 0.0f, k == 3 ? -2.0f : 0.0f, 0.0f));
            });
        }

    add("closed", "tetrahedron", [] { return tetrahedron(); });
    add("closed", "octahedron", [] { return octahedron(); });
    add("closed", "cube-12", [] { return blocks({"#"}, 1); });
    add("closed", "cube-48", [] { return blocks({"#"}, 2); });
    add("closed", "bar", [] { return blocks({"####"}, 4); });
    add("closed", "sphere-8x5", [] { return sphere(8, 5); });
    add("closed", "sphere-96x48", [] { return sphere(96, 48); });
    add("closed", "sphere-128x64", [] { return sphere(128, 64); });
    add("closed", "needle", [] { return stretched(sphere(32, 24), 0.2f, 2.0f, 0.2f); });
    add("closed", "coin", [] { return stretched(sphere(48, 24), 1.0f, 0.15f, 1.0f); });
    add("closed", "block-genus1", [] { return blocks({"###", "#.#", "###"}, 3); });
    add("closed", "block-genus2", [] { return blocks({"#####", "#.#.#", "#####"}, 2); });
    add("closed", "block-genus3", [] { return blocks({"#######", "#.#.#.#", "#######"}, 2); });
    add("closed", "rings-genus2-26", [] { return ring_chain(2, 26); });
    add("closed", "rings-genus2-warp02", [] { return warped(ring_chain(2, 34), 0.02f); });
    add("closed", "rings-genus2-warp035", [] { return warped(ring_chain(2, 34), 0.035f); });
    add("closed", "rings-genus2-warp05", [] { return warped(ring_chain(2, 34), 0.05f); });
    add("closed", "rings-genus3", [] { return ring_chain(3, 36); });
    add("parts", "two-spheres", [] { return joined(sphere(16, 8), sphere(16, 8), 3.0f); });
    add("parts", "sphere-and-torus", [] { return joined(sphere(16, 8), plain_torus(24, 12, 0.35), 4.0f); });
    add("parts", "two-tori", [] { return joined(plain_torus(24, 12, 0.35), plain_torus(24, 12, 0.35), 4.0f); });
    add("parts", "sphere-and-disk", [] {
        return joined(sphere(24, 12), grid(12, 12, false, [](double u, double v) {
            return geomlib_vec3_create((float)u, (float)v, 0.0f); }), 3.0f);
    });

    add("open", "plane", [] {
        return grid(12, 12, false, [](double u, double v) { return geomlib_vec3_create((float)u, (float)v, 0.0f); });
    });
    add("open", "plane-xz", [] {
        return grid(12, 12, false, [](double u, double v) { return geomlib_vec3_create((float)v, 0.0f, (float)u); });
    });
    add("open", "saddle", [] {
        return grid(20, 20, false, [](double u, double v) {
            double x = 2 * u - 1, y = 2 * v - 1;
            return geomlib_vec3_create((float)x, (float)(0.4 * (x * x - y * y)), (float)y);
        });
    });
    add("open", "tube", [] {
        return grid(32, 16, true, [](double u, double v) {
            return geomlib_vec3_create((float)(0.4 * std::cos(2 * kPi * u)), (float)(1.2 * v),
                                       (float)(0.4 * std::sin(2 * kPi * u)));
        });
    });
    add("open", "dome", [] {
        return grid(32, 12, true, [](double u, double v) {
            double t = 0.15 + 1.2 * v;
            return geomlib_vec3_create((float)(std::sin(t) * std::cos(2 * kPi * u)), (float)std::cos(t),
                                       (float)(std::sin(t) * std::sin(2 * kPi * u)));
        });
    });
    const std::vector<std::pair<double, double>> one = {{0.5, 0.5}}, four = {{0.25, 0.25}, {0.75, 0.25}, {0.25, 0.75}, {0.75, 0.75}};
    auto box = [](geomlib_vec3 c, double x, double y, double h) { return std::fabs(c.x - x) < h && std::fabs(c.y - y) < h; };
    const std::vector<Shape> sheets = {
        {"L-shape", [] { return cut_out(flat_grid(16, 1.0), [](geomlib_vec3 c) { return c.x < 0.5f || c.y < 0.5f; }); }},
        {"square-hole", [=] { return cut_out(flat_grid(24, 1.0), [=](geomlib_vec3 c) { return !box(c, 0.5, 0.5, 0.125); }); }},
        {"annulus", [] { return grid(40, 9, true, [](double u, double v) {
            double r = 1 - 0.65 * v;
            return geomlib_vec3_create((float)(r * std::cos(2 * kPi * u)), (float)(r * std::sin(2 * kPi * u)), 0.0f); }); }},
        {"disk", [] { return polar(36, 9, [](double u, double r) {
            return geomlib_vec3_create((float)(r * std::cos(2 * kPi * u)), (float)(r * std::sin(2 * kPi * u)), 0.0f); }); }},
        {"half-sphere", [] { return polar(40, 10, [](double u, double r) {
            double t = 0.5 * kPi * r;
            return geomlib_vec3_create((float)(std::sin(t) * std::cos(2 * kPi * u)),
                                       (float)(std::sin(t) * std::sin(2 * kPi * u)), (float)std::cos(t)); }); }},
        {"torus-hole", [] { return punched(plain_torus(40, 20, 0.4), {geomlib_vec3_create(1.4f, 0, 0)}, 0.35f); }}};
    for (const Shape &s : sheets)
        for (int k = 0; k < 3; ++k) {
            auto make = s.make;
            add("open", std::string(s.name) + (k ? "@" + std::to_string(k) : ""), [=]() {
                if (k == 0) return make();
                return placed(make(), k == 1 ? 0.7 : 2.5, k == 1 ? 0.4 : 1.1, k == 1 ? 0.9 : 2.2, k == 1 ? 1.0 : 7.5,
                              geomlib_vec3_create(k == 2 ? 3.0f : 0.0f, k == 2 ? -2.0f : 0.0f, 0.0f));
            });
        }
    add("open", "two-square-holes", [=] { return cut_out(flat_grid(32, 1.0), [=](geomlib_vec3 c) {
        return !box(c, 0.25, 0.5, 0.09) && !box(c, 0.75, 0.5, 0.09); }); });
    add("open", "T-shape", [] { return cut_out(flat_grid(18, 1.0), [](geomlib_vec3 c) {
        return c.y > 0.66f || std::fabs(c.x - 0.5f) < 0.17f; }); });
    add("open", "triangle", [] { return polygon(3, 10, 9); });
    add("open", "pentagon", [] { return polygon(5, 8, 9); });
    add("open", "hexagon", [] { return polygon(6, 7, 9); });
    add("open", "octagon", [] { return polygon(8, 5, 9); });
    add("open", "widening-tube", [] { return grid(40, 14, true, [](double u, double v) {
        double r = 0.2 + 0.6 * v;
        return geomlib_vec3_create((float)(r * std::cos(2 * kPi * u)), (float)(r * std::sin(2 * kPi * u)), (float)(1.2 * v)); }); });
    add("open", "round-hole", [=] { return plate_with_holes(24, one, 0.2); });
    add("open", "four-round-holes", [=] { return plate_with_holes(40, four, 0.1); });
    add("open", "small-round-holes", [=] { return plate_with_holes(24, four, 0.07); });
    add("open", "jagged-disk", [] { return cut_out(flat_grid(24, 1.0), [](geomlib_vec3 c) {
        return std::hypot(c.x - 0.5, c.y - 0.5) < 0.45; }); });
    add("open", "slit", [] { return slit(16); });
    add("open", "shaken-plane", [] { return shaken(16); });
    add("open", "plane-coarse", [] { return flat_grid(3, 1.0); });
    add("open", "two-triangles", [] { return flat_grid(1, 1.0); });
    add("open", "strip", [] { return grid(20, 1, false, [](double u, double v) {
        return geomlib_vec3_create((float)u, (float)(0.05 * v), 0.0f); }); });
    add("open", "long-strip", [] { return grid(48, 4, false, [](double u, double v) {
        return geomlib_vec3_create((float)(3 * std::cos(2 * u)), (float)(3 * std::sin(2 * u)), (float)(0.5 * v)); }); });
    add("open", "tube-coarse", [] { return grid(8, 3, true, [](double u, double v) {
        return geomlib_vec3_create((float)(0.4 * std::cos(2 * kPi * u)), (float)(0.4 * std::sin(2 * kPi * u)), (float)v); }); });
    add("open", "disk-coarse", [] { return polar(8, 2, [](double u, double r) {
        return geomlib_vec3_create((float)(r * std::cos(2 * kPi * u)), (float)(r * std::sin(2 * kPi * u)), 0.0f); }); });
    add("open", "moebius", [] { return moebius(48, 6); });
    add("open", "sphere-3-holes", [] { return punched(sphere(40, 20), {geomlib_vec3_create(1, 0, 0),
        geomlib_vec3_create(-0.5f, 0.0f, 0.866f), geomlib_vec3_create(-0.5f, 0.0f, -0.866f)}, 0.4f); });
    add("open", "genus2-hole", [] { return punched(ring_chain(2, 30), {geomlib_vec3_create(1.8f, 0.0f, 0.0f)}, 0.4f); });
    add("open", "two-sheets", [] { return joined(flat_grid(12, 1.0), flat_grid(12, 1.0), 2.0f); });
    return out;
}

} /* namespace */

int main(int argc, char **argv) {
    std::map<std::string, Totals> totals;
    if ((argc == 2 || (argc == 3 && std::string(argv[2]) == "--distance")) && std::string(argv[1]) == "--off-stdin") {
        std::vector<char> bytes;
        char buf[8192];
        while (size_t n = std::fread(buf, 1, sizeof(buf), stdin)) {
            if (bytes.size() + n > 64 * 1024 * 1024) return 2;
            bytes.insert(bytes.end(), buf, buf + n);
        }
        geomlib_trimesh mesh{};
        if (bytes.empty() || std::ferror(stdin) ||
            geomlib_mesh_load_mem(&mesh, "off", bytes.data(), bytes.size()) != GEOMLIB_IO_SUCCESS) return 2;
        std::vector<char>().swap(bytes);
        Mesh m = from_trimesh(&mesh);
        if (m.f.empty()) return 2;
        for (const auto &v : m.v)
            if (!std::isfinite(v.x) || !std::isfinite(v.y) || !std::isfinite(v.z)) return 2;
        run({"holdout", "external", {}}, m, 0, 1, true, totals, argc == 3);
        return 0;
    }
    int part = 0, parts = 1, tori = 300, holdout = 0;
    bool timing = true;
    std::string only;
    std::vector<std::string> groups;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--part" && i + 2 < argc) {
            part = std::atoi(argv[++i]);
            parts = std::atoi(argv[++i]);
        } else if (a == "--tori" && i + 1 < argc) tori = std::atoi(argv[++i]);
        else if (a == "--holdout" && i + 1 < argc) {
            holdout = std::atoi(argv[++i]);
            if (holdout <= 0) return 2;
        } else if (a == "--only" && i + 1 < argc) only = argv[++i];
        else if (a == "--no-time") timing = false;
        else if (a[0] != '-') groups.push_back(a);
        else parts = 0;
    }
    if (parts < 1 || part < 0 || part >= parts || (holdout && !groups.empty())) {
        std::fprintf(stderr, "usage: quad_sweep [--part I N] [--tori N] [--only TEXT] [--no-time] [--holdout N | tori|turned|closed|parts|open ...]\n");
        return 2;
    }
    if (holdout) {
        const char *family[] = {"torus", "disk", "one", "two"};
        for (int64_t i = part; i < holdout; i += parts) {
            std::string name = std::string(family[i % 4]) + "-" + std::to_string(i);
            if (name.find(only) == std::string::npos)
                continue;
            run({"holdout", name, {}}, holdout_mesh((int)i), 0, 1, timing, totals);
        }
        return 0;
    }
    int index = 0;
    for (const Case &c : make_cases(tori)) {
        if (!groups.empty() && std::find(groups.begin(), groups.end(), c.group) == groups.end()) continue;
        if (c.name.find(only) == std::string::npos) continue;
        if (index++ % parts != part) continue;
        Mesh m = c.make();
        for (int miq = 0; miq < 2; ++miq) {
            run(c, m, miq, 1, timing, totals);
            if (c.group != "tori" && c.group != "turned") run(c, m, miq, 0, timing, totals);
        }
    }
    for (const auto &t : totals) {
        const Totals &s = t.second;
        std::printf("TOTAL %-30s runs=%d failed=%d open=%d topology=%d size=%d skewed=%d narrow=%d", t.first.c_str(),
                    s.runs, s.failed, s.open, s.wrong_topology, s.wrong_size, s.skewed, s.narrow);
        if (t.first.find("(open input)") != std::string::npos)
            std::printf(" paired=%d cover=%d gap=%d corners=%d jacobian=%d", s.paired, s.uncovered, s.gap, s.corners, s.flat);
        if (timing) std::printf(" time=%.1f slowest=%.1f", s.seconds, s.slowest);
        std::printf("\n");
    }
    return 0;
}
