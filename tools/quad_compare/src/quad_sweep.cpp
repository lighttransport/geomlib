/*
 * quad_sweep - runs geomlib_quadrangulate_field over many shapes and prints one row
 * per run, so that two versions of the library can be compared row by row.
 *
 * Usage: quad_sweep [--part I N] [--tori N] [--only TEXT] [--no-time] [group ...]
 *   groups: tori turned closed parts open (default: all)
 *   --part I N   run only every Nth case, starting with case I (0-based)
 *   --tori N     number of random tori (default 300)
 *   --only TEXT  run only the cases with TEXT in their name
 *   --no-time    leave out the times, so that the output can be compared with diff
 *
 * `want` is area / size^2, the number of quads that the requested size asks for. `dev` is
 * the mean deviation of the corners from 90 degrees. `hash` covers all output bytes.
 */
#include <geomlib/geomlib_mesh.h>
#include <geomlib/geomlib_quadremesh.h>
#include <geomlib/geomlib_random.h>
#include <geomlib/geomlib_sdf.h>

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

void run(const Case &c, const Mesh &m, int miq, int p5, bool timing, std::map<std::string, Totals> &totals) {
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
    const bool valid = rc == GEOMLIB_MESH_SUCCESS && geomlib_quadmesh_validate(&q, &st) == GEOMLIB_MESH_SUCCESS;
    uint64_t h = 14695981039346656037ull;
    h = hash_bytes(h, q.vertices, q.vertex_count * sizeof(geomlib_vec3));
    h = hash_bytes(h, q.quads, q.quad_count * 4 * sizeof(uint32_t));
    h = hash_bytes(h, q.triangles, q.triangle_count * 3 * sizeof(uint32_t));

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
    }
    std::printf("%-26s %-5s p5=%d rc=%d tri=%zu want=%.0f Q=%zu T=%zu ratio=%.2f chi=%d/%d bnd=%zu irr=%zu "
                "angles=%.0f..%.0f dev=%.1f jac=%.3f/%.3f hash=%016llx",
                c.name.c_str(), miq ? "miq" : "field", p5, rc, in.triangle_count, want, q.quad_count,
                q.triangle_count, ratio, st.euler_characteristic, chi, st.boundary_edges, st.irregular_vertices,
                st.min_angle, st.max_angle, st.mean_angle_deviation, st.min_scaled_jacobian,
                st.mean_scaled_jacobian, (unsigned long long)h);
    if (c.around > 0.0) std::printf(" fit=%.1f", fit);
    if (timing) std::printf(" time=%.3f", sec);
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
    return out;
}

} /* namespace */

int main(int argc, char **argv) {
    int part = 0, parts = 1, tori = 300;
    bool timing = true;
    std::string only;
    std::vector<std::string> groups;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--part" && i + 2 < argc) {
            part = std::atoi(argv[++i]);
            parts = std::atoi(argv[++i]);
        } else if (a == "--tori" && i + 1 < argc) tori = std::atoi(argv[++i]);
        else if (a == "--only" && i + 1 < argc) only = argv[++i];
        else if (a == "--no-time") timing = false;
        else if (a[0] != '-') groups.push_back(a);
        else parts = 0;
    }
    if (parts < 1 || part < 0 || part >= parts) {
        std::fprintf(stderr, "usage: quad_sweep [--part I N] [--tori N] [--only TEXT] [--no-time] [tori|turned|closed|parts|open ...]\n");
        return 2;
    }
    std::map<std::string, Totals> totals;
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
        if (timing) std::printf(" time=%.1f slowest=%.1f", s.seconds, s.slowest);
        std::printf("\n");
    }
    return 0;
}
