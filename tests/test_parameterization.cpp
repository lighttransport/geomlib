/*
 * Wave 1 parameterization tests: cotangent harmonic, free-boundary LSCM and
 * ARAP UV on a triangulated disk, plus honest distortion statistics.
 */
#include <geomlib/geomlib_parameterization.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <set>
#include <utility>
#include <vector>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

static geomlib_trimesh make_disk(size_t segments)
{
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, segments + 1, segments);
    geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(0, 0, 0), 0, 0);
    for (size_t i = 0; i < segments; ++i) {
        float a = 2.0f * 3.14159265f * (float)i / (float)segments;
        geomlib_trimesh_add_vertex(&m,
            geomlib_vec3_create(cosf(a), sinf(a), 0.02f * sinf(3*a)), 0, 0);
    }
    for (size_t i = 0; i < segments; ++i)
        geomlib_trimesh_add_triangle(&m, 0, (uint32_t)(i+1), (uint32_t)((i+1)%segments+1));
    return m;
}

static void check_uvs_valid(const geomlib_trimesh *m, const geomlib_uv_coords *uv,
                            const char *name)
{
    for (size_t i = 0; i < uv->vertex_count; ++i) {
        if (!std::isfinite(uv->uvs[i].x) || !std::isfinite(uv->uvs[i].y)) {
            std::printf("FAIL %s: non-finite UV at %zu\n", name, i);
            failures++;
            return;
        }
    }
    geomlib_param_stats stats;
    geomlib_compute_param_stats(m, uv, &stats);
    check(!stats.has_flips, name);
    check(stats.area_distortion >= 0.0f && std::isfinite(stats.area_distortion), "area distortion finite");
    check(stats.stretch_L2 > 0.0f && std::isfinite(stats.stretch_L2), "stretch L2 positive");
    check(stats.angle_distortion >= 0.0f, "angle distortion non-negative");
}

static geomlib_trimesh make_torus(float R, float r, int nu, int nv)
{
    geomlib_trimesh m;
    const float pi = 3.14159265f;
    geomlib_trimesh_init(&m, (size_t)nu * nv, (size_t)nu * nv * 2);
    for (int j = 0; j < nv; ++j)
        for (int i = 0; i < nu; ++i) {
            float a = 2 * pi * i / nu, b = 2 * pi * j / nv;
            float rr = R + r * cosf(b);
            geomlib_trimesh_add_vertex(&m,
                geomlib_vec3_create(rr * cosf(a), rr * sinf(a), r * sinf(b)), 0, 0);
        }
    for (int j = 0; j < nv; ++j)
        for (int i = 0; i < nu; ++i) {
            uint32_t a = (uint32_t)(j * nu + i), b = (uint32_t)(j * nu + (i + 1) % nu);
            uint32_t c = (uint32_t)(((j + 1) % nv) * nu + (i + 1) % nu), d = (uint32_t)(((j + 1) % nv) * nu + i);
            geomlib_trimesh_add_triangle(&m, a, b, c);
            geomlib_trimesh_add_triangle(&m, a, c, d);
        }
    return m;
}

static geomlib_trimesh make_annulus(int n)
{
    const float pi = 3.14159265f;
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, (size_t)2 * n, (size_t)2 * n);
    for (int i = 0; i < n; ++i) {
        float a = 2 * pi * i / n;
        geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(cosf(a), sinf(a), 0), 0, 0);
    }
    for (int i = 0; i < n; ++i) {
        float a = 2 * pi * i / n;
        geomlib_trimesh_add_vertex(&m, geomlib_vec3_create(0.5f * cosf(a), 0.5f * sinf(a), 0), 0, 0);
    }
    for (int i = 0; i < n; ++i) {
        uint32_t o0 = (uint32_t)i, o1 = (uint32_t)((i + 1) % n);
        uint32_t i0 = (uint32_t)(n + i), i1 = (uint32_t)(n + (i + 1) % n);
        geomlib_trimesh_add_triangle(&m, o0, o1, i1);
        geomlib_trimesh_add_triangle(&m, o0, i1, i0);
    }
    return m;
}

/* Topology of the cut mesh, reconstructing gluing from the seam set: a
 * directed half-edge is glued to its reverse unless the input edge is a seam.
 * The cut surface is a disk iff chi = 1 and the boundary half-edges form one
 * closed walk (each boundary vertex has one in and one out half-edge). */
struct Topo {
    int chi;
    size_t boundary_halfedges;
    bool directed_unique;
    bool boundary_loop;
};

static Topo topology(const geomlib_trimesh &m, const geomlib_trimesh &cut,
                     const uint32_t *orig, const uint32_t *seams, size_t seam_count)
{
    std::set<std::pair<uint32_t, uint32_t> > seamset;
    std::map<std::pair<uint32_t, uint32_t>, size_t> dir;
    std::map<uint32_t, int> indeg, outdeg;
    Topo t = {0, 0, true, true};
    for (size_t i = 0; i < seam_count; ++i) {
        uint32_t a = seams[2 * i], b = seams[2 * i + 1];
        seamset.insert(std::make_pair(std::min(a, b), std::max(a, b)));
    }
    for (size_t f = 0; f < cut.triangle_count; ++f)
        for (int i = 0; i < 3; ++i) {
            uint32_t a = cut.indices[3 * f + i], b = cut.indices[3 * f + (i + 1) % 3];
            if (!dir.insert(std::make_pair(std::make_pair(a, b), f)).second) t.directed_unique = false;
        }
    for (auto &kv : dir) {
        uint32_t a = kv.first.first, b = kv.first.second;
        bool twin = dir.count(std::make_pair(b, a)) > 0;
        uint32_t oa = orig[a], ob = orig[b];
        bool glued = twin && !seamset.count(std::make_pair(std::min(oa, ob), std::max(oa, ob)));
        if (!glued) {
            ++t.boundary_halfedges;
            ++outdeg[a];
            ++indeg[b];
        }
    }
    for (auto &kv : indeg) {
        uint32_t v = kv.first;
        if (kv.second != 1 || outdeg[v] != 1) t.boundary_loop = false;
    }
    if (indeg.empty() || indeg.size() != outdeg.size()) t.boundary_loop = false;
    {
        size_t e = (3 * cut.triangle_count + t.boundary_halfedges) / 2;
        if ((3 * cut.triangle_count + t.boundary_halfedges) % 2) t.boundary_loop = false;
        t.chi = (int)cut.vertex_count - (int)e + (int)cut.triangle_count;
    }
    (void)m;
    return t;
}

static void check_cut(const geomlib_trimesh &m, const char *name)
{
    uint32_t *seams = NULL, *seams2 = NULL, *orig = NULL;
    size_t ns = 0, ns2 = 0;
    geomlib_trimesh cut = {};

    check(geomlib_compute_cut_graph(&m, &seams, &ns) == GEOMLIB_MESH_SUCCESS, name);
    std::printf("%s: %zu seam edges\n", name, ns);
    check(ns > 0, "cut graph is non-empty");
    check(geomlib_cut_mesh(&m, seams, ns, &cut, &orig) == GEOMLIB_MESH_SUCCESS, "cut_mesh rc");
    Topo t = topology(m, cut, orig, seams, ns);
    std::printf("%s: cut V=%zu F=%zu chi=%d boundary half-edges=%zu\n", name, cut.vertex_count,
                cut.triangle_count, t.chi, t.boundary_halfedges);
    check(t.chi == 1, "cut mesh has disk Euler characteristic");
    check(t.directed_unique, "cut mesh has no repeated directed edge");
    check(t.boundary_loop, "cut boundary is one closed walk");
    check(cut.triangle_count == m.triangle_count, "cut keeps every triangle");
    check(cut.vertex_count >= m.vertex_count, "cut does not merge vertices");

    bool cover = orig != NULL;
    std::vector<int> seen(m.vertex_count, 0);
    if (orig)
        for (size_t i = 0; i < cut.vertex_count; ++i) {
            if (orig[i] >= m.vertex_count) cover = false;
            else seen[orig[i]]++;
        }
    for (size_t i = 0; i < m.vertex_count; ++i)
        if (!seen[i]) cover = false;
    check(cover, "orig map covers every input vertex");

    check(geomlib_compute_cut_graph(&m, &seams2, &ns2) == GEOMLIB_MESH_SUCCESS, "cut graph rerun");
    check(ns == ns2 && (ns == 0 || std::memcmp(seams, seams2, 2 * ns * sizeof(uint32_t)) == 0),
          "cut graph is deterministic");

    free(seams);
    free(seams2);
    free(orig);
    geomlib_trimesh_free(&cut);
}

int main(void)
{
    geomlib_trimesh disk = make_disk(12);

    /* Cotangent harmonic with a circular boundary. */
    {
        geomlib_uv_coords uv = geomlib_uv_coords_create(disk.vertex_count, disk.triangle_count);
        check(geomlib_parameterize_harmonic(&disk, GEOMLIB_BOUNDARY_CIRCLE, &uv) ==
              GEOMLIB_MESH_SUCCESS, "harmonic rc");
        check_uvs_valid(&disk, &uv, "harmonic has no flips");
        check(std::fabs(uv.uvs[1].x - 1.0f) < 1e-5f && std::fabs(uv.uvs[1].y - 0.5f) < 1e-5f,
              "harmonic pins first boundary vertex to circle");
        geomlib_compute_param_distortion(&disk, &uv);
        geomlib_param_stats stats;
        geomlib_compute_param_stats(&disk, &uv, &stats);
        check(stats.area_distortion > 0.0f, "area distortion computed");
        geomlib_uv_coords_free(&uv);
    }

    /* Free-boundary LSCM: only two vertices pinned. */
    {
        geomlib_uv_coords uv = geomlib_uv_coords_create(disk.vertex_count, disk.triangle_count);
        check(geomlib_parameterize_lscm_free(&disk, 1, 7, &uv) == GEOMLIB_MESH_SUCCESS,
              "lscm free rc");
        check_uvs_valid(&disk, &uv, "lscm free has no flips");
        check(std::fabs(uv.uvs[1].x) < 1e-4f && std::fabs(uv.uvs[1].y) < 1e-4f,
              "lscm pins first vertex at origin");
        check(std::fabs(uv.uvs[7].x - 1.0f) < 1e-4f, "lscm pins second vertex at (1,0)");
        geomlib_uv_coords_free(&uv);
    }

    /* LSCM flattens a flat sheet without distortion, whatever its size and
     * direction. The iterative solver got the large one wrong. */
    for (int k = 0; k < 6; ++k) {
        geomlib_trimesh sheet;
        geomlib_create_plane(&sheet, 4.0f, 1.0f, k < 3 ? 1 : k < 5 ? 12 : 90);
        for (size_t i = 0; i < sheet.vertex_count; ++i) {
            geomlib_vec3 p = sheet.vertices[i];
            float c = std::cos(0.7f * k), s = std::sin(0.7f * k);
            sheet.vertices[i] = {c * p.x - s * p.z, 0.3f * p.x + p.y, s * p.x + c * p.z};
        }
        geomlib_uv_coords uv = geomlib_uv_coords_create(sheet.vertex_count, sheet.triangle_count);
        geomlib_param_params params = geomlib_param_params_default(GEOMLIB_PARAM_LSCM);
        int rc = k == 1 ? geomlib_parameterize_lscm(&sheet, GEOMLIB_BOUNDARY_NATURAL, &uv)
                        : geomlib_parameterize(&sheet, &params, &uv);
        check(rc == GEOMLIB_MESH_SUCCESS, "lscm of a flat sheet rc");
        float lo = 1e9f, hi = 0.0f, range = 0.0f;
        for (size_t t = 0; t < sheet.triangle_count; ++t)
            for (int j = 0; j < 3; ++j) {
                uint32_t a = sheet.indices[3 * t + j], b = sheet.indices[3 * t + (j + 1) % 3];
                float scale = std::hypot(uv.uvs[a].x - uv.uvs[b].x, uv.uvs[a].y - uv.uvs[b].y) /
                              geomlib_vec3_length(geomlib_vec3_sub(sheet.vertices[a], sheet.vertices[b]));
                lo = std::fmin(lo, scale); hi = std::fmax(hi, scale);
                range = std::fmax(range, std::fmax(uv.uvs[a].x, uv.uvs[a].y));
                if (k != 1) check(uv.uvs[a].x >= 0.0f && uv.uvs[a].y >= 0.0f, "normalized lscm starts at 0");
            }
        std::printf("lscm flat sheet %zu triangles: edge scale %.5f to %.5f\n", sheet.triangle_count, lo, hi);
        check(hi < 1.001f * lo, "lscm of a flat sheet is a similarity");
        if (k != 1) check(std::fabs(range - 1.0f) < 1e-4f, "normalized lscm reaches 1");
        geomlib_uv_coords_free(&uv);
        geomlib_trimesh_free(&sheet);
    }

    /* Explicit pins are as accurate: the pins are met exactly and a large flat
     * sheet stays a similarity, wherever the pins are. */
    for (int k = 0; k < 3; ++k) {
        geomlib_trimesh sheet;
        geomlib_create_plane(&sheet, 4.0f, 1.0f, k == 0 ? 6 : 90);
        const uint32_t last = (uint32_t)sheet.vertex_count - 1;
        const uint32_t p0 = k == 2 ? last / 2 : 0, p1 = k == 2 ? last / 2 + 40 : last;
        geomlib_uv_coords uv = geomlib_uv_coords_create(sheet.vertex_count, sheet.triangle_count);
        check(geomlib_parameterize_lscm_free(&sheet, p0, p1, &uv) == GEOMLIB_MESH_SUCCESS, "pinned lscm rc");
        check(std::hypot(uv.uvs[p0].x, uv.uvs[p0].y) < 1e-4f &&
              std::hypot(uv.uvs[p1].x - 1.0f, uv.uvs[p1].y) < 1e-4f, "pinned lscm meets both pins");
        float expected = 1.0f / geomlib_vec3_length(geomlib_vec3_sub(sheet.vertices[p0], sheet.vertices[p1]));
        float lo = 1e9f, hi = 0.0f;
        for (size_t t = 0; t < sheet.triangle_count; ++t)
            for (int j = 0; j < 3; ++j) {
                uint32_t a = sheet.indices[3 * t + j], b = sheet.indices[3 * t + (j + 1) % 3];
                float scale = std::hypot(uv.uvs[a].x - uv.uvs[b].x, uv.uvs[a].y - uv.uvs[b].y) /
                              geomlib_vec3_length(geomlib_vec3_sub(sheet.vertices[a], sheet.vertices[b]));
                lo = std::fmin(lo, scale); hi = std::fmax(hi, scale);
            }
        std::printf("pinned lscm %zu triangles: edge scale %.5f to %.5f, expected %.5f\n",
                    sheet.triangle_count, lo, hi, expected);
        check(lo > 0.998f * expected && hi < 1.002f * expected, "pinned lscm of a flat sheet is a similarity");
        geomlib_uv_coords_free(&uv);
        geomlib_trimesh_free(&sheet);
    }

    /* ARAP with boundary pinned to a circle. */
    {
        geomlib_uv_coords uv = geomlib_uv_coords_create(disk.vertex_count, disk.triangle_count);
        check(geomlib_parameterize_arap(&disk, GEOMLIB_BOUNDARY_CIRCLE, 4, &uv) ==
              GEOMLIB_MESH_SUCCESS, "arap rc");
        check_uvs_valid(&disk, &uv, "arap has no flips");
        check(std::fabs(uv.uvs[1].x - 1.0f) < 1e-3f, "arap keeps boundary pin");
        geomlib_uv_coords_free(&uv);
    }

    /* Flip detection with deliberately mirrored UVs. */
    {
        geomlib_uv_coords uv = geomlib_uv_coords_create(disk.vertex_count, disk.triangle_count);
        for (size_t i = 0; i < uv.vertex_count; ++i) {
            uv.uvs[i].x = (float)i / uv.vertex_count;
            uv.uvs[i].y = (i & 1) ? 1.0f : 0.0f;
        }
        geomlib_param_stats stats;
        geomlib_compute_param_stats(&disk, &uv, &stats);
        check(stats.has_flips, "flip detection works");
        geomlib_uv_coords_free(&uv);
    }

    /* Cutting to a topological disk. */
    {
        geomlib_trimesh sphere = {}, annulus = make_annulus(12), torus = make_torus(1.0f, 0.35f, 12, 8);
        check(geomlib_create_sphere(&sphere, 1.0f, 12, 8) == GEOMLIB_MESH_SUCCESS, "create sphere");
        check_cut(sphere, "sphere");
        check_cut(torus, "torus");
        check_cut(annulus, "annulus");
        check_cut(disk, "disk");
        geomlib_trimesh_free(&sphere);
        geomlib_trimesh_free(&annulus);
        geomlib_trimesh_free(&torus);
    }

    /* Invalid input. */
    {
        uint32_t *seams = NULL;
        size_t ns = 0;
        check(geomlib_compute_cut_graph(NULL, &seams, &ns) == GEOMLIB_MESH_ERROR_INVALID,
              "null mesh rejected");
        check(geomlib_cut_mesh(&disk, NULL, 0, NULL, NULL) == GEOMLIB_MESH_ERROR_INVALID,
              "null output rejected");
    }

    geomlib_trimesh_free(&disk);
    if (failures != 0) {
        std::printf("%d parameterization test(s) failed\n", failures);
        return 1;
    }
    std::printf("All parameterization tests passed\n");
    return 0;
}
