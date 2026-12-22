/*
 * Anisotropic remeshing tests: a sphere should gain vertices (refinement),
 * stay finite, and remain near the original surface.
 */
#include <geomlib/geomlib_anisotropic.h>
#include <geomlib/geomlib_healing.h>

#include <cmath>
#include <cstdio>
#include <initializer_list>
#include <map>
#include <utility>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}

/* Edges without exactly one face on either side. */
static int open_edges(const geomlib_trimesh &m)
{
    std::map<std::pair<uint32_t, uint32_t>, int> balance, uses;
    for (size_t i = 0; i < m.triangle_count * 3; ++i) {
        uint32_t a = m.indices[i], b = m.indices[i % 3 == 2 ? i - 2 : i + 1];
        std::pair<uint32_t, uint32_t> key(a < b ? a : b, a < b ? b : a);
        balance[key] += a < b ? 1 : -1;
        uses[key]++;
    }
    int open = 0;
    for (const auto &e : uses) if (e.second != 2 || balance[e.first] != 0) open++;
    return open;
}

/* A square (k = 0) or part of a tube around z (k = 1), turned by `angle` about a
 * slanted axis and remeshed. Returns the longest edges along the turned z axis,
 * perpendicular to it, and overall. */
struct lengths { size_t triangles; float along, across, longest; };

static lengths remesh_turned(int k, float angle)
{
    const geomlib_vec3 axis = geomlib_vec3_normalize(geomlib_vec3_create(1, 2, 3));
    const int nu = 12, nv = 6;
    geomlib_trimesh m;
    geomlib_trimesh_init(&m, 128, 256);
    auto turn = [&](geomlib_vec3 p) {
        geomlib_vec3 r = geomlib_vec3_mul(p, std::cos(angle));
        r = geomlib_vec3_add(r, geomlib_vec3_mul(geomlib_vec3_cross(axis, p), std::sin(angle)));
        return geomlib_vec3_add(r, geomlib_vec3_mul(axis, geomlib_vec3_dot(axis, p) * (1 - std::cos(angle))));
    };
    for (int j = 0; j <= nv; ++j)
        for (int i = 0; i <= nu; ++i) {
            float a = 0.25f * i;
            geomlib_vec3 p = k ? geomlib_vec3_create(0.5f * std::cos(a), 0.5f * std::sin(a), 0.125f * j)
                               : geomlib_vec3_create(0.125f * i, 0.0f, 0.125f * j);
            geomlib_trimesh_add_vertex(&m, turn(p), nullptr, nullptr);
        }
    for (int j = 0; j < nv; ++j)
        for (int i = 0; i < nu; ++i) {
            uint32_t a = (uint32_t)(j * (nu + 1) + i), b = a + nu + 1;
            geomlib_trimesh_add_triangle(&m, a, a + 1, b + 1);
            geomlib_trimesh_add_triangle(&m, a, b + 1, b);
        }
    geomlib_anisotropic_params p = geomlib_anisotropic_params_default(k ? 0.1f : 0.08f);
    check(geomlib_remesh_anisotropic(&m, &p) == GEOMLIB_MESH_SUCCESS, "turned mesh is remeshed");
    lengths out = {m.triangle_count, 0.0f, 0.0f, 0.0f};
    geomlib_vec3 z = turn(geomlib_vec3_create(0, 0, 1));
    for (size_t i = 0; i < m.triangle_count * 3; ++i) {
        geomlib_vec3 d = geomlib_vec3_sub(m.vertices[m.indices[i]],
                                          m.vertices[m.indices[i % 3 == 2 ? i - 2 : i + 1]]);
        float l = geomlib_vec3_length(d), h = std::fabs(geomlib_vec3_dot(d, z));
        out.longest = std::fmax(out.longest, l);
        if (h > 0.99f * l) out.along = std::fmax(out.along, l);
        if (h < 0.01f * l) out.across = std::fmax(out.across, l);
    }
    geomlib_trimesh_free(&m);
    return out;
}

int main(void)
{
    geomlib_trimesh sphere;
    geomlib_create_sphere(&sphere, 1.0f, 16, 8);
    size_t v0 = sphere.vertex_count, t0 = sphere.triangle_count;

    geomlib_anisotropic_params params = geomlib_anisotropic_params_default(0.3f);
    params.iterations = 3;
    int rc = geomlib_remesh_anisotropic(&sphere, &params);
    std::printf("anisotropic rc=%d vertices %zu->%zu triangles %zu->%zu\n",
                rc, v0, sphere.vertex_count, t0, sphere.triangle_count);
    check(rc == GEOMLIB_MESH_SUCCESS, "anisotropic remeshing succeeds");
    if (rc == GEOMLIB_MESH_SUCCESS) {
        bool finite = true, on_surface = true;
        for (size_t i = 0; i < sphere.vertex_count; ++i) {
            geomlib_vec3 p = sphere.vertices[i];
            if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
                finite = false;
            float r = std::sqrt(p.x*p.x + p.y*p.y + p.z*p.z);
            if (std::fabs(r - 1.0f) > 0.1f) on_surface = false;
        }
        check(open_edges(sphere) == 0, "a closed mesh stays closed");
        check(finite, "all vertices are finite");
        check(on_surface, "vertices remain near the unit sphere");
        check(sphere.vertex_count >= v0, "refinement does not lose vertices");
        check(sphere.vertex_count < 8 * v0, "the vertex limit is not what stops the refinement");
        /* Exact counts pin the metric: wanted length, curvature and threshold. */
        check(sphere.vertex_count == 546, "exact refined vertex count");
        check(sphere.triangle_count == 1088, "exact refined triangle count");
    }
    geomlib_trimesh_free(&sphere);

    /* The 12 edges of a box are only split when they are not to be preserved. */
    for (int k = 0; k < 3; ++k) {
        geomlib_trimesh box;
        geomlib_create_box(&box, 1.0f, 0.6f, 0.35f);
        geomlib_remove_duplicate_vertices(&box, 1e-6f);
        geomlib_anisotropic_params p = geomlib_anisotropic_params_default(0.18f);
        if (k == 1) p.preserve_features = false;
        if (k == 2) p.feature_angle = 95.0f;
        check(geomlib_remesh_anisotropic(&box, &p) == GEOMLIB_MESH_SUCCESS, "box remeshing succeeds");
        int uses = 0;
        for (size_t i = 0; i < box.triangle_count * 3; ++i) {
            uint32_t a = box.indices[i], b = box.indices[i % 3 == 2 ? i - 2 : i + 1];
            geomlib_vec3 d = geomlib_vec3_sub(box.vertices[a], box.vertices[b]);
            int axes = (d.x != 0.0f) + (d.y != 0.0f) + (d.z != 0.0f);
            if (a < 8 && b < 8 && axes == 1) uses++;
        }
        std::printf("box %d: %zu triangles, %d uses of box edges\n", k, box.triangle_count, uses);
        check(box.triangle_count > 12, "the box is refined");
        check(open_edges(box) == 0, "a closed box stays closed");
        check(std::fabs(geomlib_trimesh_surface_area(&box) - 2.32f) < 1e-4f, "the box keeps its area");
        check(k == 0 ? uses == 24 : uses < 24, "sharp edges are split only if allowed");
        geomlib_trimesh_free(&box);
    }

    /* Turning a mesh does not change how it is refined. Flat parts reach the
     * wanted length; on a tube, edges around it are shorter than along it. */
    for (int k = 0; k < 2; ++k) {
        lengths first = remesh_turned(k, 0.0f);
        std::printf("%s: %zu triangles, longest %.4f, along %.4f, across %.4f\n", k ? "tube" : "square",
                    first.triangles, first.longest, first.along, first.across);
        if (k == 0) check(first.longest <= 1.33f * 0.08f * 1.001f, "flat parts reach the wanted length");
        else check(first.along > 1.9f * first.across, "edges are shorter along the curvature");
        for (float angle : {0.7f, 1.5707963f, 2.5f}) {
            lengths other = remesh_turned(k, angle);
            check(other.triangles == first.triangles && std::fabs(other.longest - first.longest) < 1e-4f &&
                  std::fabs(other.along - first.along) < 1e-4f && std::fabs(other.across - first.across) < 1e-4f,
                  "the result does not depend on the orientation");
        }
    }
    if (failures != 0) {
        std::printf("%d anisotropic test(s) failed\n", failures);
        return 1;
    }
    std::printf("All anisotropic tests passed\n");
    return 0;
}
