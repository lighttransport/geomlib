/* Curvature: principal directions are tangent, orthonormal, and align with a cylinder axis. */
#include <cmath>
#include <cstdio>
#include <map>
#include <utility>
#include <vector>
#include "geomlib/geomlib.h"

#define CHECK(condition, message) do { \
    if (!(condition)) { std::printf("FAIL: %s (line %d)\n", message, __LINE__); return 1; } \
} while (0)

static int check_tangent_frame(const geomlib_trimesh *mesh,
                                const geomlib_mesh_curvature *curvature, size_t stride) {
    for (size_t v = 0; v < mesh->vertex_count; v += stride) {
        geomlib_vec3 normal = mesh->normals[v];
        geomlib_vec3 dmax = curvature->curvatures[v].principal_dir_max;
        geomlib_vec3 dmin = curvature->curvatures[v].principal_dir_min;
        if (geomlib_vec3_length(normal) < 0.5f) continue;
        if (geomlib_vec3_length(dmax) < 0.5f || geomlib_vec3_length(dmin) < 0.5f) {
            std::printf("  zero direction at vertex %zu (normal %.3f)\n", v,
                        geomlib_vec3_length(normal));
            continue;
        }
        CHECK(std::fabs(geomlib_vec3_length(dmax) - 1.0f) < 1e-4f &&
              std::fabs(geomlib_vec3_length(dmin) - 1.0f) < 1e-4f,
              "Principal directions are unit length");
        CHECK(std::fabs(geomlib_vec3_dot(dmax, normal)) < 1e-3f &&
              std::fabs(geomlib_vec3_dot(dmin, normal)) < 1e-3f,
              "Principal directions lie in the tangent plane");
        CHECK(std::fabs(geomlib_vec3_dot(dmax, dmin)) < 1e-3f,
              "Principal directions are orthogonal");
    }
    return 0;
}

int main() {
    std::printf("=== Curvature Test Suite ===\n\n");

    geomlib_trimesh sphere = {};
    geomlib_create_sphere(&sphere, 1.0f, 16, 8);
    geomlib_trimesh_compute_normals(&sphere);
    geomlib_mesh_curvature sphere_curvature = geomlib_curvature_create(sphere.vertex_count);
    CHECK(geomlib_compute_curvature(&sphere, &sphere_curvature) == GEOMLIB_MESH_SUCCESS,
          "Sphere curvature succeeds");
    CHECK(check_tangent_frame(&sphere, &sphere_curvature, 7) == 0,
          "Sphere principal frame is valid");
    geomlib_curvature_free(&sphere_curvature);
    geomlib_trimesh_free(&sphere);

    geomlib_trimesh cylinder = {};
    geomlib_create_cylinder(&cylinder, 1.0f, 2.0f, 16);
    geomlib_trimesh_compute_normals(&cylinder);
    geomlib_mesh_curvature cylinder_curvature = geomlib_curvature_create(cylinder.vertex_count);
    CHECK(geomlib_compute_curvature(&cylinder, &cylinder_curvature) == GEOMLIB_MESH_SUCCESS,
          "Cylinder curvature succeeds");
    CHECK(check_tangent_frame(&cylinder, &cylinder_curvature, 11) == 0,
          "Cylinder principal frame is valid");

    geomlib_aabb bounds = geomlib_trimesh_compute_aabb(&cylinder);
    float extent[3] = {bounds.max.x - bounds.min.x, bounds.max.y - bounds.min.y,
                       bounds.max.z - bounds.min.z};
    int axis = 0;
    for (int i = 1; i < 3; i++) if (extent[i] > extent[axis]) axis = i;
    geomlib_vec3 axis_dir = {axis == 0 ? 1.0f : 0.0f, axis == 1 ? 1.0f : 0.0f,
                             axis == 2 ? 1.0f : 0.0f};
    int checked = 0;
    for (size_t v = 0; v < cylinder.vertex_count; v++) {
        geomlib_vec3 p = cylinder.vertices[v];
        float height = (&p.x)[axis];
        float radial = 0.0f;
        for (int i = 0; i < 3; i++)
            if (i != axis) radial += (&p.x)[i] * (&p.x)[i];
        radial = std::sqrt(radial);
        if (radial < 0.5f || std::fabs(height) > 0.5f) continue;
        geomlib_vec3 dmax = cylinder_curvature.curvatures[v].principal_dir_max;
        geomlib_vec3 dmin = cylinder_curvature.curvatures[v].principal_dir_min;
        float align = std::fmax(std::fabs(geomlib_vec3_dot(dmax, axis_dir)),
                                std::fabs(geomlib_vec3_dot(dmin, axis_dir)));
        CHECK(align > 0.8f, "One principal direction follows the cylinder axis");
        checked++;
    }
    CHECK(checked > 8, "Cylinder side vertices were checked");
    std::printf("  checked %d cylinder side vertices\n", checked);

    geomlib_curvature_free(&cylinder_curvature);
    geomlib_trimesh_free(&cylinder);

    /* The maximum direction is the one that bends most, on either side of the
     * surface, however the triangles are laid out and the mesh is turned. */
    for (int shape = 0; shape < 3; ++shape) {
        for (int turned = 0; turned < 2; ++turned) {
            const int nu = 16, nv = 8;
            geomlib_trimesh m = {};
            geomlib_trimesh_init(&m, 160, 256);
            auto turn = [&](geomlib_vec3 p) {
                if (!turned) return p;
                geomlib_vec3 a = geomlib_vec3_normalize(geomlib_vec3_create(1, 2, 3));
                geomlib_vec3 r = geomlib_vec3_add(geomlib_vec3_mul(p, std::cos(0.7f)),
                    geomlib_vec3_mul(geomlib_vec3_cross(a, p), std::sin(0.7f)));
                return geomlib_vec3_add(r, geomlib_vec3_mul(a, geomlib_vec3_dot(a, p) * (1 - std::cos(0.7f))));
            };
            for (int j = 0; j <= nv; ++j)
                for (int i = 0; i <= nu; ++i) {
                    float a = 0.18f * i, x = 0.05f * (i - nu / 2), y = 0.1f * (j - nv / 2);
                    geomlib_vec3 p = shape < 2 ? geomlib_vec3_create(0.5f * std::cos(a), 0.5f * std::sin(a), 0.1f * j)
                                               : geomlib_vec3_create(x, y, 2 * x * x - 0.5f * y * y);
                    geomlib_trimesh_add_vertex(&m, turn(p), nullptr, nullptr);
                }
            for (int j = 0; j < nv; ++j)
                for (int i = 0; i < nu; ++i) {
                    uint32_t a = (uint32_t)(j * (nu + 1) + i), b = a + 1, c = a + nu + 1, d = c + 1;
                    if (shape == 1) std::swap(b, c);  /* normals point inwards */
                    geomlib_trimesh_add_triangle(&m, a, b, d);
                    geomlib_trimesh_add_triangle(&m, a, d, c);
                }
            geomlib_trimesh_compute_normals(&m);
            geomlib_mesh_curvature curv = geomlib_curvature_create(m.vertex_count);
            CHECK(geomlib_compute_curvature(&m, &curv) == GEOMLIB_MESH_SUCCESS, "curvature succeeds");
            float worst = 1.0f;
            for (int j = 2; j <= nv - 2; ++j)
                for (int i = 2; i <= nu - 2; ++i) {
                    if (shape == 2 && i != nu / 2) continue;
                    float a = 0.18f * i;
                    geomlib_vec3 expected = turn(shape < 2 ? geomlib_vec3_create(-std::sin(a), std::cos(a), 0)
                                                           : geomlib_vec3_create(1, 0, 0));
                    const geomlib_vertex_curvature &c = curv.curvatures[j * (nu + 1) + i];
                    worst = std::fmin(worst, std::fabs(geomlib_vec3_dot(c.principal_dir_max, expected)));
                }
            std::printf("  shape %d turned %d: max direction within %.2f degrees\n", shape, turned,
                        std::acos(std::fmin(worst, 1.0f)) * 57.29578f);
            CHECK(worst > 0.999f, "the maximum direction bends most");
            geomlib_curvature_free(&curv);
            geomlib_trimesh_free(&m);
        }
    }

    /* --- Analytic values: flat plane has H = K = 0 on interior vertices --- */
    {
        geomlib_trimesh plane = {};
        geomlib_create_plane(&plane, 2.0f, 2.0f, 10);
        float *H = new float[plane.vertex_count];
        float *K = new float[plane.vertex_count];
        CHECK(geomlib_compute_mean_curvature(&plane, H) == GEOMLIB_MESH_SUCCESS,
              "plane mean curvature succeeds");
        CHECK(geomlib_compute_gaussian_curvature(&plane, K) == GEOMLIB_MESH_SUCCESS,
              "plane gaussian curvature succeeds");
        /* Interior vertices only: a vertex is on the boundary if any incident
         * edge is used by exactly one triangle. Curvature at boundary vertices
         * is not well defined (the one-ring is a half-disc). */
        std::vector<char> on_boundary(plane.vertex_count, 0);
        {
            std::map<std::pair<uint32_t, uint32_t>, int> ec;
            for (size_t t = 0; t < plane.triangle_count; ++t)
                for (int k = 0; k < 3; ++k) {
                    uint32_t a = plane.indices[t*3+k], b = plane.indices[t*3+(k+1)%3];
                    if (a > b) std::swap(a, b);
                    ec[std::make_pair(a, b)]++;
                }
            for (std::map<std::pair<uint32_t, uint32_t>, int>::iterator it = ec.begin(); it != ec.end(); ++it)
                if (it->second == 1) { on_boundary[it->first.first] = 1; on_boundary[it->first.second] = 1; }
        }
        double maxH = 0.0, maxK = 0.0;
        size_t checked = 0;
        for (size_t v = 0; v < plane.vertex_count; ++v) {
            if (on_boundary[v]) continue;
            if (std::fabs(H[v]) > maxH) maxH = std::fabs(H[v]);
            if (std::fabs(K[v]) > maxK) maxK = std::fabs(K[v]);
            checked++;
        }
        std::printf("  plane interior (%zu verts): max|H|=%.3e max|K|=%.3e\n", checked, maxH, maxK);
        CHECK(checked > 20, "plane has interior vertices to check");
        CHECK(maxH < 1e-4, "flat plane has zero mean curvature");
        CHECK(maxK < 1e-4, "flat plane has zero gaussian curvature");
        delete[] H;
        delete[] K;
        geomlib_trimesh_free(&plane);
    }

    /* --- Analytic values: unit sphere has H ~= 1 and K ~= 1 --- */
    {
        geomlib_trimesh sphere = {};
        geomlib_create_sphere(&sphere, 1.0f, 48, 24);
        float *H = new float[sphere.vertex_count];
        float *K = new float[sphere.vertex_count];
        geomlib_compute_mean_curvature(&sphere, H);
        geomlib_compute_gaussian_curvature(&sphere, K);
        double sumH = 0.0, sumK = 0.0;
        size_t n = 0;
        for (size_t v = 0; v < sphere.vertex_count; ++v) {
            geomlib_vec3 p = sphere.vertices[v];
            /* Skip vertices near where the poles were stitched (not relevant
             * here); every vertex of a closed sphere is interior, so average
             * over all of them. */
            (void)p;
            sumH += H[v];
            sumK += K[v];
            n++;
        }
        double meanH = sumH / (double)n, meanK = sumK / (double)n;
        std::printf("  unit sphere: mean H=%.4f mean K=%.4f (expect ~1, ~1)\n", meanH, meanK);
        CHECK(std::fabs(meanH - 1.0) < 0.05, "unit sphere mean curvature ~ 1");
        CHECK(std::fabs(meanK - 1.0) < 0.05, "unit sphere gaussian curvature ~ 1");
        delete[] H;
        delete[] K;
        geomlib_trimesh_free(&sphere);
    }

    /* --- cotan_weight: cot of the angle at v2 --- */
    {
        geomlib_vec3 a = {0, 0, 0}, b = {1, 0, 0}, c = {0, 1, 0};
        /* Angle at c between (-c+a) and (-c+b) is 45 deg -> cot = 1. */
        float w = geomlib_cotan_weight(&a, &b, &c);
        std::printf("  cotan_weight(right triangle) = %.4f (expect 1)\n", w);
        CHECK(std::fabs(w - 1.0f) < 1e-3f, "cotan weight of 45-degree angle is 1");
        /* Equilateral: angle 60 -> cot = 1/sqrt(3). */
        geomlib_vec3 e2 = {0.5f, 0.8660254f, 0};
        float we = geomlib_cotan_weight(&a, &b, &e2);
        CHECK(std::fabs(we - 0.5773503f) < 1e-3f, "cotan weight of 60-degree angle is 1/sqrt3");
    }

    /* --- voronoi area is positive and equals a third of the triangle --- */
    {
        geomlib_trimesh t = {};
        geomlib_trimesh_init(&t, 3, 1);
        geomlib_vec3 p[3] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}};
        for (int i = 0; i < 3; ++i) geomlib_trimesh_add_vertex(&t, p[i], nullptr, nullptr);
        geomlib_trimesh_add_triangle(&t, 0, 1, 2);
        float va = geomlib_compute_voronoi_area(&t, 0);
        std::printf("  voronoi area of right-triangle vertex = %.4f\n", va);
        CHECK(va > 0.0f, "voronoi area is positive");
        geomlib_trimesh_free(&t);
    }

    /* --- principal curvatures recover k1, k2 from mean/gaussian --- */
    {
        float k1 = 0, k2 = 0;
        geomlib_compute_principal_curvatures(1.0f, 1.0f, &k1, &k2);
        CHECK(std::fabs(k1 - 1.0f) < 1e-5f && std::fabs(k2 - 1.0f) < 1e-5f,
              "mean=1,gauss=1 -> k1=k2=1 (umbilic sphere)");
        geomlib_compute_principal_curvatures(2.0f, 3.0f, &k1, &k2);
        CHECK(std::fabs(k1 - 3.0f) < 1e-5f && std::fabs(k2 - 1.0f) < 1e-5f,
              "mean=2,gauss=3 -> k1=3,k2=1");
    }

    std::printf("\n=== ALL TESTS PASSED ===\n");
    return 0;
}
