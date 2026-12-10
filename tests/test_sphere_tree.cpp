/* Sphere-tree tests: coverage, protrusion, hierarchy, distance queries. */
#include <geomlib/geomlib_mesh.h>
#include <geomlib/geomlib_random.h>
#include <geomlib/geomlib_sphere_tree.h>

#include <float.h>
#include <math.h>
#include <stdio.h>
#include <vector>

static int g_fail = 0;
#define CHECK(c) do { if (!(c)) { fprintf(stderr, "FAIL %s:%d %s\n", __FILE__, __LINE__, #c); ++g_fail; } } while (0)

static const float PI = 3.14159265358979f;
static geomlib_vec3 V(float x, float y, float z) { return geomlib_vec3_create(x, y, z); }

static void add_quad(geomlib_trimesh *m, geomlib_vec3 a, geomlib_vec3 b, geomlib_vec3 c, geomlib_vec3 d)
{
    uint32_t base = (uint32_t)m->vertex_count;
    geomlib_trimesh_add_vertex(m, a, NULL, NULL);
    geomlib_trimesh_add_vertex(m, b, NULL, NULL);
    geomlib_trimesh_add_vertex(m, c, NULL, NULL);
    geomlib_trimesh_add_vertex(m, d, NULL, NULL);
    geomlib_trimesh_add_triangle(m, base, base + 1, base + 2);
    geomlib_trimesh_add_triangle(m, base, base + 2, base + 3);
}

/* Box [-hx,hx]x[-hy,hy]x[-hz,hz], outward winding. */
static void make_box(geomlib_trimesh *m, float hx, float hy, float hz)
{
    float x0 = -hx, x1 = hx, y0 = -hy, y1 = hy, z0 = -hz, z1 = hz;
    add_quad(m, V(x0, y0, z1), V(x1, y0, z1), V(x1, y1, z1), V(x0, y1, z1));
    add_quad(m, V(x0, y0, z0), V(x0, y1, z0), V(x1, y1, z0), V(x1, y0, z0));
    add_quad(m, V(x0, y0, z0), V(x1, y0, z0), V(x1, y0, z1), V(x0, y0, z1));
    add_quad(m, V(x1, y1, z0), V(x0, y1, z0), V(x0, y1, z1), V(x1, y1, z1));
    add_quad(m, V(x0, y1, z0), V(x0, y0, z0), V(x0, y0, z1), V(x0, y1, z1));
    add_quad(m, V(x1, y0, z0), V(x1, y1, z0), V(x1, y1, z1), V(x1, y0, z1));
}

/* Capsule along x: segment [-L, L], radius R. */
static void make_capsule(geomlib_trimesh *m, float L, float R, int nlon, int nlat)
{
    /* rings: hemisphere at -L (theta from -pi/2..0), then +L (0..pi/2) */
    std::vector<float> ring_x, ring_r;
    for (int i = 0; i <= nlat; ++i) {
        float t = -PI / 2 + (PI / 2) * i / nlat;
        ring_x.push_back(-L + R * sinf(t)); ring_r.push_back(R * cosf(t));
    }
    for (int i = 0; i <= nlat; ++i) {
        float t = (PI / 2) * i / nlat;
        ring_x.push_back(L + R * sinf(t)); ring_r.push_back(R * cosf(t));
    }
    int nr = (int)ring_x.size();
    for (int i = 0; i < nr; ++i)
        for (int j = 0; j < nlon; ++j) {
            float a = 2 * PI * j / nlon;
            geomlib_trimesh_add_vertex(m, V(ring_x[i], ring_r[i] * cosf(a), ring_r[i] * sinf(a)), NULL, NULL);
        }
    for (int i = 0; i + 1 < nr; ++i)
        for (int j = 0; j < nlon; ++j) {
            uint32_t a = i * nlon + j, b = i * nlon + (j + 1) % nlon;
            uint32_t c = (i + 1) * nlon + (j + 1) % nlon, d = (i + 1) * nlon + j;
            geomlib_trimesh_add_triangle(m, a, b, c);
            geomlib_trimesh_add_triangle(m, a, c, d);
        }
}

/* Analytic signed distances (negative inside). */
static float sd_box(geomlib_vec3 p, float hx, float hy, float hz)
{
    float qx = fabsf(p.x) - hx, qy = fabsf(p.y) - hy, qz = fabsf(p.z) - hz;
    float ox = fmaxf(qx, 0), oy = fmaxf(qy, 0), oz = fmaxf(qz, 0);
    return sqrtf(ox * ox + oy * oy + oz * oz) + fminf(fmaxf(qx, fmaxf(qy, qz)), 0.0f);
}
static float sd_capsule(geomlib_vec3 p, float L, float R)
{
    float x = fminf(fmaxf(p.x, -L), L);
    return sqrtf((p.x - x) * (p.x - x) + p.y * p.y + p.z * p.z) - R;
}

static void sample_surface(const geomlib_trimesh *m, size_t n, uint64_t seed, std::vector<geomlib_vec3> &out)
{
    std::vector<float> cdf;
    float tot = 0;
    for (size_t t = 0; t < m->triangle_count; ++t) {
        geomlib_vec3 a = m->vertices[m->indices[t * 3]], b = m->vertices[m->indices[t * 3 + 1]],
                     c = m->vertices[m->indices[t * 3 + 2]];
        geomlib_vec3 e = V(b.x - a.x, b.y - a.y, b.z - a.z), f = V(c.x - a.x, c.y - a.y, c.z - a.z);
        float nx = e.y * f.z - e.z * f.y, ny = e.z * f.x - e.x * f.z, nz = e.x * f.y - e.y * f.x;
        tot += 0.5f * sqrtf(nx * nx + ny * ny + nz * nz);
        cdf.push_back(tot);
    }
    geomlib_pcg32 rng;
    geomlib_pcg32_init(&rng, seed, 3);
    for (size_t i = 0; i < n; ++i) {
        float u = geomlib_pcg32_nextf(&rng) * tot;
        size_t t = 0;
        while (t + 1 < cdf.size() && cdf[t] < u) ++t;
        geomlib_vec3 a = m->vertices[m->indices[t * 3]], b = m->vertices[m->indices[t * 3 + 1]],
                     c = m->vertices[m->indices[t * 3 + 2]];
        float r1 = sqrtf(geomlib_pcg32_nextf(&rng)), r2 = geomlib_pcg32_nextf(&rng);
        out.push_back(V((1 - r1) * a.x + r1 * (1 - r2) * b.x + r1 * r2 * c.x,
                        (1 - r1) * a.y + r1 * (1 - r2) * b.y + r1 * r2 * c.y,
                        (1 - r1) * a.z + r1 * (1 - r2) * b.z + r1 * r2 * c.z));
    }
}

static void check_hierarchy(const geomlib_sphere_tree &t)
{
    for (size_t i = 0; i < t.node_count; ++i) {
        const geomlib_sphere_tree_node &n = t.nodes[i];
        if (n.left >= 0) {
            const geomlib_sphere_tree_node *ch[2] = {&t.nodes[n.left], &t.nodes[n.right]};
            for (int k = 0; k < 2; ++k) {
                float d = geomlib_vec3_length(geomlib_vec3_sub(ch[k]->bound.center, n.bound.center));
                CHECK(d + ch[k]->bound.radius <= n.bound.radius * (1 + 1e-5f) + 1e-6f);
            }
            CHECK(ch[0]->count + ch[1]->count == n.count);
        }
        for (uint32_t s = n.first; s < n.first + n.count; ++s) {
            float d = geomlib_vec3_length(geomlib_vec3_sub(t.spheres[s].center, n.bound.center));
            CHECK(d + t.spheres[s].radius <= n.bound.radius * (1 + 1e-5f) + 1e-6f);
        }
    }
}

struct BoxField { float hx, hy, hz; geomlib_vec3 off; };
static float box_field(geomlib_vec3 p, void *u)
{
    BoxField *b = (BoxField *)u;
    return sd_box(V(p.x - b->off.x, p.y - b->off.y, p.z - b->off.z), b->hx, b->hy, b->hz);
}

int main()
{
    geomlib_sphere_tree_params prm = geomlib_sphere_tree_params_default();

    /* ---- box ---- */
    {
        geomlib_trimesh box;
        geomlib_trimesh_init(&box, 32, 32);
        make_box(&box, 1.0f, 0.5f, 0.4f);
        geomlib_sphere_tree t;
        geomlib_sphere_tree_init(&t);
        CHECK(geomlib_sphere_tree_build(&box, &prm, &t) == GEOMLIB_SPHERE_TREE_SUCCESS);
        printf("box: %zu spheres, %zu nodes, tol %.4f, uncovered build samples %zu\n",
               t.sphere_count, t.node_count, t.tolerance, t.uncovered_samples);
        CHECK(t.sphere_count > 1);
        CHECK(t.uncovered_samples == 0);
        /* protrusion: every sphere inside the box (up to float error) */
        float worst = -FLT_MAX;
        for (size_t i = 0; i < t.sphere_count; ++i) {
            float prot = sd_box(t.spheres[i].center, 1.0f, 0.5f, 0.4f) + t.spheres[i].radius;
            if (prot > worst) worst = prot;
        }
        printf("box: max protrusion %.2e\n", worst);
        CHECK(worst <= 1e-3f);
        /* coverage on fresh samples */
        std::vector<geomlib_vec3> S;
        sample_surface(&box, 20000, 99, S);
        size_t ok = 0;
        float maxd = 0;
        for (auto &s : S) {
            float d = geomlib_sphere_tree_point_distance(&t, s, NULL);
            ok += d <= t.tolerance;
            if (d > maxd) maxd = d;
        }
        printf("box: %zu/%zu fresh samples within tol, max gap %.4f\n", ok, S.size(), maxd);
        CHECK(ok >= (size_t)(0.99 * S.size()));
        CHECK(maxd <= 1.5f * t.tolerance);
        check_hierarchy(t);

        /* point query vs brute force */
        geomlib_pcg32 rng;
        geomlib_pcg32_init(&rng, 5, 5);
        for (int q = 0; q < 200; ++q) {
            geomlib_vec3 p = V(4 * geomlib_pcg32_nextf(&rng) - 2, 4 * geomlib_pcg32_nextf(&rng) - 2,
                               4 * geomlib_pcg32_nextf(&rng) - 2);
            float bf = FLT_MAX;
            for (size_t i = 0; i < t.sphere_count; ++i)
                bf = fminf(bf, geomlib_vec3_length(geomlib_vec3_sub(p, t.spheres[i].center)) - t.spheres[i].radius);
            uint32_t idx = 0;
            float d = geomlib_sphere_tree_point_distance(&t, p, &idx);
            CHECK(fabsf(d - bf) < 1e-5f);
            CHECK(idx < t.sphere_count);
        }
        /* field query: a second box at an offset, vs brute force and analytic */
        for (int q = 0; q < 6; ++q) {
            BoxField bf2 = {0.3f, 0.3f, 0.3f, V(1.3f + 0.2f * q, 0.1f, 0)};
            float bf = FLT_MAX;
            for (size_t i = 0; i < t.sphere_count; ++i)
                bf = fminf(bf, box_field(t.spheres[i].center, &bf2) - t.spheres[i].radius);
            float d = geomlib_sphere_tree_field_distance(&t, box_field, &bf2, NULL);
            CHECK(fabsf(d - bf) < 1e-5f);
            /* true box gap is 0.3 + 0.2q - 0... spheres are inside, so >= true gap */
            float gap = 1.3f + 0.2f * q - 0.3f - 1.0f;
            CHECK(d >= gap - 1e-4f && d <= gap + 2 * t.tolerance);
        }

        /* ---- capsule ---- */
        geomlib_trimesh cap;
        geomlib_trimesh_init(&cap, 64, 64);
        make_capsule(&cap, 0.6f, 0.3f, 48, 12);
        geomlib_sphere_tree tc;
        geomlib_sphere_tree_init(&tc);
        geomlib_sphere_tree_params pc = prm;
        pc.leaf_size = 2;
        CHECK(geomlib_sphere_tree_build(&cap, &pc, &tc) == GEOMLIB_SPHERE_TREE_SUCCESS);
        printf("capsule: %zu spheres, %zu nodes, tol %.4f, uncovered %zu\n",
               tc.sphere_count, tc.node_count, tc.tolerance, tc.uncovered_samples);
        CHECK(tc.uncovered_samples == 0);
        worst = -FLT_MAX;
        for (size_t i = 0; i < tc.sphere_count; ++i)
            worst = fmaxf(worst, sd_capsule(tc.spheres[i].center, 0.6f, 0.3f) + tc.spheres[i].radius);
        printf("capsule: max protrusion vs analytic %.4f\n", worst);
        CHECK(worst <= 0.01f); /* polygonal mesh is inside the analytic capsule */
        S.clear();
        sample_surface(&cap, 20000, 7, S);
        ok = 0; maxd = 0;
        for (auto &s : S) {
            float d = geomlib_sphere_tree_point_distance(&tc, s, NULL);
            ok += d <= tc.tolerance;
            maxd = fmaxf(maxd, d);
        }
        printf("capsule: %zu/%zu fresh samples within tol, max gap %.4f\n", ok, S.size(), maxd);
        CHECK(ok >= (size_t)(0.99 * S.size()));
        CHECK(maxd <= 1.5f * tc.tolerance);
        check_hierarchy(tc);

        /* tree-tree vs brute force, translated capsule tree */
        for (int q = 0; q < 5; ++q) {
            std::vector<geomlib_sphere> moved(tc.spheres, tc.spheres + tc.sphere_count);
            for (auto &s : moved) s.center = V(s.center.x + 0.2f * q, s.center.y + 0.9f, s.center.z + 0.1f * q);
            geomlib_sphere_tree tm;
            CHECK(geomlib_sphere_tree_from_spheres(moved.data(), moved.size(), 3, &tm) == GEOMLIB_SPHERE_TREE_SUCCESS);
            check_hierarchy(tm);
            float bf = FLT_MAX;
            for (size_t i = 0; i < t.sphere_count; ++i)
                for (size_t j = 0; j < tm.sphere_count; ++j)
                    bf = fminf(bf, geomlib_vec3_length(geomlib_vec3_sub(t.spheres[i].center, tm.spheres[j].center)) -
                                       t.spheres[i].radius - tm.spheres[j].radius);
            uint32_t ia = 0, ib = 0;
            float d = geomlib_sphere_tree_tree_distance(&t, &tm, &ia, &ib);
            CHECK(fabsf(d - bf) < 1e-5f);
            CHECK(fabsf(geomlib_vec3_length(geomlib_vec3_sub(t.spheres[ia].center, tm.spheres[ib].center)) -
                        t.spheres[ia].radius - tm.spheres[ib].radius - d) < 1e-5f);
            geomlib_sphere_tree_free(&tm);
        }

        /* max_spheres cap is honoured */
        geomlib_sphere_tree t4;
        geomlib_sphere_tree_params p4 = prm;
        p4.max_spheres = 4;
        CHECK(geomlib_sphere_tree_build(&box, &p4, &t4) == GEOMLIB_SPHERE_TREE_SUCCESS);
        CHECK(t4.sphere_count <= 4 && t4.sphere_count > 0);
        CHECK(t4.uncovered_samples > 0);
        geomlib_sphere_tree_free(&t4);

        geomlib_sphere_tree_free(&t);
        geomlib_sphere_tree_free(&tc);
        geomlib_trimesh_free(&box);
        geomlib_trimesh_free(&cap);
    }
    CHECK(geomlib_sphere_tree_build(NULL, &prm, NULL) == GEOMLIB_SPHERE_TREE_ERROR_INVALID);

    if (g_fail) { fprintf(stderr, "%d failure(s)\n", g_fail); return 1; }
    printf("All sphere_tree tests passed\n");
    return 0;
}
