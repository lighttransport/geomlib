#include "broken_fixtures.h"

#include <cstdio>
#include <set>
#include <tuple>
#include <string>

#define CHECK(c, m) do { if (!(c)) { std::printf("FAIL: %s (line %d)\n", m, __LINE__); return 1; } \
                         std::printf("PASS: %s\n", m); } while (0)

static bool same(const geomlib_trimesh &a, const geomlib_trimesh &b)
{
    return a.vertex_count == b.vertex_count && a.triangle_count == b.triangle_count &&
           !std::memcmp(a.vertices, b.vertices, a.vertex_count * sizeof(geomlib_vec3)) &&
           !std::memcmp(a.indices, b.indices, 3 * a.triangle_count * sizeof(uint32_t));
}

/* Detach the last face of the first over-used edge until there is none. */
static void slow_detach(geomlib_trimesh *m, size_t *detached)
{
    for (*detached = 0;; ++*detached) {
        std::map<std::pair<uint32_t, uint32_t>, std::vector<size_t>> e;
        for (size_t c = 0; c < 3 * m->triangle_count; ++c)
            e[std::minmax(m->indices[c], m->indices[c % 3 == 2 ? c - 2 : c + 1])].push_back(c / 3);
        auto at = std::find_if(e.begin(), e.end(), [](auto &x) { return x.second.size() > 2; });
        if (at == e.end()) break;
        size_t t = at->second.back();
        for (int k = 0; k < 3; ++k) {
            geomlib_vec3 p = m->vertices[m->indices[3 * t + k]];
            uint32_t v = (uint32_t)m->vertex_count;
            geomlib_trimesh_add_vertex(m, p, NULL, NULL);
            m->indices[3 * t + k] = v;
        }
    }
    if (*detached) geomlib_split_nonmanifold_vertices(m);
}

static broken::soup random_soup(uint32_t seed, uint32_t vertices, uint32_t faces, int grid)
{
    broken::random r{seed * 7919u};
    broken::soup s;
    for (uint32_t i = 0; i < vertices; ++i)
        s.p.push_back(broken::v3(std::floor(grid * r()), std::floor(grid * r()), std::floor(grid * r())));
    for (uint32_t i = 0; i < 3 * faces; ++i) s.tri.push_back((uint32_t)(vertices * r()));
    return s;
}

int main()
{
    geomlib_trimesh m, n;
    geomlib_surface_repair_stats st;

    for (const broken::shape &shape : broken::all()) {
        std::string name = shape.name;
        CHECK(shape.build(40).mesh(&m), shape.name);
        double before = broken::check(m, false).volume;
        CHECK(geomlib_repair_surface(&m, NULL, &st) == 0, "repair");
        broken::report r = broken::check(m);
        geomlib_surface_report own;
        CHECK(geomlib_report_surface(&m, true, &own) == 0, "report");
        std::printf("  parts %d chi %d open %zu crossing %zu volume %.3f; merged %zu split %zu detached %zu "
                    "small %zu hidden %zu turned %zu slivers %zu filled %zu\n", r.parts, r.chi, r.open, r.crossing,
                    r.volume, st.merged_vertices, st.split_edges, st.detached_faces, st.small_parts,
                    st.hidden_parts, st.turned_faces, st.slivers, st.filled_holes);
        CHECK(own.parts == (size_t)r.parts && own.open_edges == r.open && own.crowded_edges == r.crowded &&
              own.turned_edges == r.turned && own.pinched_vertices == r.pinched && own.crossing_pairs == r.crossing,
              "own report agrees with the independent one");
        CHECK(!r.open && !r.crowded && !r.turned && !r.pinched && r.volume > 0, "closed, manifold, facing out");
        CHECK(m.normals != NULL, "normals are set");
        if (name == "overlap" || name == "handle" || name == "cad") {
            CHECK(r.crossing > 0 && std::fabs(r.volume - before) < 1e-3 * before && !geomlib_surface_is_clean(&own),
                  "crossing parts are kept and reported");
        } else {
            CHECK(r.parts == shape.parts && r.chi == shape.chi && geomlib_surface_is_clean(&own), "one clean part");
            CHECK(std::fabs(r.volume - (name == "tjunctions" ? 3.84 : 4.17)) < 0.06, "volume");
        }
        if (name == "hidden") CHECK(st.hidden_parts == 2, "hidden parts are counted");
        if (name == "crumbs") CHECK(st.small_parts == 30, "small parts are counted");
        if (name == "holes") CHECK(st.filled_holes == 4, "holes are counted");
        geomlib_trimesh_free(&m);
    }

    /* Good meshes stay as they are, at any scale */
    for (float scale : {1e-3f, 1.0f, 1e4f}) {
        CHECK(asset::blob(40, 0.04f, &m), "blob");
        broken::soup s;
        s.add(m, scale, broken::v3(0, 0, 0));
        geomlib_trimesh_free(&m);
        CHECK(s.mesh(&m) && s.mesh(&n), "copy");
        geomlib_surface_repair_params p = geomlib_surface_repair_params_default();
        p.weld = 0;
        CHECK(geomlib_repair_surface(&m, &p, &st) == 0, "repair of a good mesh");
        CHECK(st.slivers || same(m, n), "a good mesh is unchanged");
        std::printf("  slivers %zu\n", st.slivers);
        geomlib_trimesh_free(&m); geomlib_trimesh_free(&n);
    }
    CHECK(broken::hidden(24).mesh(&m), "hidden");
    {
        geomlib_surface_repair_params p = geomlib_surface_repair_params_default();
        p.remove_hidden = false;
        CHECK(geomlib_repair_surface(&m, &p, &st) == 0 && broken::check(m, false).parts == 3, "hidden parts can stay");
    }
    geomlib_trimesh_free(&m);

    /* Detaching gives what the plain method gives */
    for (uint32_t seed = 1; seed <= 200; ++seed) {
        broken::soup s = random_soup(seed, 4 + seed % 13, 3 + seed % 60, 6);
        size_t a = 0, b = 0;
        s.mesh(&m); s.mesh(&n);
        bool valid = true;
        for (size_t t = 0; t < s.tri.size(); t += 3)
            valid = valid && s.tri[t] != s.tri[t + 1] && s.tri[t + 1] != s.tri[t + 2] && s.tri[t + 2] != s.tri[t];
        if (valid || seed % 2) {
            geomlib_repair_nonmanifold_edges(&m, &a);
            slow_detach(&n, &b);
            if (a != b || !same(m, n)) { std::printf("FAIL: detach %u: %zu, %zu\n", seed, a, b); return 1; }
        }
        geomlib_trimesh_free(&m); geomlib_trimesh_free(&n);
    }
    std::printf("PASS: detaching agrees with the plain method\n");

    for (uint32_t seed = 1; seed <= 300; ++seed) {
        broken::soup s = random_soup(seed, 4 + seed % 40, 1 + seed % 120, 5);
        s.mesh(&m);
        geomlib_surface_repair_params p = geomlib_surface_repair_params_default();
        p.gap = seed % 3 ? 0.002f : 0.2f;
        p.max_hole_edges = -1;
        int rc = geomlib_repair_surface(&m, &p, &st);
        broken::report r = broken::check(m, false);
        if (rc == 0 && (r.crowded || r.turned || r.pinched || r.open)) {
            std::printf("FAIL: soup %u: crowded %zu turned %zu pinched %zu open %zu\n", seed, r.crowded, r.turned,
                        r.pinched, r.open);
            return 1;
        }
        geomlib_trimesh_free(&m);
    }
    std::printf("PASS: soups\n");

    /* On coarse balls, the rims of the holes have faces that hang by a corner */
    for (int n : {24, 32, 48}) {
        broken::holes(n).mesh(&m);
        CHECK(geomlib_repair_surface(&m, NULL, &st) == 0, "coarse ball with holes");
        broken::report r = broken::check(m);
        CHECK(!r.open && !r.crowded && !r.pinched && r.parts == 1 && r.chi == 2,
              "hanging faces do not become parts");
        std::set<std::tuple<float, float, float>> at;
        for (size_t i = 0; i < m.vertex_count; ++i)
            at.insert(std::make_tuple(m.vertices[i].x, m.vertices[i].y, m.vertices[i].z));
        CHECK(at.size() == m.vertex_count, "no two vertices share a position");
        geomlib_trimesh_free(&m);
    }

    geomlib_trimesh_init(&m, 3, 1);
    CHECK(geomlib_repair_surface(&m, NULL, NULL) == GEOMLIB_MESH_ERROR_INVALID, "empty mesh is an error");
    for (int i = 0; i < 3; ++i) geomlib_trimesh_add_vertex(&m, broken::v3((float)i, 0, 0), NULL, NULL);
    geomlib_trimesh_add_triangle(&m, 0, 1, 7);
    CHECK(geomlib_repair_surface(&m, NULL, NULL) == GEOMLIB_MESH_ERROR_INVALID, "bad index is an error");
    geomlib_trimesh_free(&m);
    std::printf("ALL TESTS PASSED\n");
    return 0;
}
