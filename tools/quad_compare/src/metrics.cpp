#include "metrics.h"

#include <geomlib/geomlib_distance.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <numeric>
#include <unordered_map>
#include <utility>
#include <vector>

bool add_hausdorff(CompareResult &result, const geomlib_trimesh &input,
                   const geomlib_quadmesh &output)
{
    geomlib_trimesh tris;
    geomlib_hausdorff_result hd;
    int rc = geomlib_quadmesh_to_trimesh(&output, &tris);
    if (rc != GEOMLIB_MESH_SUCCESS) return false;
    rc = geomlib_hausdorff_bounded(&input, &tris, &hd);
    geomlib_trimesh_free(&tris);
    if (rc != GEOMLIB_MESH_SUCCESS) return false;
    result.has_hausdorff = true;
    result.hausdorff_lower = hd.lower_bound;
    result.hausdorff_upper = hd.upper_bound;
    return true;
}

static uint32_t uf_find(std::vector<uint32_t> &parent, uint32_t x)
{
    uint32_t root = x;
    while (parent[root] != root) root = parent[root];
    while (parent[x] != root) {
        uint32_t next = parent[x];
        parent[x] = root;
        x = next;
    }
    return root;
}

bool add_loop_metrics(CompareResult &result, const geomlib_quadmesh &mesh)
{
    LoopMetrics &lm = result.loop_metrics;
    lm = LoopMetrics();
    const size_t vcount = mesh.vertex_count;
    if (vcount == 0) return true;

    struct EdgeInfo {
        uint32_t a = 0, b = 0;
        uint32_t face_count = 0;
        bool in_quad = false;
    };
    struct LoopInfo {
        std::vector<uint32_t> edges;
        std::vector<uint32_t> vertices;
    };
    auto pair_key = [](uint32_t a, uint32_t b) -> uint64_t {
        uint32_t lo = a < b ? a : b, hi = a < b ? b : a;
        return ((uint64_t)lo << 32) | (uint64_t)hi;
    };

    std::vector<EdgeInfo> edges;
    edges.reserve(mesh.quad_count * 4 + mesh.triangle_count * 3);
    std::unordered_map<uint64_t, uint32_t> edge_index;
    edge_index.reserve(edges.capacity() * 2 + 16);
    /* Per-vertex neighbour pairs that share a quad face at that vertex
     * (the two neighbours of the corner). Encoded as pair_key(prev, next). */
    std::vector<std::vector<uint64_t>> quad_adj(vcount);

    auto add_face = [&](const uint32_t *f, int n, bool is_quad) {
        for (int i = 0; i < n; ++i) {
            if (f[i] >= vcount) return;
            for (int j = i + 1; j < n; ++j)
                if (f[j] == f[i]) return;
        }
        for (int i = 0; i < n; ++i) {
            uint32_t a = f[i], b = f[(i + 1) % n];
            if (a == b) continue;
            uint64_t key = pair_key(a, b);
            auto it = edge_index.find(key);
            uint32_t ei;
            if (it == edge_index.end()) {
                ei = (uint32_t)edges.size();
                edge_index.emplace(key, ei);
                EdgeInfo e;
                e.a = a < b ? a : b;
                e.b = a < b ? b : a;
                edges.push_back(e);
            } else {
                ei = it->second;
            }
            edges[ei].face_count++;
            if (is_quad) edges[ei].in_quad = true;
        }
        if (is_quad) {
            for (int i = 0; i < n; ++i) {
                uint32_t prev = f[(i + n - 1) % n], next = f[(i + 1) % n];
                if (prev != next) quad_adj[f[i]].push_back(pair_key(prev, next));
            }
        }
    };
    for (size_t f = 0; f < mesh.quad_count; ++f)
        if (mesh.quads) add_face(&mesh.quads[f * 4], 4, true);
    for (size_t f = 0; f < mesh.triangle_count; ++f)
        if (mesh.triangles) add_face(&mesh.triangles[f * 3], 3, false);

    const size_t ecount = edges.size();
    std::vector<std::vector<uint32_t>> vert_edges(vcount);
    std::vector<char> boundary(vcount, 0);
    for (size_t ei = 0; ei < ecount; ++ei) {
        vert_edges[edges[ei].a].push_back((uint32_t)ei);
        vert_edges[edges[ei].b].push_back((uint32_t)ei);
        if (edges[ei].face_count == 1) {
            boundary[edges[ei].a] = 1;
            boundary[edges[ei].b] = 1;
        }
    }
    for (size_t v = 0; v < vcount; ++v) {
        if (boundary[v]) continue;
        size_t valence = vert_edges[v].size();
        lm.interior_valence_histogram[valence < 15 ? valence : 15]++;
    }
    if (ecount == 0) return true;

    /* Straight-through pairing at interior valence-4 vertices: entry edge
     * (nbr[i], v) continues to the unique other quad edge (v, nbr[j]) whose
     * far endpoint shares no quad face at v with nbr[i] (for a quad corner
     * that is the diagonally opposite edge). Pairing must be mutual. */
    std::vector<std::vector<uint32_t>> edge_adj(ecount);
    auto add_edge_adj = [&](uint32_t e1, uint32_t e2) {
        if (e1 == e2) return;
        for (uint32_t other : edge_adj[e1])
            if (other == e2) return;
        edge_adj[e1].push_back(e2);
        edge_adj[e2].push_back(e1);
    };
    for (size_t v = 0; v < vcount; ++v) {
        if (boundary[v] || vert_edges[v].size() != 4) continue;
        const uint32_t vv = (uint32_t)v;
        uint32_t nbr[4] = {}, eid[4] = {};
        for (int k = 0; k < 4; ++k) {
            eid[k] = vert_edges[v][k];
            nbr[k] = edges[eid[k]].a == vv ? edges[eid[k]].b : edges[eid[k]].a;
        }
        int partner[4] = {-1, -1, -1, -1};
        for (int i = 0; i < 4; ++i) {
            if (!edges[eid[i]].in_quad) continue;
            int cand = -1, cand_count = 0;
            for (int j = 0; j < 4; ++j) {
                if (j == i || !edges[eid[j]].in_quad) continue;
                uint64_t key = pair_key(nbr[i], nbr[j]);
                bool face_adjacent = false;
                for (uint64_t adj : quad_adj[v])
                    if (adj == key) { face_adjacent = true; break; }
                if (!face_adjacent) { cand = j; ++cand_count; }
            }
            if (cand_count == 1) partner[i] = cand;
        }
        for (int i = 0; i < 4; ++i) {
            int j = partner[i];
            if (j > i && partner[j] == i) add_edge_adj(eid[i], eid[j]);
        }
    }
    quad_adj.clear();
    quad_adj.shrink_to_fit();

    /* Chains are components of the edge graph linked by the pairings above.
     * A component is a closed loop when every edge links onward at both
     * ends (a cycle) and no vertex on it is a boundary vertex. Purely
     * triangular meshes have no quad edges, hence no pairings and no loops. */
    std::vector<LoopInfo> loops;
    std::vector<char> edge_seen(ecount, 0);
    size_t length_sum = 0;
    std::vector<uint32_t> stack, comp;
    for (size_t ei = 0; ei < ecount; ++ei) {
        if (edge_seen[ei] || !edges[ei].in_quad) continue;
        comp.clear();
        stack.clear();
        stack.push_back((uint32_t)ei);
        edge_seen[ei] = 1;
        while (!stack.empty()) {
            uint32_t e = stack.back();
            stack.pop_back();
            comp.push_back(e);
            for (uint32_t nb : edge_adj[e])
                if (!edge_seen[nb]) {
                    edge_seen[nb] = 1;
                    stack.push_back(nb);
                }
        }
        bool closed = comp.size() >= 3;
        if (closed)
            for (uint32_t e : comp)
                if (edge_adj[e].size() != 2) { closed = false; break; }
        if (!closed) continue;
        LoopInfo loop;
        loop.edges = comp;
        for (uint32_t e : comp) {
            if (boundary[edges[e].a] || boundary[edges[e].b]) { closed = false; break; }
            loop.vertices.push_back(edges[e].a);
            loop.vertices.push_back(edges[e].b);
        }
        if (!closed) continue;
        std::sort(loop.vertices.begin(), loop.vertices.end());
        loop.vertices.erase(std::unique(loop.vertices.begin(), loop.vertices.end()),
                            loop.vertices.end());
        lm.loop_edges += comp.size();
        length_sum += comp.size();
        if (lm.loop_length_min == 0 || comp.size() < lm.loop_length_min)
            lm.loop_length_min = comp.size();
        if (comp.size() > lm.loop_length_max) lm.loop_length_max = comp.size();
        loops.push_back(std::move(loop));
    }
    lm.closed_loops = loops.size();
    lm.loop_edge_fraction =
        ecount ? (double)lm.loop_edges / (double)ecount : 0.0;
    lm.loop_length_mean =
        loops.empty() ? 0.0 : (double)length_sum / (double)loops.size();
    if (loops.empty()) return true;

    /* Loop families: expand each loop to all vertices within graph
     * distance 3 (BFS rings), then union a pair when every vertex of each
     * loop lies in the other's expansion. Candidate pairs are loops that
     * own a vertex in the expansion, which is necessary for the test. */
    const size_t lcount = loops.size();
    std::vector<std::vector<uint32_t>> vertex_loops(vcount), expanded(lcount);
    for (size_t li = 0; li < lcount; ++li)
        for (uint32_t v : loops[li].vertices)
            vertex_loops[v].push_back((uint32_t)li);
    {
        std::vector<int> dist(vcount, -1);
        std::vector<uint32_t> bfs;
        for (size_t li = 0; li < lcount; ++li) {
            bfs.clear();
            for (uint32_t v : loops[li].vertices)
                if (dist[v] != 0) { dist[v] = 0; bfs.push_back(v); }
            for (size_t head = 0; head < bfs.size(); ++head) {
                uint32_t v = bfs[head];
                if (dist[v] >= 3) continue;
                for (uint32_t ei : vert_edges[v]) {
                    uint32_t u = edges[ei].a == v ? edges[ei].b : edges[ei].a;
                    if (dist[u] < 0) {
                        dist[u] = dist[v] + 1;
                        bfs.push_back(u);
                    }
                }
            }
            expanded[li] = bfs;
            for (uint32_t v : bfs) dist[v] = -1;
        }
    }

    std::vector<uint32_t> parent(lcount);
    std::iota(parent.begin(), parent.end(), 0u);
    std::vector<int> loop_seen(lcount, 0), vertex_mark(vcount, 0);
    int loop_token = 0, vertex_token = 0;
    auto next_vertex_token = [&]() {
        if (++vertex_token == 2000000000) {
            std::fill(vertex_mark.begin(), vertex_mark.end(), 0);
            vertex_token = 1;
        }
        return vertex_token;
    };
    for (size_t li = 0; li < lcount; ++li) {
        ++loop_token;
        std::vector<uint32_t> candidates;
        for (uint32_t v : expanded[li])
            for (uint32_t lj : vertex_loops[v]) {
                if (lj <= li || loop_seen[lj] == loop_token) continue;
                loop_seen[lj] = loop_token;
                candidates.push_back(lj);
            }
        for (uint32_t lj : candidates) {
            int token = next_vertex_token();
            for (uint32_t v : expanded[lj]) vertex_mark[v] = token;
            bool ok = true;
            for (uint32_t v : loops[li].vertices)
                if (vertex_mark[v] != token) { ok = false; break; }
            if (!ok) continue;
            token = next_vertex_token();
            for (uint32_t v : expanded[li]) vertex_mark[v] = token;
            for (uint32_t v : loops[lj].vertices)
                if (vertex_mark[v] != token) { ok = false; break; }
            if (!ok) continue;
            uint32_t ra = uf_find(parent, (uint32_t)li);
            uint32_t rb = uf_find(parent, lj);
            if (ra != rb) parent[ra] = rb;
        }
    }

    std::vector<uint32_t> roots(lcount);
    for (size_t li = 0; li < lcount; ++li) roots[li] = uf_find(parent, (uint32_t)li);
    std::sort(roots.begin(), roots.end());
    for (size_t i = 0; i < lcount;) {
        size_t j = i + 1;
        while (j < lcount && roots[j] == roots[i]) ++j;
        lm.loop_family_sizes.push_back(j - i);
        i = j;
    }
    std::sort(lm.loop_family_sizes.begin(), lm.loop_family_sizes.end(),
              [](size_t a, size_t b) { return a > b; });
    lm.loop_family_count = lm.loop_family_sizes.size();
    lm.loop_family_max = lm.loop_family_sizes.empty() ? 0 : lm.loop_family_sizes[0];
    for (size_t sz : lm.loop_family_sizes)
        lm.loop_family_variety +=
            (double)std::min(sz, (size_t)5) +
            0.1 * (double)(sz > 5 ? sz - 5 : 0);
    return true;
}

void print_json(const CompareResult &r, std::FILE *out)
{
    const geomlib_quadmesh_stats &s = r.stats;
    std::fprintf(out, "{");
    std::fprintf(out, "\"method\":\"%s\",", r.method.c_str());
    std::fprintf(out, "\"input\":\"%s\",", r.input.c_str());
    std::fprintf(out, "\"input_triangles\":%zu,", r.input_triangles);
    std::fprintf(out, "\"seconds\":%.6f,", r.seconds);
    std::fprintf(out, "\"vertices\":%zu,", s.vertex_count);
    std::fprintf(out, "\"quads\":%zu,", s.quad_count);
    std::fprintf(out, "\"triangles\":%zu,", s.triangle_count);
    std::fprintf(out, "\"edge_count\":%zu,", s.edge_count);
    std::fprintf(out, "\"boundary_edges\":%zu,", s.boundary_edges);
    std::fprintf(out, "\"nonmanifold_edges\":%zu,", s.nonmanifold_edges);
    std::fprintf(out, "\"irregular_vertices\":%zu,", s.irregular_vertices);
    std::fprintf(out, "\"euler_characteristic\":%d,", s.euler_characteristic);
    std::fprintf(out, "\"is_manifold\":%s,", s.is_manifold ? "true" : "false");
    std::fprintf(out, "\"is_oriented\":%s,", s.is_oriented ? "true" : "false");
    std::fprintf(out, "\"all_quad_ratio\":%.6f,", s.all_quad_ratio);
    std::fprintf(out, "\"min_scaled_jacobian\":%.6f,", s.min_scaled_jacobian);
    std::fprintf(out, "\"mean_scaled_jacobian\":%.6f,", s.mean_scaled_jacobian);
    std::fprintf(out, "\"min_angle\":%.6f,", s.min_angle);
    std::fprintf(out, "\"max_angle\":%.6f,", s.max_angle);
    std::fprintf(out, "\"mean_angle_deviation\":%.6f,", s.mean_angle_deviation);
    std::fprintf(out, "\"max_planarity_error\":%.6f,", s.max_planarity_error);
    std::fprintf(out, "\"mean_planarity_error\":%.6f,", s.mean_planarity_error);
    std::fprintf(out, "\"min_aspect_ratio\":%.6f,", s.min_aspect_ratio);
    std::fprintf(out, "\"max_aspect_ratio\":%.6f,", s.max_aspect_ratio);
    if (r.has_hausdorff) {
        std::fprintf(out, "\"hausdorff_lower\":%.6f,", r.hausdorff_lower);
        std::fprintf(out, "\"hausdorff_upper\":%.6f,", r.hausdorff_upper);
    } else {
        std::fprintf(out, "\"hausdorff_lower\":null,");
        std::fprintf(out, "\"hausdorff_upper\":null,");
    }
    const LoopMetrics &lm = r.loop_metrics;
    std::fprintf(out, "\"closed_loops\":%zu,", lm.closed_loops);
    std::fprintf(out, "\"loop_edges\":%zu,", lm.loop_edges);
    std::fprintf(out, "\"loop_edge_fraction\":%.6f,", lm.loop_edge_fraction);
    std::fprintf(out, "\"loop_length_min\":%zu,", lm.loop_length_min);
    std::fprintf(out, "\"loop_length_mean\":%.6f,", lm.loop_length_mean);
    std::fprintf(out, "\"loop_length_max\":%zu,", lm.loop_length_max);
    std::fprintf(out, "\"loop_family_count\":%zu,", lm.loop_family_count);
    std::fprintf(out, "\"loop_family_sizes\":[");
    for (size_t i = 0; i < lm.loop_family_sizes.size(); ++i)
        std::fprintf(out, "%s%zu", i ? "," : "", lm.loop_family_sizes[i]);
    std::fprintf(out, "],");
    std::fprintf(out, "\"loop_family_max\":%zu,", lm.loop_family_max);
    std::fprintf(out, "\"loop_family_variety\":%.6f,", lm.loop_family_variety);
    std::fprintf(out, "\"interior_valence_histogram\":[");
    for (int i = 0; i < 16; ++i)
        std::fprintf(out, "%s%u", i ? "," : "", lm.interior_valence_histogram[i]);
    std::fprintf(out, "],");
    std::fprintf(out, "\"valence_histogram\":[");
    for (int i = 0; i < 16; ++i)
        std::fprintf(out, "%s%u", i ? "," : "", s.valence_histogram[i]);
    std::fprintf(out, "]}");
    std::fprintf(out, "\n");
}

void print_csv_header(std::FILE *out)
{
    std::fprintf(out,
        "method,input,input_triangles,seconds,vertices,quads,triangles,"
        "edge_count,boundary_edges,nonmanifold_edges,irregular_vertices,"
        "euler_characteristic,is_manifold,is_oriented,all_quad_ratio,"
        "min_scaled_jacobian,mean_scaled_jacobian,min_angle,max_angle,"
        "mean_angle_deviation,max_planarity_error,mean_planarity_error,"
        "min_aspect_ratio,max_aspect_ratio,hausdorff_lower,hausdorff_upper,"
        "closed_loops,loop_edges,loop_edge_fraction,loop_length_min,"
        "loop_length_mean,loop_length_max,loop_family_count,loop_family_max,"
        "loop_family_variety,interior_valence_3,interior_valence_5,"
        "interior_valence_ge6\n");
}

void print_csv(const CompareResult &r, std::FILE *out)
{
    const geomlib_quadmesh_stats &s = r.stats;
    std::fprintf(out, "%s,%s,%zu,%.6f,%zu,%zu,%zu,%zu,%zu,%zu,%zu,%d,%d,%d,"
                      "%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f",
                 r.method.c_str(), r.input.c_str(), r.input_triangles,
                 r.seconds, s.vertex_count, s.quad_count, s.triangle_count,
                 s.edge_count, s.boundary_edges, s.nonmanifold_edges,
                 s.irregular_vertices, s.euler_characteristic,
                 s.is_manifold, s.is_oriented, s.all_quad_ratio,
                 s.min_scaled_jacobian, s.mean_scaled_jacobian, s.min_angle,
                 s.max_angle, s.mean_angle_deviation, s.max_planarity_error,
                 s.mean_planarity_error, s.min_aspect_ratio,
                 s.max_aspect_ratio);
    if (r.has_hausdorff)
        std::fprintf(out, ",%.6f,%.6f", r.hausdorff_lower,
                     r.hausdorff_upper);
    else
        std::fprintf(out, ",,");
    const LoopMetrics &lm = r.loop_metrics;
    uint32_t interior_ge6 = 0;
    for (int i = 6; i < 16; ++i) interior_ge6 += lm.interior_valence_histogram[i];
    std::fprintf(out, ",%zu,%zu,%.6f,%zu,%.6f,%zu,%zu,%zu,%.6f,%u,%u,%u\n",
                 lm.closed_loops, lm.loop_edges, lm.loop_edge_fraction,
                 lm.loop_length_min, lm.loop_length_mean, lm.loop_length_max,
                 lm.loop_family_count, lm.loop_family_max,
                 lm.loop_family_variety, lm.interior_valence_histogram[3],
                 lm.interior_valence_histogram[5], interior_ge6);
}
