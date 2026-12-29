/*
 * geomlib - Field-aligned quadrangulation: the boundary of open surfaces.
 *
 * The boundary loops are split at their corners into arcs. Each arc becomes a
 * straight line of the integer grid, and each corner a grid point that takes a
 * fixed number of quarter turns.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_quad_internal.h"

#include <stdlib.h>
#include <string.h>

#define FQ_BEND_TURN (20.0 * 3.14159265358979323846 / 180.0) /* a bend turns by more */

int geomlib_fq_half_edges(const geomlib_trimesh *m, uint32_t *opp)
{
    size_t n = 3 * m->triangle_count, i, k;
    fq_map he;
    int created, rc = GEOMLIB_MESH_ERROR_MEMORY;
    memset(&he, 0, sizeof(he));
    if (geomlib_fq_map_init(&he, n + 1) != GEOMLIB_MESH_SUCCESS) return rc;
    for (i = 0; i < n; ++i) {
        uint32_t a = m->indices[i], b = m->indices[i % 3 == 2 ? i - 2 : i + 1];
        created = 0;
        k = geomlib_fq_map_slot(&he, ((uint64_t)a << 32) | b, &created);
        if (k == SIZE_MAX) goto done;
        /* Two triangles use the edge in the same direction. */
        if (!created || a == b) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
        he.val[k] = (uint32_t)i;
    }
    for (i = 0; i < n; ++i) {
        uint32_t a = m->indices[i], b = m->indices[i % 3 == 2 ? i - 2 : i + 1];
        k = geomlib_fq_map_find(&he, ((uint64_t)b << 32) | a);
        opp[i] = k == SIZE_MAX ? UINT32_MAX : he.val[k];
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    geomlib_fq_map_free(&he);
    return rc;
}

void geomlib_fq_boundary_free(fq_boundary *b)
{
    free(b->vert); free(b->start); free(b->corner); free(b->loop); free(b->bend);
    memset(b, 0, sizeof(*b));
}

/* Drop pairs of an outer and an inner corner that are closer than `near_by`: the
 * steps of a jagged outline. They become bends if `bend` is set. */
static void boundary_merge(const geomlib_trimesh *m, fq_boundary *b, double near_by, uint8_t bend)
{
    size_t l, i, j, n;
    for (l = 0; l < b->nloop; ++l) {
        const uint32_t *v = b->vert + b->start[l];
        int changed = 1;
        n = b->start[l + 1] - b->start[l];
        while (changed) {
            changed = 0;
            for (i = 0; i < n; ++i) {
                double len = 0.0;
                int32_t c = b->corner[v[i]];
                if (c == 0) continue;
                for (j = 1; j < n; ++j) {
                    uint32_t p = v[(i + j - 1) % n], q = v[(i + j) % n];
                    len += (double)geomlib_vec3_length(geomlib_vec3_sub(m->vertices[q], m->vertices[p]));
                    if (len >= near_by) break;
                    if (b->corner[q] == 0) continue;
                    if (b->corner[q] == -c) {
                        b->corner[q] = b->corner[v[i]] = 0;
                        b->bend[q] = b->bend[v[i]] = bend;
                        changed = 1;
                    }
                    break;
                }
            }
        }
    }
}

#define FQ_JOINT_BINS 121

/* Quarter turns for the corners of one loop that also keep the directions of the edges
 * between them. A tooth of a saw turns by almost nothing in total, but its two corners
 * rounded alone can add up to a quarter turn. The state is the sum of the rounding
 * errors so far. It fades over two quads, so that round outlines stay smooth. */
static int boundary_joint(const geomlib_trimesh *m, fq_boundary *b, const double *sum, size_t l)
{
    enum { MID = FQ_JOINT_BINS / 2 };
    const double pi = 3.14159265358979323846, bin = pi / MID;
    const uint32_t *v = b->vert + b->start[l];
    size_t n = b->start[l + 1] - b->start[l], i;
    /* Three times around: the start has no effect on the second round, nor the end. */
    size_t steps = 3 * n;
    double cost[FQ_JOINT_BINS], next[FQ_JOINT_BINS];
    uint8_t *from;
    int8_t *turn;
    int s, k, best = 0;
    for (i = 0; i < n && b->corner[v[i]] == 0; ++i) {}
    if (i == n) return GEOMLIB_MESH_SUCCESS;
    from = (uint8_t *)malloc(steps * FQ_JOINT_BINS);
    turn = (int8_t *)malloc(steps * FQ_JOINT_BINS);
    if (!from || !turn) { free(from); free(turn); return GEOMLIB_MESH_ERROR_MEMORY; }
    for (s = 0; s < FQ_JOINT_BINS; ++s) cost[s] = s == MID ? 0.0 : 1e300;
    for (i = 0; i < steps; ++i) {
        uint32_t a = v[i % n], c = v[(i + 1) % n];
        double len = (double)geomlib_vec3_length(geomlib_vec3_sub(m->vertices[c], m->vertices[a])) / b->quad;
        double fade = exp(-0.5 * len);
        for (s = 0; s < FQ_JOINT_BINS; ++s) next[s] = 1e300;
        for (s = 0; s < FQ_JOINT_BINS; ++s) {
            if (!(cost[s] < 1e299)) continue;
            for (k = -2; k <= 1; ++k) {
                double own = pi - sum[a] - k * 0.5 * pi, all = (s - MID) * bin + own, total;
                int to = (int)floor(all * fade / bin + 0.5) + MID;
                if (k != 0 && b->corner[a] == 0) continue;
                if (to < 0) to = 0;
                if (to >= FQ_JOINT_BINS) to = FQ_JOINT_BINS - 1;
                total = cost[s] + own * own + len * all * all;
                if (!(total < next[to])) continue;
                next[to] = total;
                from[i * FQ_JOINT_BINS + (size_t)to] = (uint8_t)s;
                turn[i * FQ_JOINT_BINS + (size_t)to] = (int8_t)k;
            }
        }
        memcpy(cost, next, sizeof(cost));
    }
    for (s = 1; s < FQ_JOINT_BINS; ++s) if (cost[s] < cost[best]) best = s;
    if (cost[best] < 1e299)
        for (i = steps; i-- > 0;) {
            size_t at = i * FQ_JOINT_BINS + (size_t)best;
            if (i / n == 1) b->corner[v[i % n]] = turn[at];
            best = from[at];
        }
    free(from); free(turn);
    return GEOMLIB_MESH_SUCCESS;
}

int geomlib_fq_boundary_build(const geomlib_trimesh *m, double quad, fq_corners mode, fq_boundary *b)
{
    const int strict = mode >= FQ_CORNERS_SHARP;
    const double pi = 3.14159265358979323846;
    size_t n = 3 * m->triangle_count, V = m->vertex_count, i, at = 0;
    uint32_t *opp = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    uint32_t *next = (uint32_t *)malloc((V + 1) * sizeof(uint32_t));
    double *sum = (double *)calloc(V + 1, sizeof(double));
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    memset(b, 0, sizeof(*b));
    b->corner = (int32_t *)calloc(V + 1, sizeof(int32_t));
    b->loop = (int32_t *)malloc((V + 1) * sizeof(int32_t));
    b->bend = (uint8_t *)calloc(V + 1, 1);
    b->quad = quad;
    if (!opp || !next || !sum || !b->corner || !b->loop || !b->bend) goto done;
    rc = geomlib_fq_half_edges(m, opp);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    rc = GEOMLIB_MESH_ERROR_INVALID;
    for (i = 0; i < V; ++i) { next[i] = UINT32_MAX; b->loop[i] = -1; }
    for (i = 0; i < n; ++i) {
        uint32_t a = m->indices[i], c = m->indices[i % 3 == 2 ? i - 2 : i + 1];
        uint32_t d = m->indices[i % 3 == 0 ? i + 2 : i - 1];
        geomlib_vec3 p = geomlib_vec3_sub(m->vertices[c], m->vertices[a]);
        geomlib_vec3 q = geomlib_vec3_sub(m->vertices[d], m->vertices[a]);
        sum[a] += atan2((double)geomlib_vec3_length(geomlib_vec3_cross(p, q)), (double)geomlib_vec3_dot(p, q));
        if (opp[i] != UINT32_MAX) continue;
        if (next[a] != UINT32_MAX) goto done; /* the boundary touches itself */
        next[a] = c;
        ++b->nb;
    }
    b->vert = (uint32_t *)malloc((b->nb + 1) * sizeof(uint32_t));
    b->start = (size_t *)malloc((b->nb + 1) * sizeof(size_t));
    if (!b->vert || !b->start) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (i = 0; i < V; ++i) {
        uint32_t v = (uint32_t)i;
        if (next[i] == UINT32_MAX || b->loop[i] >= 0) continue;
        b->start[b->nloop] = at;
        do {
            if (next[v] == UINT32_MAX || b->loop[v] >= 0) goto done;
            b->loop[v] = (int32_t)b->nloop;
            b->vert[at++] = v;
            v = next[v];
        } while (v != i);
        ++b->nloop;
    }
    b->start[b->nloop] = at;
    for (i = 0; i < b->nb; ++i) {
        uint32_t v = b->vert[i];
        double turn = pi - sum[v];
        /* A little tolerance keeps the corners of a regular octagon together. */
        if (fabs(turn) > (strict ? pi / 3.0 : pi / 4.0) + 1e-3) {
            double c = floor(turn / (0.5 * pi) + 0.5);
            b->corner[v] = c > 0.5 ? 1 : c < -1.5 ? -2 : -1;
        }
    }
    for (i = 0; i < b->nloop && mode == FQ_CORNERS_JOINT; ++i) {
        rc = boundary_joint(m, b, sum, i);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }
    for (i = 0; i < b->nb; ++i) {
        size_t j = geomlib_fq_rim_next(b, i), k = geomlib_fq_rim_next(b, j);
        geomlib_vec3 p = geomlib_vec3_sub(m->vertices[b->vert[j]], m->vertices[b->vert[i]]);
        geomlib_vec3 q = geomlib_vec3_sub(m->vertices[b->vert[k]], m->vertices[b->vert[j]]);
        double turn = atan2((double)geomlib_vec3_length(geomlib_vec3_cross(p, q)), (double)geomlib_vec3_dot(p, q));
        b->bend[b->vert[j]] = b->corner[b->vert[j]] == 0 && turn > FQ_BEND_TURN;
    }
    boundary_merge(m, b, (mode == FQ_CORNERS_SHARPER ? 2.0 : strict ? 1.0 : 0.5) * quad, (uint8_t)strict);
    for (i = 0; i < b->nb; ++i) b->turns += b->corner[b->vert[i]];
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(opp); free(next); free(sum);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_fq_boundary_free(b);
    return rc;
}

int geomlib_fq_split_bridges(const geomlib_trimesh *m, geomlib_trimesh *out)
{
    size_t n = 3 * m->triangle_count, V = m->vertex_count, i, t, count = 0, tri = 0;
    uint32_t *opp = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    uint32_t *mid = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    uint8_t *on = (uint8_t *)calloc(V + 1, 1);
    geomlib_trimesh r = {0};
    int rc = GEOMLIB_MESH_ERROR_MEMORY, k;
    memset(out, 0, sizeof(*out));
    if (!opp || !mid || !on) goto done;
    rc = geomlib_fq_half_edges(m, opp);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    for (i = 0; i < n; ++i)
        if (opp[i] == UINT32_MAX) on[m->indices[i]] = on[m->indices[i % 3 == 2 ? i - 2 : i + 1]] = 1;
    for (i = 0; i < n; ++i) {
        mid[i] = UINT32_MAX;
        if (opp[i] == UINT32_MAX || !on[m->indices[i]] || !on[m->indices[i % 3 == 2 ? i - 2 : i + 1]]) continue;
        mid[i] = opp[i] < i ? mid[opp[i]] : (uint32_t)(V + count++);
    }
    r.vertices = (geomlib_vec3 *)malloc((V + count + 1) * sizeof(geomlib_vec3));
    r.indices = (uint32_t *)malloc((n + 6 * count + 1) * sizeof(uint32_t));
    if (!r.vertices || !r.indices) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    memcpy(r.vertices, m->vertices, V * sizeof(geomlib_vec3));
    for (i = 0; i < n; ++i)
        if (mid[i] != UINT32_MAX)
            r.vertices[mid[i]] = geomlib_vec3_mul(geomlib_vec3_add(
                m->vertices[m->indices[i]], m->vertices[m->indices[i % 3 == 2 ? i - 2 : i + 1]]), 0.5f);
    for (t = 0; t < m->triangle_count; ++t) {
        const uint32_t *f = &m->indices[3 * t], *g = &mid[3 * t];
        int cuts = (g[0] != UINT32_MAX) + (g[1] != UINT32_MAX) + (g[2] != UINT32_MAX), s = 0;
        uint32_t a, b, c, x, y, tr[12];
        if (cuts == 1) while (g[s] == UINT32_MAX) ++s;
        if (cuts == 2) while (g[(s + 2) % 3] != UINT32_MAX) ++s; /* s and s + 1 are split */
        a = f[s]; b = f[(s + 1) % 3]; c = f[(s + 2) % 3];
        x = g[s]; y = g[(s + 1) % 3];
        switch (cuts) {
            case 0: { const uint32_t q[3] = {a, b, c}; memcpy(tr, q, sizeof(q)); break; }
            case 1: { const uint32_t q[6] = {a, x, c, x, b, c}; memcpy(tr, q, sizeof(q)); break; }
            case 2: { const uint32_t q[9] = {x, b, y, a, x, y, a, y, c}; memcpy(tr, q, sizeof(q)); break; }
            default: {
                const uint32_t z = g[(s + 2) % 3], q[12] = {a, x, z, x, b, y, z, y, c, x, y, z};
                memcpy(tr, q, sizeof(q));
            }
        }
        for (k = 0; k < 3 * (cuts + 1); ++k) r.indices[3 * tri + (size_t)k] = tr[k];
        tri += (size_t)cuts + 1;
    }
    r.vertex_count = V + count;
    r.triangle_count = tri;
    rc = geomlib_qm_copy_trimesh(&r, out);
done:
    free(opp); free(mid); free(on); free(r.vertices); free(r.indices);
    return rc;
}

/* Tree and cotree on the surface whose boundary loops are shrunk to points. What
 * stays after pruning are the tree paths to the cones and loops, and two cycles
 * per handle. */
int geomlib_fq_open_cut(const geomlib_trimesh *m, const fq_boundary *b, const int32_t *cones,
                        uint32_t **seams, size_t *nseams)
{
    size_t T = m->triangle_count, V = m->vertex_count, n = 3 * T, i, k, qh, qt = 0, P = V + b->nloop, kept = 0;
    uint32_t *opp = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    uint32_t *start = (uint32_t *)calloc(P + 2, sizeof(uint32_t)), *fan = (uint32_t *)malloc((n + 1) * sizeof(uint32_t));
    uint32_t *queue = (uint32_t *)malloc((P + T + 1) * sizeof(uint32_t)), *deg = (uint32_t *)calloc(P + 1, sizeof(uint32_t));
    uint8_t *mark = (uint8_t *)calloc(n + 1, 1), *seen = (uint8_t *)calloc(P + T + 1, 1);
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    *seams = NULL;
    *nseams = 0;
#define NODE(v) (b->loop[v] >= 0 ? V + (size_t)b->loop[v] : (size_t)(v))
#define TIP(i) m->indices[(i) % 3 == 2 ? (i) - 2 : (i) + 1]
    if (!opp || !start || !fan || !queue || !deg || !mark || !seen) goto done;
    rc = geomlib_fq_half_edges(m, opp);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    for (i = 0; i < n; ++i) ++start[NODE(m->indices[i]) + 1];
    for (i = 0; i < P; ++i) start[i + 1] += start[i];
    for (i = n; i-- > 0;) fan[start[NODE(m->indices[i])] + deg[NODE(m->indices[i])]++] = (uint32_t)i;
    memset(deg, 0, P * sizeof(uint32_t));
    /* mark: 1 for the vertex tree, 2 for the triangle tree */
    queue[qt++] = (uint32_t)(b->nloop ? V : 0);
    seen[queue[0]] = 1;
    for (qh = 0; qh < qt; ++qh) {
        size_t v = queue[qh];
        for (k = start[v]; k < start[v + 1]; ++k) {
            uint32_t g = fan[k];
            size_t q = NODE(TIP(g));
            if (opp[g] == UINT32_MAX || seen[q]) continue;
            seen[q] = 1;
            mark[g] = mark[opp[g]] = 1;
            queue[qt++] = (uint32_t)q;
        }
    }
    memset(seen, 0, P + T);
    qt = 0;
    queue[qt++] = 0;
    seen[0] = 1;
    for (qh = 0; qh < qt; ++qh)
        for (k = 0; k < 3; ++k) {
            size_t g = 3 * (size_t)queue[qh] + k;
            if (opp[g] == UINT32_MAX || mark[g] || seen[opp[g] / 3]) continue;
            seen[opp[g] / 3] = 1;
            mark[g] = mark[opp[g]] = 2;
            queue[qt++] = opp[g] / 3;
        }
    rc = GEOMLIB_MESH_ERROR_INVALID;
    if (qt != T) goto done;
    for (i = 0; i < n; ++i) {
        if (opp[i] == UINT32_MAX) { mark[i] = 2; continue; }
        if (mark[i] == 2) continue;
        mark[i] = 1;
        ++deg[NODE(m->indices[i])];
    }
    qt = 0;
#define LOOSE(p) (deg[p] == 1 && (p) < V && cones[p] == 0)
    for (i = 0; i < V; ++i) if (LOOSE(i)) queue[qt++] = (uint32_t)i;
    for (qh = 0; qh < qt; ++qh) {
        size_t v = queue[qh], q;
        if (deg[v] != 1) continue;
        for (k = start[v]; k < start[v + 1] && mark[fan[k]] != 1; ++k) {}
        if (k == start[v + 1]) goto done;
        q = NODE(TIP(fan[k]));
        mark[fan[k]] = mark[opp[fan[k]]] = 2;
        --deg[v];
        --deg[q];
        if (LOOSE(q)) queue[qt++] = (uint32_t)q;
    }
    for (i = 0; i < n; ++i) kept += mark[i] == 1 && opp[i] > i;
    *seams = (uint32_t *)malloc((2 * kept + 2) * sizeof(uint32_t));
    if (!*seams) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (i = 0; i < n; ++i)
        if (mark[i] == 1 && opp[i] > i) {
            (*seams)[2 * *nseams] = m->indices[i];
            (*seams)[2 * (*nseams)++ + 1] = TIP(i);
        }
    rc = GEOMLIB_MESH_SUCCESS;
#undef NODE
#undef TIP
#undef LOOSE
done:
    free(opp); free(start); free(fan); free(queue); free(deg); free(mark); free(seen);
    return rc;
}

typedef struct fq_side_vertex { double pos; uint32_t v; } fq_side_vertex;

static int side_vertex_compare(const void *pa, const void *pb)
{
    const fq_side_vertex *a = (const fq_side_vertex *)pa, *b = (const fq_side_vertex *)pb;
    if (a->pos != b->pos) return a->pos < b->pos ? -1 : 1;
    return a->v < b->v ? -1 : a->v > b->v;
}

/* Angle between boundary edge k and the one after it. */
static double rim_turn(const fq_boundary *b, const geomlib_vec3 *x, size_t k)
{
    size_t i = geomlib_fq_rim_next(b, k), j = geomlib_fq_rim_next(b, i);
    geomlib_vec3 p = geomlib_vec3_sub(x[b->vert[i]], x[b->vert[k]]);
    geomlib_vec3 q = geomlib_vec3_sub(x[b->vert[j]], x[b->vert[i]]);
    return atan2((double)geomlib_vec3_length(geomlib_vec3_cross(p, q)), (double)geomlib_vec3_dot(p, q));
}

/* Give the vertices of every side between two corners to the bends of that side, in
 * order and with the least movement. Taking the nearest vertex for one bend after the
 * other can leave none for the last. Vertices without a bend stay between their
 * neighbours. Sides with fewer vertices than bends are left alone. */
static int rim_shift(fq_rim *r, geomlib_quadmesh *q)
{
    const fq_boundary *b = r->b;
    const geomlib_vec3 *x = r->m->vertices;
    size_t V = q->vertex_count, first, i, j, k;
    double *pos = (double *)malloc((b->nb + 2) * sizeof(double));
    size_t *edge = (size_t *)malloc((b->nb + 2) * sizeof(size_t));
    size_t *bend = (size_t *)malloc((b->nb + 2) * sizeof(size_t));
    size_t *soft = (size_t *)malloc((b->nb + 2) * sizeof(size_t));
    size_t *slot = (size_t *)malloc((b->nb + 1) * sizeof(size_t));
    fq_side_vertex *s = (fq_side_vertex *)malloc((V + 2) * sizeof(fq_side_vertex));
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    if (!pos || !edge || !bend || !soft || !slot || !s) goto done;
    for (first = 0; first < b->nb; ++first) {
        size_t n = 0, nb = 0, nsoft = 0, ns = 0, w;
        double turned = 0.0;
        double *cost;
        uint8_t *took;
        if (b->corner[b->vert[first]] == 0) continue;
        for (i = 0; i < b->nb; ++i) slot[i] = SIZE_MAX;
        pos[0] = 0.0;
        for (k = first; n < b->nb; k = i) {
            i = geomlib_fq_rim_next(b, k);
            edge[n] = k;
            slot[k] = n;
            pos[n + 1] = pos[n] + (double)geomlib_vec3_length(geomlib_vec3_sub(x[b->vert[i]], x[b->vert[k]]));
            ++n;
            if (b->corner[b->vert[i]] != 0) break;
            turned += rim_turn(b, x, k);
            if (b->bend[b->vert[i]]) bend[nb++] = n; /* bend at the start of edge n */
            if (b->bend[b->vert[i]] || turned > FQ_BEND_TURN) {
                soft[nsoft++] = n;
                turned = 0.0;
            }
        }
        for (j = 0; j < V; ++j) {
            if (r->at[j] == SIZE_MAX || r->fixed[j] || slot[r->at[j]] == SIZE_MAX) continue;
            i = slot[r->at[j]];
            s[ns].pos = pos[i] + (double)geomlib_vec3_length(geomlib_vec3_sub(q->vertices[j], x[b->vert[r->at[j]]]));
            s[ns++].v = (uint32_t)j;
        }
        /* A round part turns a little at each vertex: take a bend wherever the turns add
         * up to one, if there are enough vertices. */
        if (ns >= nsoft) { memcpy(bend, soft, nsoft * sizeof(size_t)); nb = nsoft; }
        if (nb == 0 || ns < nb) continue;
        qsort(s, ns, sizeof(*s), side_vertex_compare);
        /* cost[i][j]: the first i bends have vertices among the first j */
        w = ns + 1;
        cost = (double *)malloc((nb + 1) * w * sizeof(double));
        took = (uint8_t *)calloc((nb + 1) * w, 1);
        if (!cost || !took) { free(cost); free(took); goto done; }
        for (j = 0; j < w; ++j) cost[j] = 0.0;
        for (i = 1; i <= nb; ++i) {
            cost[i * w] = 1e300;
            for (j = 1; j < w; ++j) {
                double d = s[j - 1].pos - pos[bend[i - 1]], with = cost[(i - 1) * w + j - 1] + d * d;
                took[i * w + j] = with < cost[i * w + j - 1];
                cost[i * w + j] = took[i * w + j] ? with : cost[i * w + j - 1];
            }
        }
        for (i = nb, j = ns; i > 0 && j > 0; --j) {
            if (!took[i * w + j]) continue;
            s[j - 1].pos = pos[bend[--i]];
            r->fixed[s[j - 1].v] = 1;
        }
        free(cost);
        free(took);
        /* Spread the vertices between two kept ones when they are no longer between them. */
        for (i = 0; i < ns; i = j + 1) {
            double lo = i ? s[i - 1].pos : 0.0, hi;
            int out = 0;
            for (j = i; j < ns && !r->fixed[s[j].v]; ++j) {}
            hi = j < ns ? s[j].pos : pos[n];
            for (k = i; k < j; ++k) out |= !(s[k].pos > lo && s[k].pos < hi);
            for (k = i; out && k < j; ++k)
                s[k].pos = lo + (hi - lo) * (double)(k - i + 1) / (double)(j - i + 1);
        }
        for (i = 0, k = 0; i < ns; ++i) {
            double len;
            geomlib_vec3 p;
            while (k + 1 < n && pos[k + 1] <= s[i].pos) ++k;
            p = x[b->vert[edge[k]]];
            len = pos[k + 1] - pos[k];
            r->at[s[i].v] = edge[k];
            q->vertices[s[i].v] = geomlib_vec3_add(p, geomlib_vec3_mul(
                geomlib_vec3_sub(x[b->vert[geomlib_fq_rim_next(b, edge[k])]], p),
                len > 0.0 ? qm_clampf((float)((s[i].pos - pos[k]) / len), 0.0f, 1.0f) : 0.0f));
        }
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(pos); free(edge); free(bend); free(soft); free(slot); free(s);
    return rc;
}

int geomlib_fq_rim_init(fq_rim *r, const geomlib_trimesh *m, const fq_boundary *b, int snap, geomlib_quadmesh *q)
{
    size_t n = 4 * q->quad_count, i, j;
    qm_corner *c = (qm_corner *)malloc((n + 1) * sizeof(qm_corner));
    memset(r, 0, sizeof(*r));
    r->m = m;
    r->b = b;
    r->at = (size_t *)malloc((q->vertex_count + 1) * sizeof(size_t));
    r->fixed = (uint8_t *)calloc(q->vertex_count + 1, 1);
    if (!c || !r->at || !r->fixed) { free(c); geomlib_fq_rim_free(r); return GEOMLIB_MESH_ERROR_MEMORY; }
    for (i = 0; i < q->vertex_count; ++i) r->at[i] = SIZE_MAX;
    for (i = 0; i < n; ++i) {
        uint32_t x = q->quads[i], y = q->quads[i % 4 == 3 ? i - 3 : i + 1];
        c[i].a = x < y ? x : y;
        c[i].b = x < y ? y : x;
        c[i].face = (uint32_t)(i / 4);
    }
    geomlib_qm_sort_corners(c, n);
    for (i = 0; i < n; i = j) {
        int e;
        for (j = i + 1; j < n && c[j].a == c[i].a && c[j].b == c[i].b; ++j) {}
        if (j - i != 1) continue;
        for (e = 0; e < 2; ++e) {
            uint32_t v = e ? c[i].b : c[i].a;
            size_t k;
            double best = 1e300;
            if (r->at[v] != SIZE_MAX) continue;
            for (k = 0; k < b->nb; ++k) {
                geomlib_vec3 p;
                double d = geomlib_fq_rim_segment(r, k, q->vertices[v], &p);
                if (d < best) { best = d; r->at[v] = k; }
            }
            /* The grid point of a corner lies exactly on it. */
            for (k = 0; k < b->nb; ++k)
                if (b->corner[b->vert[k]] != 0 &&
                    geomlib_vec3_length(geomlib_vec3_sub(m->vertices[b->vert[k]], q->vertices[v])) <=
                        1e-4f * geomlib_vec3_length(geomlib_vec3_sub(m->vertices[b->vert[k]],
                                                                     m->vertices[b->vert[geomlib_fq_rim_next(b, k)]])))
                    r->fixed[v] = 1;
        }
    }
    if (snap > 1 && rim_shift(r, q) != GEOMLIB_MESH_SUCCESS) {
        free(c);
        geomlib_fq_rim_free(r);
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    for (i = 0; snap && i < b->nb; ++i) {
        geomlib_vec3 x = m->vertices[b->vert[i]];
        size_t best = SIZE_MAX;
        double d = 0.25 * b->quad * b->quad;
        if (!b->bend[b->vert[i]]) continue;
        for (j = 0; j < q->vertex_count; ++j) {
            geomlib_vec3 w = geomlib_vec3_sub(q->vertices[j], x);
            double e = (double)geomlib_vec3_dot(w, w);
            if (r->at[j] == SIZE_MAX || b->loop[b->vert[r->at[j]]] != b->loop[b->vert[i]] || !(e < d)) continue;
            d = e;
            best = j;
        }
        if (best == SIZE_MAX || r->fixed[best]) continue;
        q->vertices[best] = x;
        r->at[best] = i;
        r->fixed[best] = 1;
    }
    free(c);
    return GEOMLIB_MESH_SUCCESS;
}

void geomlib_fq_rim_free(fq_rim *r)
{
    free(r->at); free(r->fixed);
    memset(r, 0, sizeof(*r));
}

/* The boundary edge after edge k on its loop. */
size_t geomlib_fq_rim_next(const fq_boundary *b, size_t k)
{
    size_t l = (size_t)b->loop[b->vert[k]];
    return k + 1 == b->start[l + 1] ? b->start[l] : k + 1;
}

/* Squared distance of x from boundary edge k, and the nearest point on it. */
double geomlib_fq_rim_segment(const fq_rim *r, size_t k, geomlib_vec3 x, geomlib_vec3 *out)
{
    geomlib_vec3 a = r->m->vertices[r->b->vert[k]];
    geomlib_vec3 d = geomlib_vec3_sub(r->m->vertices[r->b->vert[geomlib_fq_rim_next(r->b, k)]], a);
    float l = geomlib_vec3_dot(d, d), t = l > 0.0f ? geomlib_vec3_dot(geomlib_vec3_sub(x, a), d) / l : 0.0f;
    geomlib_vec3 w;
    t = qm_clampf(t, 0.0f, 1.0f);
    *out = geomlib_vec3_add(a, geomlib_vec3_mul(d, t));
    w = geomlib_vec3_sub(x, *out);
    return (double)geomlib_vec3_dot(w, w);
}

/* Move a boundary vertex to the nearest point of its arc, walking from where it was. */
void geomlib_fq_rim_project(fq_rim *r, size_t v, geomlib_vec3 *x)
{
    const fq_boundary *b = r->b;
    size_t k = r->at[v], guard, l = (size_t)b->loop[b->vert[k]];
    geomlib_vec3 p, best;
    double d = geomlib_fq_rim_segment(r, k, *x, &best), e;
    int back;
    for (back = 0; back < 2; ++back)
        for (guard = 0; guard < b->nb; ++guard) {
            size_t j = back ? (k == b->start[l] ? b->start[l + 1] - 1 : k - 1) : geomlib_fq_rim_next(b, k);
            /* Corners end the arc. */
            if (b->corner[b->vert[back ? k : j]] != 0) break;
            e = geomlib_fq_rim_segment(r, j, *x, &p);
            if (!(e < d)) break;
            d = e; k = j; best = p;
        }
    r->at[v] = k;
    *x = best;
}
