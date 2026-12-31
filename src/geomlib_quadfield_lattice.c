/*
 * geomlib - Field-aligned quadrangulation: integer maps.
 *
 * A closed surface cut to a disk along a graph through its cones maps to a
 * polygon. Each chain of the cut graph gives two sides of this polygon, d and
 * -R^k d, where k counts the quarter turns between the two copies of the chain.
 * The map is a quad grid when all d are integer, the polygon closes, and every
 * cone lies on a corner of it. Those d form a lattice of small dimension
 * (4 * genus - 4 + 2 * cones, or 4 for a torus without cones).
 *
 * For fixed d the harmonic map is linear in d. One factorization gives the maps
 * of a lattice basis, and with them the Dirichlet energy d^T M d of every
 * integer map. Its signed area d^T S d is the shoelace formula of the polygon,
 * and it is also the number of quads. The energy is at least twice the area,
 * with equality for a conformal map, so the top eigenspace of (S, M) holds the
 * most conformal maps: one map up to scale and rotation. The integer points near
 * this plane are the candidates, ranked by the excess of the energy, by the
 * number of quads against the requested one, and by the angle to the field.
 *
 * The boundary of an open surface adds sides without a partner. The part of a loop
 * between two corners lies on one grid line, so such a side has a whole length and a
 * fixed direction. Its points may slide along the line, and so may the ends of the
 * chains that meet it. This fixes the rotation of the map, so one direction is left
 * instead of a plane.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib_quad_internal.h"

#include "geomlib/geomlib_sparse.h"
#include "geomlib_sparse_chol.h"
#include "geomlib_mg.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(__GLIBC__)
#include <malloc.h>
#endif

/* Larger lattices only come from very noisy fields. */
#define FQ_LATTICE_MAX_DIM 400

/* Weight of the side lengths. From 0.1 on, some shapes get far from the wanted count. */
#define FQ_LATTICE_LONG_SIDE 1.5 /* quads; shorter sides keep a floor of one step */
#define FQ_LATTICE_UNEVEN 0.05

/* A short side with a bend inside it gets an interior grid vertex: a single quad
 * between the corners would cut the bend. */
#define FQ_LATTICE_BENT_WEIGHT 100.0
#define FQ_LATTICE_LOOP_WEIGHT 5.0

typedef struct fq_lattice_run {
    size_t first, count; /* boundary half-edges, first is an index into loop[] */
    size_t chain;        /* SIZE_MAX for an arc of the boundary */
    size_t arc;          /* its number among the arcs */
    int primary;         /* the first of the two runs of its chain */
} fq_lattice_run;

typedef struct fq_lattice_ctx {
    const geomlib_trimesh *cut;
    const uint32_t *orig;
    size_t V, T;
    size_t nrun, nchain, n, nvar;
    fq_lattice_run *runs;
    uint32_t *loop;       /* boundary vertices of the cut mesh, in order */
    size_t nloop;
    size_t *arun, *brun;  /* runs of each chain */
    int *ck;              /* quarter turns of each chain */
    size_t *pchain;       /* chain of each seam pair */
    uint8_t *pside;       /* 1 when side 1 of the pair is on the first run */
    const fq_boundary *bd; /* NULL for a closed surface */
    size_t narc;
    size_t *arcrun;       /* run of each arc */
    int *ak;              /* the arc runs along R^-ak of the x axis */
    int *side;            /* variables of the x and y side of each chain, or -1 */
    int *arcvar;          /* variable of the length of each arc, or -1 */
    int *dof;             /* unknown number of both parts of each vertex unknown, or -1 */
    size_t ndof;
    double even;          /* weight of the side lengths, or 0 */
    int slide;            /* a tube slides along x (0) or y (1); -1 otherwise */
    double *len;          /* nlen x n: lengths of arcs between corners and of loops */
    double *lenmin;
    uint8_t *lenloop;     /* whether the length is that of a whole loop */
    double *lengeo;       /* the same lengths on the surface, in quads */
    uint8_t *lenbent;     /* whether a short side has a visible bend inside it */
    size_t *loopmin;      /* fewest steps a loop needs to put a vertex at each of its bends */
    int floor_sides;      /* whether long sides need as many steps as they are long */
    int bend_search;      /* whether the search penalizes cutting such a bend */
    size_t nlen;
    double *walk;         /* 2 * n + 2 * nlen numbers of scratch space */
    int *var;             /* unknown of each cut vertex, or -1 if it is fixed */
    int *rot;             /* quarter turns of each cut vertex against its unknown */
    double *w;            /* half cotangent of each corner, 3 per triangle */
    int64_t *basis;       /* n vectors of nside side coordinates */
    size_t nside;         /* number of side variables */
    double *offs;         /* n maps of 2 * nloop boundary offsets */
    double *maps;         /* n maps of 2 * V coordinates */
    double *m, *s;        /* n x n forms: energy and signed area */
    double *period;       /* torus: n maps of 2 * nperiod translations */
    size_t nperiod;
} fq_lattice_ctx;

static void lattice_rot(int k, double x, double y, double *ox, double *oy)
{
    switch (k & 3) {
        case 0: *ox = x; *oy = y; break;
        case 1: *ox = -y; *oy = x; break;
        case 2: *ox = -x; *oy = -y; break;
        default: *ox = y; *oy = -x; break;
    }
}

/* Chains meet at the nodes of the cut graph, and arcs end at corners and chains. */
#define LATTICE_NODE(v) (cones[v] != 0 || (c->bd && c->bd->loop[v] >= 0 ? deg[v] != 0 : deg[v] != 2))

/* Walk the boundary of the cut disk and split it into runs between nodes. */
static int lattice_topology(fq_lattice_ctx *c, const fq_seam_pair *pairs, size_t np,
                            const int32_t *cones, size_t norig)
{
    size_t nb = c->bd ? c->bd->nb : 0, nh = 2 * np + nb, i, j, r, start = SIZE_MAX, nrun = 0;
    uint32_t *rim = NULL;
    uint32_t *next = NULL, *deg = NULL;
    size_t *half = NULL, *pchain;
    uint8_t *seen = NULL;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;

    next = (uint32_t *)malloc(c->V * sizeof(uint32_t));
    half = (size_t *)malloc(c->V * sizeof(size_t));
    deg = (uint32_t *)calloc(norig, sizeof(uint32_t));
    pchain = c->pchain = (size_t *)malloc((np + 1) * sizeof(size_t));
    c->pside = (uint8_t *)malloc(np + 1);
    rim = (uint32_t *)malloc((3 * c->T + 1) * sizeof(uint32_t));
    seen = (uint8_t *)calloc(norig, 1);
    c->loop = (uint32_t *)malloc(nh * sizeof(uint32_t));
    if (!next || !half || !deg || !pchain || !c->pside || !seen || !c->loop || !rim) goto done;
    rc = GEOMLIB_MESH_ERROR_INVALID;
    for (i = 0; i < c->V; ++i) half[i] = SIZE_MAX;
    for (i = 0; i < np; ++i) {
        const fq_seam_pair *p = &pairs[i];
        if (half[p->a0] != SIZE_MAX || half[p->b1] != SIZE_MAX || p->a0 == p->b1) goto done;
        half[p->a0] = 2 * i;
        next[p->a0] = p->b0;
        half[p->b1] = 2 * i + 1;
        next[p->b1] = p->a1;
        ++deg[p->orig_a];
        ++deg[p->orig_b];
        pchain[i] = SIZE_MAX;
    }
    if (nb) { /* the edges of the cut disk that are no seams */
        size_t found = 0;
        rc = geomlib_fq_half_edges(c->cut, rim);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
        rc = GEOMLIB_MESH_ERROR_INVALID;
        for (i = 0; i < 3 * c->T; ++i) {
            uint32_t a = c->cut->indices[i], b = c->cut->indices[i % 3 == 2 ? i - 2 : i + 1];
            if (rim[i] != UINT32_MAX || (half[a] != SIZE_MAX && next[a] == b)) continue;
            if (half[a] != SIZE_MAX || found == nb) goto done;
            half[a] = 2 * np + found++;
            next[a] = b;
            start = a;
        }
        if (found != nb) goto done;
    }
    {
        uint32_t v0 = np ? pairs[0].a0 : (uint32_t)start, v = v0;
        start = SIZE_MAX;
        for (i = 0; i < nh; ++i) {
            if (half[v] == SIZE_MAX || (i > 0 && v == v0)) goto done;
            c->loop[i] = v;
            v = next[v];
        }
        if (v != v0) goto done; /* more than one boundary loop */
    }
    c->nloop = nh;
    for (i = 0; i < nh; ++i) {
        uint32_t ov = c->orig[c->loop[i]];
        seen[ov] = 1;
        if (LATTICE_NODE(ov)) {
            if (start == SIZE_MAX) start = i;
            ++nrun;
        }
    }
    if (nrun < 2 || (!c->bd && (nrun & 1))) goto done;
    for (i = 0; i < norig; ++i)
        if (cones[i] != 0 && !seen[i]) goto done;
    if (start > 0) { /* begin at a node */
        uint32_t *t = (uint32_t *)malloc(nh * sizeof(uint32_t));
        if (!t) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        for (i = 0; i < nh; ++i) t[i] = c->loop[(i + start) % nh];
        free(c->loop);
        c->loop = t;
    }
    c->nrun = nrun;
    c->runs = (fq_lattice_run *)calloc(nrun, sizeof(fq_lattice_run));
    c->arun = (size_t *)malloc(nrun * sizeof(size_t));
    c->brun = (size_t *)malloc(nrun * sizeof(size_t));
    c->ck = (int *)malloc(nrun * sizeof(int));
    c->arcrun = (size_t *)malloc(nrun * sizeof(size_t));
    c->ak = (int *)malloc(nrun * sizeof(int));
    if (!c->runs || !c->arun || !c->brun || !c->ck || !c->arcrun || !c->ak) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (i = 0, r = 0; i < nh; i = j, ++r) {
        fq_lattice_run *run = &c->runs[r];
        size_t h = half[c->loop[i]];
        for (j = i + 1; j < nh; ++j) {
            uint32_t ov = c->orig[c->loop[j]];
            if (LATTICE_NODE(ov)) break;
        }
        run->first = i;
        run->count = j - i;
        if (h >= 2 * np) {
            run->chain = SIZE_MAX;
            run->arc = c->narc;
            run->primary = 1;
            c->arcrun[c->narc++] = r;
        } else if (pchain[h / 2] == SIZE_MAX) {
            size_t e, ch = c->nchain++;
            run->chain = ch;
            run->primary = 1;
            c->arun[ch] = r;
            c->brun[ch] = SIZE_MAX;
            for (e = i; e < j; ++e) {
                size_t he = half[c->loop[e]];
                if (pchain[he / 2] != SIZE_MAX) goto done;
                pchain[he / 2] = ch;
                c->pside[he / 2] = (uint8_t)(he & 1);
            }
        } else {
            size_t e, ch = pchain[h / 2];
            const fq_lattice_run *a = &c->runs[c->arun[ch]];
            if (c->brun[ch] != SIZE_MAX || a->count != run->count) goto done;
            run->chain = ch;
            c->brun[ch] = r;
            for (e = 0; e < run->count; ++e)
                if (half[c->loop[i + e]] / 2 != half[c->loop[a->first + a->count - 1 - e]] / 2)
                    goto done;
        }
    }
    if (c->nchain * 2 + c->narc != nrun) goto done;
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(next); free(half); free(deg); free(seen); free(rim);
    return rc;
}

/* First boundary vertex after run r. */
static uint32_t lattice_run_end(const fq_lattice_ctx *c, size_t r)
{
    const fq_lattice_run *run = &c->runs[r];
    return c->loop[(run->first + run->count) % c->nloop];
}

/* The run of a chain, or of an arc, which are numbered after the chains. */
#define LATTICE_RUN(ch) ((ch) < c->nchain ? c->arun[ch] : c->arcrun[(ch) - c->nchain])

/* Quarter turns across the chains, from the smallest connection that is flat but
 * for the cones (Crane et al., "Trivial Connections on Discrete Surfaces", 2010).
 * Crossing the edge a -> b turns by w (x_b - x_a) with L x = K - cones * pi / 2.
 * The turn between the two copies of a chain is then the same all along it. On a
 * sphere it is a multiple of 90 degrees. Otherwise it is free on one chain per
 * independent loop. Those are rounded, and the others follow, because the change
 * is conserved at every node. An arc counts as a chain whose other side is a straight
 * line along the x axis. */
static int lattice_turns(fq_lattice_ctx *c, const geomlib_trimesh *work, const int32_t *cones,
                         fq_seam_pair *pairs, size_t np, const double *potential)
{
    const double pi = 3.14159265358979323846;
    size_t T = c->T, nv = work->vertex_count, t, i, ch, qh = 0, qt = 0, ne = c->nchain + c->narc;
    double *w = (double *)calloc(3 * T, sizeof(double)), *b = (double *)malloc(2 * nv * sizeof(double));
    double *x = b ? b + nv : NULL, *th = (double *)calloc(T, sizeof(double));
    double *turn = (double *)calloc(ne, sizeof(double)), *delta = NULL;
    size_t *queue = (size_t *)malloc(T * sizeof(size_t)), *count = (size_t *)calloc(c->nchain, sizeof(size_t));
    uint8_t *seen = (uint8_t *)calloc(T, 1), *tree = (uint8_t *)calloc(ne, 1);
    int *hop = NULL, e, rc = GEOMLIB_MESH_ERROR_MEMORY, changed;
    double ref = 0.0;
    fq_map he;
    memset(&he, 0, sizeof(he));
    delta = (double *)calloc(nv, sizeof(double));
    hop = (int *)calloc(nv, sizeof(int));
    if (!w || !b || !th || !turn || !queue || !count || !seen || !tree || !delta || !hop ||
        geomlib_fq_map_init(&he, 3 * T + 1) != GEOMLIB_MESH_SUCCESS) goto done;

    geomlib_fq_connection_weights(work, w, b);
    for (i = 0; i < nv; ++i) {
        if (c->bd && c->bd->loop[i] >= 0) b[i] -= pi;
        b[i] -= 0.5 * pi * cones[i];
    }
    if (potential) {
        memcpy(x, potential, nv * sizeof(double));
        rc = GEOMLIB_MESH_ERROR_INVALID;
        for (i = 0; i < nv; ++i) if (!isfinite(x[i])) goto done;
    } else {
        double *wi = (double *)malloc(3 * T * sizeof(double));
        int src;
        if (!wi) goto done;
        for (t = 0; t < T; ++t)
            for (e = 0; e < 3; ++e) wi[(size_t)e * T + t] = w[3 * t + (size_t)e];
        src = geomlib_fq_vs_solve_direct(work, wi, wi + T, wi + 2 * T, b, x);
        free(wi);
        rc = src == GEOMLIB_SPARSE_SUCCESS ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_INVALID;
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }
    rc = GEOMLIB_MESH_ERROR_MEMORY;
    for (t = 0; t < T; ++t)
        for (e = 0; e < 3; ++e) {
            const uint32_t *f = &c->cut->indices[3 * t];
            size_t s = geomlib_fq_map_slot(&he, ((uint64_t)f[e] << 32) | f[(e + 1) % 3], NULL);
            if (s == SIZE_MAX) goto done;
            he.val[s] = (uint32_t)(3 * t + (size_t)e);
        }
    rc = GEOMLIB_MESH_ERROR_INVALID;
    /* th[t] turns the frame of triangle t into the plane of the cut disk. */
    queue[qt++] = 0;
    seen[0] = 1;
    while (qh < qt) {
        t = queue[qh++];
        for (e = 0; e < 3; ++e) {
            const uint32_t *f = &c->cut->indices[3 * t];
            uint32_t va = f[e], vb = f[(e + 1) % 3];
            size_t s = geomlib_fq_map_find(&he, ((uint64_t)vb << 32) | va), t2;
            int e2;
            double we;
            if (s == SIZE_MAX) continue;
            t2 = he.val[s] / 3;
            e2 = (int)(he.val[s] % 3);
            if (seen[t2]) continue;
            we = w[3 * t + (size_t)((e + 2) % 3)] + w[3 * t2 + (size_t)((e2 + 2) % 3)];
            th[t2] = th[t] + geomlib_fq_edge_angle(c->cut, t, e, (e + 1) % 3) -
                     geomlib_fq_edge_angle(c->cut, t2, (e2 + 1) % 3, e2) +
                     we * (x[c->orig[vb]] - x[c->orig[va]]);
            seen[t2] = 1;
            queue[qt++] = t2;
        }
    }
    if (qt != T) goto done;
    for (i = 0; i < np; ++i) {
        const fq_seam_pair *p = &pairs[i];
        size_t s0 = geomlib_fq_map_find(&he, ((uint64_t)p->a0 << 32) | p->b0);
        size_t s1 = geomlib_fq_map_find(&he, ((uint64_t)p->b1 << 32) | p->a1), t0, t1;
        double k;
        int g0, g1;
        if (s0 == SIZE_MAX || s1 == SIZE_MAX) goto done;
        t0 = he.val[s0] / 3; g0 = (int)(he.val[s0] % 3);
        t1 = he.val[s1] / 3; g1 = (int)(he.val[s1] % 3);
        k = th[t1] + geomlib_fq_edge_angle(c->cut, t1, (g1 + 1) % 3, g1) - th[t0] -
            geomlib_fq_edge_angle(c->cut, t0, g0, (g0 + 1) % 3) -
            (w[3 * t0 + (size_t)((g0 + 2) % 3)] + w[3 * t1 + (size_t)((g1 + 2) % 3)]) *
                (x[p->orig_b] - x[p->orig_a]);
        k /= 0.5 * pi;
        if (c->pside[i]) k = -k;
        ch = c->pchain[i];
        if (count[ch] == 0) turn[ch] = k;
        else turn[ch] += remainder(k - turn[ch], 4.0) / (double)(count[ch] + 1);
        ++count[ch];
    }
    for (i = 0; i < c->narc; ++i) {
        const fq_lattice_run *run = &c->runs[c->arcrun[i]];
        size_t k;
        for (k = 0; k < run->count; ++k) {
            uint32_t va = c->loop[run->first + k], vb = c->loop[(run->first + k + 1) % c->nloop];
            size_t h = geomlib_fq_map_find(&he, ((uint64_t)va << 32) | vb);
            double phi;
            if (h == SIZE_MAX) goto done;
            t = he.val[h] / 3;
            e = (int)(he.val[h] % 3);
            phi = th[t] + geomlib_fq_edge_angle(c->cut, t, e, (e + 1) % 3) +
                  w[3 * t + (size_t)((e + 2) % 3)] * (x[c->orig[vb]] - x[c->orig[va]]);
            if (i == 0 && k == 0) ref = phi;
            phi = (ref - phi) / (0.5 * pi);
            if (k == 0) turn[c->nchain + i] = phi;
            else turn[c->nchain + i] += remainder(phi - turn[c->nchain + i], 4.0) / (double)(k + 1);
        }
    }
    /* Spanning tree of the nodes; hop is the order in which it reaches them. */
    hop[c->orig[c->loop[0]]] = 1;
    {
        int order = 1;
        do {
            changed = 0;
            for (ch = 0; ch < ne; ++ch) {
                uint32_t p = c->orig[c->loop[c->runs[LATTICE_RUN(ch)].first]];
                uint32_t q = c->orig[lattice_run_end(c, LATTICE_RUN(ch))];
                if (!hop[p] == !hop[q]) continue;
                if (hop[p]) hop[q] = ++order; else hop[p] = ++order;
                tree[ch] = 1;
                changed = 1;
            }
        } while (changed);
        for (ch = 0; ch < ne; ++ch) {
            uint32_t p = c->orig[c->loop[c->runs[LATTICE_RUN(ch)].first]];
            uint32_t q = c->orig[lattice_run_end(c, LATTICE_RUN(ch))];
            double d;
            if (tree[ch]) continue;
            d = floor(turn[ch] + 0.5) - turn[ch];
            turn[ch] += d;
            delta[p] -= d;
            delta[q] += d;
        }
        for (; order > 1; --order) /* leaves first */
            for (ch = 0; ch < ne; ++ch) {
                uint32_t p = c->orig[c->loop[c->runs[LATTICE_RUN(ch)].first]];
                uint32_t q = c->orig[lattice_run_end(c, LATTICE_RUN(ch))];
                double d;
                if (!tree[ch] || (hop[p] > hop[q] ? hop[p] : hop[q]) != order) continue;
                /* flow out of the leaf cancels what the other chains bring in */
                d = hop[p] == order ? delta[p] : -delta[q];
                turn[ch] += d;
                delta[p] -= d;
                delta[q] += d;
            }
    }
    for (ch = 0; ch < ne; ++ch) {
        double k = floor(turn[ch] + 0.5);
        if (getenv("FQ_DEBUG") && fabs(k - turn[ch]) > 0.01)
            fprintf(stderr, "fq: lattice chain %zu turn %.3f\n", ch, turn[ch]);
        if (fabs(k - turn[ch]) > 0.1) goto done;
        *(ch < c->nchain ? &c->ck[ch] : &c->ak[ch - c->nchain]) = (int)(((long)k % 4 + 4) % 4);
    }
    for (i = 0; i < np; ++i) {
        int k = c->ck[c->pchain[i]];
        pairs[i].k = c->pside[i] ? (4 - k) & 3 : k;
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    geomlib_fq_map_free(&he);
    free(w); free(b); free(th); free(turn); free(queue); free(count);
    free(seen); free(tree); free(delta); free(hop);
    return rc;
}

/* Turns of the copies of every cut vertex: chain interiors directly, nodes by going
 * around. A node on the boundary has a first and a last copy, at its two arcs. */
static int lattice_copies(fq_lattice_ctx *c, const int32_t *cones)
{
    uint8_t *seen = (uint8_t *)calloc(c->V, 1);
    size_t i, ch;
    int rc = GEOMLIB_MESH_ERROR_INVALID;
    if (!seen) return GEOMLIB_MESH_ERROR_MEMORY;
    for (ch = 0; ch < c->nchain; ++ch) {
        const fq_lattice_run *b = &c->runs[c->brun[ch]];
        for (i = 1; i < b->count; ++i) c->rot[c->loop[b->first + i]] = c->ck[ch];
    }
    for (i = 0; i < c->nrun; ++i) {
        uint32_t v0 = c->loop[c->runs[i].first], v = v0;
        size_t r = i, guard;
        int rim = c->bd && c->bd->loop[c->orig[v0]] >= 0;
        if (seen[v0] || (rim && c->runs[(i + c->nrun - 1) % c->nrun].chain != SIZE_MAX)) continue;
        c->rot[v0] = 0;
        seen[v0] = 1;
        for (guard = 0; guard <= c->nrun; ++guard) {
            /* Cross the chain of the run that starts at v. */
            const fq_lattice_run *run = &c->runs[r];
            size_t mate;
            int turn;
            if (run->chain == SIZE_MAX) {
                if (!rim) goto done;
                break;
            }
            mate = run->primary ? c->brun[run->chain] : c->arun[run->chain];
            turn = c->rot[v] + (run->primary ? c->ck[run->chain] : 4 - c->ck[run->chain]);
            v = lattice_run_end(c, mate);
            r = (mate + 1) % c->nrun;
            turn &= 3;
            if (v == v0) {
                if (rim || (cones[c->orig[v0]] == 0 && turn != 0)) goto done;
                break;
            }
            if (seen[v]) goto done;
            c->rot[v] = turn;
            seen[v] = 1;
        }
        if (guard > c->nrun) goto done;
    }
    for (i = 0; i < c->nrun; ++i) if (!seen[c->loop[c->runs[i].first]]) goto done;
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(seen);
    return rc;
}

/* Give every cut vertex its unknown, and pick the free sides. A regular node may lie
 * anywhere, so one chain that ties it to a cone (or to the first node when there is
 * none) can have length zero. A node on the boundary may only slide along its line,
 * so this holds for one arc, or for one of the two sides of a chain. */
static int lattice_unknowns(fq_lattice_ctx *c, const int32_t *cones, size_t norig)
{
    int *ovar = NULL, *axis = NULL; /* axis: the free part of a boundary unknown */
    uint8_t *reached = NULL;
    size_t i, ch, changed;
    int rc = GEOMLIB_MESH_ERROR_MEMORY, have_cone = 0, e;
    uint32_t root;

    ovar = (int *)malloc(norig * sizeof(int));
    axis = (int *)malloc(norig * sizeof(int));
    reached = (uint8_t *)calloc(norig, 1);
    c->var = (int *)malloc(c->V * sizeof(int));
    c->rot = (int *)calloc(c->V, sizeof(int));
    c->side = (int *)malloc((2 * c->nchain + 1) * sizeof(int));
    c->arcvar = (int *)malloc((c->narc + 1) * sizeof(int));
    if (!ovar || !axis || !reached || !c->var || !c->rot || !c->side || !c->arcvar) goto done;
    rc = lattice_copies(c, cones);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;

    for (i = 0; i < norig; ++i) axis[i] = -1;
    for (i = 0; i < c->narc; ++i) {
        const fq_lattice_run *run = &c->runs[c->arcrun[i]];
        size_t k;
        /* The first copy of a node ends an arc; all others have a single copy. */
        for (k = 1; k <= run->count; ++k)
            axis[c->orig[c->loop[(run->first + k) % c->nloop]]] = c->ak[i] & 1;
    }
    root = c->orig[c->loop[c->narc ? c->runs[c->arcrun[0]].first : 0]];
    for (i = 0; i < norig; ++i)
        if (cones[i] != 0) { have_cone = 1; reached[i] = 1; }
    if (!have_cone) reached[root] = 1;
    if (!have_cone && c->narc) {
        c->slide = axis[root];
        for (ch = 0; ch < c->nchain; ++ch) if (c->ck[ch]) c->slide = -1;
    }
    for (ch = 0; ch < 2 * c->nchain; ++ch) c->side[ch] = -2;
    for (ch = 0; ch < c->narc; ++ch) c->arcvar[ch] = -2;
    do {
        changed = 0;
        for (ch = 0; ch < c->nchain + c->narc; ++ch) {
            uint32_t v = c->loop[c->runs[LATTICE_RUN(ch)].first], w = lattice_run_end(c, LATTICE_RUN(ch));
            uint32_t a = c->orig[v], b = c->orig[w];
            if (reached[a] == reached[b]) continue;
            if (ch >= c->nchain) c->arcvar[ch - c->nchain] = -1;
            else {
                uint32_t n = reached[a] ? b : a;
                if (axis[n] < 0) c->side[2 * ch] = c->side[2 * ch + 1] = -1;
                else c->side[2 * ch + (size_t)((axis[n] + c->rot[reached[a] ? w : v]) & 1)] = -1;
            }
            reached[a] = reached[b] = 1;
            changed = 1;
        }
    } while (changed);
    c->nside = 0;
    for (ch = 0; ch < 2 * c->nchain; ++ch) if (c->side[ch] == -2) c->side[ch] = (int)c->nside++;
    for (ch = 0; ch < c->narc; ++ch) if (c->arcvar[ch] == -2) c->arcvar[ch] = (int)c->nside++;

    for (i = 0; i < norig; ++i) ovar[i] = -2;
    c->nvar = 0;
    for (i = 0; i < c->V; ++i) {
        uint32_t ov = c->orig[i];
        if (ovar[ov] == -2)
            ovar[ov] = (cones[ov] != 0 || (!have_cone && ov == root)) ? -1 : (int)c->nvar++;
        c->var[i] = ovar[ov];
    }
    c->dof = (int *)malloc((2 * c->nvar + 1) * sizeof(int));
    if (!c->dof) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (i = 0; i < 2 * c->nvar; ++i) c->dof[i] = 0;
    for (i = 0; i < norig; ++i)
        if (ovar[i] >= 0 && axis[i] >= 0) c->dof[2 * (size_t)ovar[i] + (size_t)(1 - axis[i])] = -1;
    c->ndof = 0;
    for (i = 0; i < c->nvar; ++i)
        for (e = 0; e < 2; ++e)
            if (c->dof[2 * i + (size_t)e] == 0) c->dof[2 * i + (size_t)e] = (int)c->ndof++;
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(ovar); free(axis); free(reached);
    return rc;
}

/* Integer basis of all sides that close the polygon: the kernel of the 2-row
 * matrix of the blocks I - R^k, by column operations. */
static int lattice_basis(fq_lattice_ctx *c)
{
    size_t n = c->nside, i, j, ch, first = 0;
    int64_t *row = NULL, *u = NULL;
    int rc = GEOMLIB_MESH_ERROR_MEMORY, r;
    if (n == 0) return GEOMLIB_MESH_ERROR_INVALID;
    if (n > FQ_LATTICE_MAX_DIM + 2) return GEOMLIB_MESH_ERROR_INVALID;
    row = (int64_t *)calloc(2 * n, sizeof(int64_t));
    u = (int64_t *)calloc(n * n, sizeof(int64_t)); /* u[i * n + ..] is vector i */
    if (!row || !u) goto done;
    for (i = 0; i < n; ++i) u[i * n + i] = 1;
    for (ch = 0; ch < c->nchain; ++ch) {
        int e;
        for (e = 0; e < 2; ++e) {
            double x, y;
            int a = c->side[2 * ch + (size_t)e];
            if (a < 0) continue;
            lattice_rot(c->ck[ch], e == 0, e == 1, &x, &y);
            row[(size_t)a] = (e == 0) - (int64_t)x;
            row[n + (size_t)a] = (e == 1) - (int64_t)y;
        }
    }
    for (ch = 0; ch < c->narc; ++ch) {
        double x, y;
        if (c->arcvar[ch] < 0) continue;
        lattice_rot(4 - c->ak[ch], 1.0, 0.0, &x, &y);
        row[(size_t)c->arcvar[ch]] = (int64_t)x;
        row[n + (size_t)c->arcvar[ch]] = (int64_t)y;
    }
    for (r = 0; r < 2; ++r) {
        int64_t *w = row + (size_t)r * n;
        for (;;) {
            size_t best = n;
            int more = 0;
            for (i = first; i < n; ++i)
                if (w[i] != 0 && (best == n || llabs(w[i]) < llabs(w[best]))) best = i;
            if (best == n) break;
            for (i = first; i < n; ++i) {
                int64_t q;
                if (i == best || w[i] == 0) continue;
                q = w[i] / w[best];
                row[i] -= q * row[best];
                row[n + i] -= q * row[n + best];
                for (j = 0; j < n; ++j) u[i * n + j] -= q * u[best * n + j];
                if (w[i] != 0) more = 1;
            }
            if (!more) { /* one column left: move it out of the kernel part */
                for (j = 0; j < n; ++j) {
                    int64_t t = u[first * n + j];
                    u[first * n + j] = u[best * n + j];
                    u[best * n + j] = t;
                }
                for (j = 0; j < 2; ++j) {
                    int64_t t = row[j * n + first];
                    row[j * n + first] = row[j * n + best];
                    row[j * n + best] = t;
                }
                ++first;
                break;
            }
        }
    }
    c->n = n - first;
    rc = GEOMLIB_MESH_ERROR_INVALID;
    if (c->n < (c->bd ? 1u : 2u)) goto done;
    c->basis = (int64_t *)malloc(c->n * n * sizeof(int64_t));
    if (!c->basis) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    memcpy(c->basis, u + first * n, c->n * n * sizeof(int64_t));
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(row); free(u);
    return rc;
}

/* Boundary offsets of one basis vector: a cut vertex lies at R^rot y + offset,
 * where y is its unknown. The nodes of the polygon keep y = 0. */
static void lattice_offsets(const fq_lattice_ctx *c, const int64_t *side, double *off)
{
    double x = 0.0, y = 0.0;
    size_t r, i, ch;
    memset(off, 0, 2 * c->nloop * sizeof(double));
    for (r = 0; r < c->nrun; ++r) {
        const fq_lattice_run *run = &c->runs[r];
        double dx = 0.0, dy = 0.0;
        off[2 * run->first] = x;
        off[2 * run->first + 1] = y;
        if (run->chain == SIZE_MAX) {
            int a = c->arcvar[run->arc];
            if (a >= 0) lattice_rot(4 - c->ak[run->arc], (double)side[a], 0.0, &dx, &dy);
            for (i = 1; i < run->count; ++i) {
                off[2 * (run->first + i)] = x;
                off[2 * (run->first + i) + 1] = y;
            }
        } else {
            int a = c->side[2 * run->chain], b = c->side[2 * run->chain + 1];
            if (a >= 0) dx = (double)side[a];
            if (b >= 0) dy = (double)side[b];
        }
        if (!run->primary) {
            lattice_rot(c->ck[run->chain] + 2, dx, dy, &dx, &dy);
        }
        x += dx;
        y += dy;
    }
    for (ch = 0; ch < c->nchain; ++ch) {
        const fq_lattice_run *a = &c->runs[c->arun[ch]], *b = &c->runs[c->brun[ch]];
        size_t end = (b->first + b->count) % c->nloop;
        double rx, ry, tx, ty;
        lattice_rot(c->ck[ch], off[2 * a->first], off[2 * a->first + 1], &rx, &ry);
        tx = off[2 * end] - rx;
        ty = off[2 * end + 1] - ry;
        for (i = 1; i < b->count; ++i) {
            off[2 * (b->first + i)] = tx;
            off[2 * (b->first + i) + 1] = ty;
        }
    }
}

static int lattice_weights(fq_lattice_ctx *c)
{
    size_t t;
    int e;
    c->w = (double *)calloc(3 * c->T, sizeof(double));
    if (!c->w) return GEOMLIB_MESH_ERROR_MEMORY;
    for (t = 0; t < c->T; ++t) {
        const uint32_t *f = &c->cut->indices[3 * t];
        for (e = 0; e < 3; ++e) {
            geomlib_vec3 o = c->cut->vertices[f[e]];
            geomlib_vec3 a = geomlib_vec3_sub(c->cut->vertices[f[(e + 1) % 3]], o);
            geomlib_vec3 b = geomlib_vec3_sub(c->cut->vertices[f[(e + 2) % 3]], o);
            double cr = (double)geomlib_vec3_length(geomlib_vec3_cross(a, b));
            double dt = (double)geomlib_vec3_dot(a, b);
            /* A needle triangle must not dominate the whole system. */
            if (cr > 1e-30) c->w[3 * t + (size_t)e] = 0.5 * fmax(-1e4, fmin(1e4, dt / cr));
        }
    }
    return GEOMLIB_MESH_SUCCESS;
}

/* Harmonic map of every basis vector, and the two quadratic forms. */
static int lattice_harmonic(fq_lattice_ctx *c)
{
    size_t N = c->ndof, nnz = 0, t, i, j, v, nl = 0;
    uint32_t *rows = NULL, *cols = NULL, *lpos = NULL;
    double *vals = NULL, *rhs = NULL;
    size_t *ledge = NULL; /* corners whose opposite edge touches the cut */
    geomlib_spmat A;
    geomlib_chol chol;
    geomlib_mg *mg = NULL;
    double *imag = NULL;
    int e, have_f = 0, rc = GEOMLIB_MESH_ERROR_MEMORY;

    memset(&A, 0, sizeof(A));
    /* Accumulate diagonal contributions in encounter order. A quarter
     * turn has only two nonzeros, so an edge and its transpose add at
     * most four off-diagonal entries per triangle corner. */
    if (N > SIZE_MAX / sizeof(double) || c->T > (SIZE_MAX / sizeof(double) - N) / 12)
        goto done;
    /* With no axis constraints every variable has both coordinates.
     * A quarter turn then needs just one signed real or imaginary term. */
    int packed = c->nvar >= GEOMLIB_CHOL_LARGE_COMPLEX && N == 2 * c->nvar;
    size_t dim = packed ? N / 2 : N;
    size_t cap = dim + 12 * c->T;
    if (packed) {
        if (!geomlib_fq_pattern(c->cut, dim, c->var, &A)) goto done;
        imag = calloc(A.nnz, sizeof(double));
        if (!imag) goto done;
    } else {
        rows = (uint32_t *)malloc(cap * sizeof(uint32_t));
        cols = (uint32_t *)malloc(cap * sizeof(uint32_t));
        vals = (double *)malloc(cap * sizeof(double));
        if (!rows || !cols || !vals) goto done;
    }
    rhs = (double *)malloc((N ? N : 1) * sizeof(double));
    ledge = (size_t *)malloc(3 * c->T * sizeof(size_t));
    lpos = (uint32_t *)malloc(c->V * sizeof(uint32_t));
    c->offs = (double *)malloc(c->n * 2 * c->nloop * sizeof(double));
    c->maps = (double *)calloc(c->n * 2 * c->V, sizeof(double));
    c->m = (double *)calloc(c->n * c->n, sizeof(double));
    c->s = (double *)calloc(c->n * c->n, sizeof(double));
    if (!rhs || !ledge || !lpos || !c->offs || !c->maps || !c->m || !c->s)
        goto done;
    for (nnz = 0; !packed && nnz < dim; ++nnz) {
        rows[nnz] = (uint32_t)nnz;
        cols[nnz] = (uint32_t)nnz;
        vals[nnz] = 0.0;
    }
    for (v = 0; v < c->V; ++v) lpos[v] = UINT32_MAX;
    for (i = 0; i < c->nloop; ++i) lpos[c->loop[i]] = (uint32_t)i;
    for (t = 0; t < c->T; ++t) {
        const uint32_t *f = &c->cut->indices[3 * t];
        for (e = 0; e < 3; ++e) {
            uint32_t p = f[(e + 1) % 3], q = f[(e + 2) % 3];
            int a = c->var[p], b = c->var[q];
            double w = c->w[3 * t + (size_t)e];
            if (lpos[p] != UINT32_MAX || lpos[q] != UINT32_MAX) ledge[nl++] = 3 * t + (size_t)e;
            if (packed) {
                if (a >= 0) A.values[geomlib_fq_slot(&A, a, a)] += w;
                if (b >= 0) A.values[geomlib_fq_slot(&A, b, b)] += w;
                if (a >= 0 && b >= 0) {
                    double x, y;
                    lattice_rot(c->rot[q] - c->rot[p] + 4, 1.0, 0.0, &x, &y);
                    uint32_t odd = y != 0.0;
                    double g = -w * (odd ? y : x);
                    double *values = odd ? imag : A.values;
                    values[geomlib_fq_slot(&A, a, b)] += g;
                    values[geomlib_fq_slot(&A, b, a)] += odd ? -g : g;
                }
                continue;
            }
            for (i = 0; i < 2; ++i) {
                int da = a >= 0 ? c->dof[2 * (size_t)a + i] : -1, db = b >= 0 ? c->dof[2 * (size_t)b + i] : -1;
                if (da >= 0) vals[da] += w;
                if (db >= 0) vals[db] += w;
            }
            if (a >= 0 && b >= 0) {
                /* -w * R^(rot q - rot p) in block (a, b), its transpose in (b, a) */
                for (j = 0; j < 2; ++j) {
                    double x, y;
                    lattice_rot(c->rot[q] - c->rot[p] + 4, j == 0, j == 1, &x, &y);
                    for (i = 0; i < 2; ++i) {
                        double g = i == 0 ? x : y;
                        int ra = c->dof[2 * (size_t)a + i], rb = c->dof[2 * (size_t)b + j];
                        if (g == 0.0 || ra < 0 || rb < 0) continue;
                        if (ra == rb) {
                            vals[ra] -= w * g;
                            vals[ra] -= w * g;
                            continue;
                        }
                        rows[nnz] = (uint32_t)ra; cols[nnz] = (uint32_t)rb; vals[nnz++] = -w * g;
                        rows[nnz] = (uint32_t)rb; cols[nnz] = (uint32_t)ra; vals[nnz++] = -w * g;
                    }
                }
            }
        }
    }
    /* After assembly only cut-adjacent weights enter the basis solves
     * and energy forms. ledge is strictly increasing, so compact in place. */
    if (nl) {
        for (i = 0; i < nl; ++i) c->w[i] = c->w[ledge[i]];
        double *weights = realloc(c->w, nl * sizeof(double));
        if (weights) c->w = weights;
        size_t *edges = realloc(ledge, nl * sizeof(size_t));
        if (edges) ledge = edges;
    } else {
        free(c->w); c->w = NULL;
        free(ledge); ledge = NULL;
    }
    if (N) {
        if (!packed && geomlib_spmat_from_triplets(rows, cols, vals, nnz, dim, N, &A) != GEOMLIB_SPARSE_SUCCESS)
            goto done;
        free(rows); free(cols); free(vals);
        rows = cols = NULL; vals = NULL;
#if defined(__GLIBC__)
        if (packed) malloc_trim(0);
#endif
        if (packed && geomlib_mg_enabled()) mg = geomlib_mg_take(&A, &imag);
        int status = mg ? GEOMLIB_SPARSE_SUCCESS :
                     packed ? geomlib_chol_factor_hermitian_take(&A, &imag, 0, &chol) :
                              geomlib_chol_factor(&A, &chol);
        free(imag); imag = NULL;
        geomlib_spmat_free(&A);
#if defined(__GLIBC__)
        if (packed) malloc_trim(0);
#endif
        if (status != GEOMLIB_SPARSE_SUCCESS) {
            rc = GEOMLIB_MESH_ERROR_INVALID;
            goto done;
        }
        have_f = !mg;
    }
    for (j = 0; j < c->n; ++j) {
        double *off = c->offs + j * 2 * c->nloop, *x = c->maps + j * 2 * c->V;
        lattice_offsets(c, c->basis + j * c->nside, off);
        if (N) {
            memset(rhs, 0, N * sizeof(double));
            for (i = 0; i < nl; ++i) {
                const uint32_t *f = &c->cut->indices[3 * (ledge[i] / 3)];
                uint32_t p = f[(ledge[i] + 1) % 3], q = f[(ledge[i] + 2) % 3];
                double w = c->w[i], dx = 0.0, dy = 0.0, rx, ry;
                if (lpos[p] != UINT32_MAX) { dx += off[2 * lpos[p]]; dy += off[2 * lpos[p] + 1]; }
                if (lpos[q] != UINT32_MAX) { dx -= off[2 * lpos[q]]; dy -= off[2 * lpos[q] + 1]; }
                if (dx == 0.0 && dy == 0.0) continue;
                if (c->var[p] >= 0) {
                    lattice_rot(4 - c->rot[p], dx, dy, &rx, &ry);
                    if (c->dof[2 * c->var[p]] >= 0) rhs[c->dof[2 * c->var[p]]] -= w * rx;
                    if (c->dof[2 * c->var[p] + 1] >= 0) rhs[c->dof[2 * c->var[p] + 1]] -= w * ry;
                }
                if (c->var[q] >= 0) {
                    lattice_rot(4 - c->rot[q], dx, dy, &rx, &ry);
                    if (c->dof[2 * c->var[q]] >= 0) rhs[c->dof[2 * c->var[q]]] += w * rx;
                    if (c->dof[2 * c->var[q] + 1] >= 0) rhs[c->dof[2 * c->var[q] + 1]] += w * ry;
                }
            }
            if (mg) {
                if (geomlib_mg_solve(mg, rhs, rhs, 1e-11, 384) != GEOMLIB_SPARSE_SUCCESS) {
                    if (geomlib_mg_recover(&mg, &chol, rhs) != GEOMLIB_SPARSE_SUCCESS) {
                        rc = GEOMLIB_MESH_ERROR_INVALID;
                        goto done;
                    }
                    have_f = 1;
                }
            } else geomlib_chol_solve(&chol, rhs, rhs);
        }
        for (v = 0; v < c->V; ++v) {
            if (c->var[v] >= 0) {
                int dx = c->dof[2 * c->var[v]], dy = c->dof[2 * c->var[v] + 1];
                lattice_rot(c->rot[v], dx >= 0 ? rhs[dx] : 0.0, dy >= 0 ? rhs[dy] : 0.0, &x[2 * v], &x[2 * v + 1]);
            }
            if (lpos[v] != UINT32_MAX) {
                x[2 * v] += off[2 * lpos[v]];
                x[2 * v + 1] += off[2 * lpos[v] + 1];
            }
        }
    }
    /* A harmonic map is orthogonal to everything but the offsets. */
    for (i = 0; i < c->n; ++i) {
        const double *x = c->maps + i * 2 * c->V;
        for (t = 0; t < nl; ++t) {
            const uint32_t *f = &c->cut->indices[3 * (ledge[t] / 3)];
            uint32_t p = f[(ledge[t] + 1) % 3], q = f[(ledge[t] + 2) % 3];
            double w = c->w[t];
            double gx = w * (x[2 * p] - x[2 * q]), gy = w * (x[2 * p + 1] - x[2 * q + 1]);
            size_t lp = lpos[p], lq = lpos[q];
            for (j = 0; j < c->n; ++j) {
                const double *off = c->offs + j * 2 * c->nloop;
                double dx = 0.0, dy = 0.0;
                if (lp != UINT32_MAX) { dx += off[2 * lp]; dy += off[2 * lp + 1]; }
                if (lq != UINT32_MAX) { dx -= off[2 * lq]; dy -= off[2 * lq + 1]; }
                c->m[i * c->n + j] += gx * dx + gy * dy;
            }
        }
        for (j = 0; j < c->n; ++j) {
            const double *a = c->offs + i * 2 * c->nloop, *b = c->offs + j * 2 * c->nloop;
            double sum = 0.0;
            size_t r;
            for (r = 0; r < c->nrun; ++r) {
                size_t p = c->runs[r].first, q = c->runs[(r + 1) % c->nrun].first;
                sum += a[2 * p] * b[2 * q + 1] - a[2 * p + 1] * b[2 * q];
                sum += b[2 * p] * a[2 * q + 1] - b[2 * p + 1] * a[2 * q];
            }
            c->s[i * c->n + j] = 0.25 * sum;
        }
    }
    for (i = 0; i < c->n; ++i)
        for (j = 0; j < i; ++j) {
            double a = 0.5 * (c->m[i * c->n + j] + c->m[j * c->n + i]);
            c->m[i * c->n + j] = c->m[j * c->n + i] = a;
        }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    free(imag);
    geomlib_spmat_free(&A);
    geomlib_mg_free(mg);
    if (have_f) geomlib_chol_free(&chol);
    free(rows); free(cols); free(vals); free(rhs); free(ledge); free(lpos);
    return rc;
}

/* Replace basis vector i by itself minus q times vector j. */
static void lattice_reduce_pair(fq_lattice_ctx *c, size_t i, size_t j, double q)
{
    size_t n = c->n, k;
    for (k = 0; k < c->nside; ++k) c->basis[i * c->nside + k] -= (int64_t)q * c->basis[j * c->nside + k];
    for (k = 0; k < 2 * c->nloop; ++k) c->offs[i * 2 * c->nloop + k] -= q * c->offs[j * 2 * c->nloop + k];
    for (k = 0; k < 2 * c->V; ++k) c->maps[i * 2 * c->V + k] -= q * c->maps[j * 2 * c->V + k];
    for (k = 0; k < n; ++k) {
        c->m[i * n + k] -= q * c->m[j * n + k];
        c->s[i * n + k] -= q * c->s[j * n + k];
    }
    for (k = 0; k < n; ++k) {
        c->m[k * n + i] -= q * c->m[k * n + j];
        c->s[k * n + i] -= q * c->s[k * n + j];
    }
}

/* Shorten the basis in the energy norm, so that rounding coordinates one by one
 * finds near lattice points. */
static void lattice_reduce(fq_lattice_ctx *c)
{
    size_t n = c->n, i, j;
    int sweep, changed = 1;
    for (sweep = 0; sweep < 60 && changed; ++sweep) {
        changed = 0;
        for (i = 0; i < n; ++i)
            for (j = 0; j < n; ++j) {
                double q;
                if (i == j || !(c->m[j * n + j] > 0.0)) continue;
                q = floor(c->m[i * n + j] / c->m[j * n + j] + 0.5);
                /* Only steps that shorten by more than rounding noise. */
                if (q == 0.0 || !(q * (2.0 * c->m[i * n + j] - q * c->m[j * n + j]) >
                                  1e-9 * c->m[i * n + i])) continue;
                lattice_reduce_pair(c, i, j, q);
                changed = 1;
            }
    }
}

/* Lower Cholesky factor of a dense symmetric matrix. */
static int lattice_chol(const double *a, size_t n, double *l)
{
    size_t i, j, k;
    memset(l, 0, n * n * sizeof(double));
    for (i = 0; i < n; ++i)
        for (j = 0; j <= i; ++j) {
            double s = a[i * n + j];
            for (k = 0; k < j; ++k) s -= l[i * n + k] * l[j * n + k];
            if (i == j) {
                if (!(s > 1e-13 * a[i * n + i])) return 0;
                l[i * n + i] = sqrt(s);
            } else l[i * n + j] = s / l[j * n + j];
        }
    return 1;
}

/* Two vectors that span the most conformal plane, scaled to area 1. Returns the
 * ratio of twice the area to the energy (1 for a conformal map), or 0. With a boundary
 * only e1 counts, the most conformal map. */
static double lattice_plane(const fq_lattice_ctx *c, const double *l, double *e1, double *e2)
{
    size_t n = c->n, i, j, k;
    double *b = (double *)malloc(n * n * sizeof(double));
    double *q = (double *)calloc(n * n, sizeof(double));
    double top[2] = {-1e300, -1e300}, ratio;
    size_t at[2] = {0, 0};
    int sweep, g;
    if (!b || !q) { free(b); free(q); return 0.0; }
    /* b = L^-1 S L^-T */
    memcpy(b, c->s, n * n * sizeof(double));
    for (j = 0; j < n; ++j)
        for (i = 0; i < n; ++i) {
            double s = b[i * n + j];
            for (k = 0; k < i; ++k) s -= l[i * n + k] * b[k * n + j];
            b[i * n + j] = s / l[i * n + i];
        }
    for (i = 0; i < n; ++i)
        for (j = 0; j < n; ++j) {
            double s = b[i * n + j];
            for (k = 0; k < j; ++k) s -= l[j * n + k] * b[i * n + k];
            b[i * n + j] = s / l[j * n + j];
        }
    for (i = 0; i < n; ++i) q[i * n + i] = 1.0;
    for (sweep = 0; sweep < 60; ++sweep) { /* cyclic Jacobi */
        double off = 0.0;
        for (i = 0; i < n; ++i) for (j = 0; j < i; ++j) off += b[i * n + j] * b[i * n + j];
        if (off < 1e-22) break;
        for (i = 0; i < n; ++i)
            for (j = i + 1; j < n; ++j) {
                double x = b[i * n + j], th, t, cs, sn;
                if (fabs(x) < 1e-18) continue;
                th = (b[j * n + j] - b[i * n + i]) / (2.0 * x);
                t = (th >= 0.0 ? 1.0 : -1.0) / (fabs(th) + sqrt(th * th + 1.0));
                cs = 1.0 / sqrt(t * t + 1.0);
                sn = t * cs;
                for (k = 0; k < n; ++k) {
                    double p = b[k * n + i], r = b[k * n + j];
                    b[k * n + i] = cs * p - sn * r;
                    b[k * n + j] = sn * p + cs * r;
                }
                for (k = 0; k < n; ++k) {
                    double p = b[i * n + k], r = b[j * n + k];
                    b[i * n + k] = cs * p - sn * r;
                    b[j * n + k] = sn * p + cs * r;
                }
                for (k = 0; k < n; ++k) {
                    double p = q[k * n + i], r = q[k * n + j];
                    q[k * n + i] = cs * p - sn * r;
                    q[k * n + j] = sn * p + cs * r;
                }
            }
    }
    for (i = 0; i < n; ++i) {
        double x = b[i * n + i];
        if (x > top[0]) { top[1] = top[0]; at[1] = at[0]; top[0] = x; at[0] = i; }
        else if (x > top[1]) { top[1] = x; at[1] = i; }
    }
    for (g = 0; g < 2; ++g) { /* e = L^-T y */
        double *e = g ? e2 : e1;
        for (i = n; i-- > 0;) {
            double s = q[i * n + at[g]];
            for (k = i + 1; k < n; ++k) s -= l[k * n + i] * e[k];
            e[i] = s / l[i * n + i];
        }
        if (top[g] > 0.0)
            for (i = 0; i < n; ++i) e[i] /= sqrt(top[g]);
    }
    free(b); free(q);
    ratio = 2.0 * top[c->bd ? 0 : 1];
    return ratio > 0.0 ? ratio : 0.0;
}

static double lattice_form(const double *a, size_t n, const double *x, const double *y)
{
    double sum = 0.0;
    size_t i, j;
    for (i = 0; i < n; ++i) {
        double s = 0.0;
        if (x[i] == 0.0) continue;
        for (j = 0; j < n; ++j) s += a[i * n + j] * y[j];
        sum += x[i] * s;
    }
    return sum;
}

/* Turn of a map against the field: the mean of exp(4 i angle) over the area. */
static void lattice_field_sum(const fq_lattice_ctx *c, const float *alpha, const double *e1,
                              const double *e2, double sum[2], double *sense)
{
    size_t t, i;
    double area = 0.0, sr = 0.0, si = 0.0, cross = 0.0;
    double *x = (double *)calloc(4 * c->V, sizeof(double)), *y = x ? x + 2 * c->V : NULL;
    sum[0] = sum[1] = 0.0;
    *sense = 1.0;
    if (!x) return;
    for (i = 0; i < c->n; ++i) {
        const double *m = c->maps + i * 2 * c->V;
        for (t = 0; t < 2 * c->V; ++t) { x[t] += e1[i] * m[t]; y[t] += e2[i] * m[t]; }
    }
    for (t = 0; t < c->T; ++t) {
        const uint32_t *f = &c->cut->indices[3 * t];
        double fr[4], a, p[2], q[2];
        int g;
        if (!geomlib_fq_triangle_frame(c->cut, t, fr, &a)) continue;
        for (g = 0; g < 2; ++g) {
            const double *z = g ? y : x;
            double u1 = z[2 * f[1]] - z[2 * f[0]], u2 = z[2 * f[2]] - z[2 * f[0]];
            double v1 = z[2 * f[1] + 1] - z[2 * f[0] + 1], v2 = z[2 * f[2] + 1] - z[2 * f[0] + 1];
            double ux = u1 * fr[0], uy = u1 * fr[1] + u2 * fr[3];
            double vx = v1 * fr[0], vy = v1 * fr[1] + v2 * fr[3];
            p[g] = ux + vy;
            q[g] = vx - uy;
        }
        cross += a * (p[0] * q[1] - q[0] * p[1]);
        {
            double an = 4.0 * (atan2(q[0], p[0]) + (double)alpha[t]);
            sr += a * cos(an);
            si += a * sin(an);
        }
        area += a;
    }
    if (area > 0.0) { sum[0] = sr / area; sum[1] = si / area; }
    *sense = cross >= 0.0 ? 1.0 : -1.0;
    free(x);
}

/* Local frame of triangle t with its first edge as the x axis. grad f is
 * (fr[0] f1, fr[1] f1 + fr[3] f2) for the differences f1, f2 to the first
 * vertex; fr[2] is always 0. */
int geomlib_fq_triangle_frame(const geomlib_trimesh *m, size_t t, double fr[4], double *area)
{
    const uint32_t *f = &m->indices[3 * t];
    geomlib_vec3 a = geomlib_vec3_sub(m->vertices[f[1]], m->vertices[f[0]]);
    geomlib_vec3 b = geomlib_vec3_sub(m->vertices[f[2]], m->vertices[f[0]]);
    double l = (double)geomlib_vec3_length(a);
    double cr = (double)geomlib_vec3_length(geomlib_vec3_cross(a, b));
    double x2, y2;
    if (!(l > 1e-20) || !(cr > 1e-30)) return 0;
    x2 = (double)geomlib_vec3_dot(a, b) / l;
    y2 = cr / l;
    fr[0] = 1.0 / l;
    fr[1] = -x2 / (l * y2);
    fr[2] = 0.0;
    fr[3] = 1.0 / y2;
    *area = 0.5 * cr;
    return 1;
}

/* Angle of a 4-RoSy vertex field in the frame of each triangle. */
void geomlib_fq_field_angles(const geomlib_trimesh *cut, const uint32_t *orig,
                             const geomlib_vec3 *directions, float *alpha)
{
    size_t t;
    int k;
    for (t = 0; t < cut->triangle_count; ++t) {
        const uint32_t *f = &cut->indices[3 * t];
        geomlib_vec3 a = geomlib_vec3_sub(cut->vertices[f[1]], cut->vertices[f[0]]);
        geomlib_vec3 b = geomlib_vec3_sub(cut->vertices[f[2]], cut->vertices[f[0]]);
        geomlib_vec3 n = geomlib_vec3_cross(a, b), e1, e2;
        float zr = 0.0f, zi = 0.0f;
        alpha[t] = 0.0f;
        if (!(geomlib_vec3_length(n) > 1e-30f)) continue;
        e1 = geomlib_vec3_normalize(a);
        e2 = geomlib_vec3_cross(geomlib_vec3_normalize(n), e1);
        for (k = 0; k < 3; ++k) {
            geomlib_vec3 d = directions[orig[f[k]]];
            float an = 4.0f * atan2f(geomlib_vec3_dot(d, e2), geomlib_vec3_dot(d, e1));
            zr += cosf(an);
            zi += sinf(an);
        }
        if (fabsf(zr) + fabsf(zi) > 1e-12f) alpha[t] = 0.25f * atan2f(zi, zr);
    }
}

typedef struct fq_lattice_point {
    double cost, area, excess;
    double *z;
} fq_lattice_point;

/* Translations across the chains of a torus without turns. They generate the
 * periods of the grid. */
static int lattice_periods(fq_lattice_ctx *c, const fq_seam_pair *pairs, size_t np)
{
    size_t i, j, k;
    for (i = 0; i < c->nchain; ++i) if (c->ck[i] & 3) return GEOMLIB_MESH_SUCCESS;
    c->period = (double *)calloc(2 * c->n * c->nchain, sizeof(double));
    if (!c->period) return GEOMLIB_MESH_ERROR_MEMORY;
    c->nperiod = c->nchain;
    for (i = 0; i < np; ++i)
        for (j = 0; j < c->n; ++j)
            for (k = 0; k < 2; ++k)
                c->period[2 * (j * c->nchain + c->pchain[i]) + k] =
                    c->maps[j * 2 * c->V + 2 * pairs[i].a1 + k] - c->maps[j * 2 * c->V + 2 * pairs[i].a0 + k];
    return GEOMLIB_MESH_SUCCESS;
}

/* How many steps the shortest closed path of the grid lacks to three. Quads that
 * wrap around in one or two steps share edges with themselves. */
static double lattice_narrow(const fq_lattice_ctx *c, const double *z)
{
    size_t a, b, j;
    int i, k;
    double worst = 0.0;
    for (a = 0; a < c->nperiod; ++a)
        for (b = a + 1; b < c->nperiod; ++b) {
            double p[4] = {0.0, 0.0, 0.0, 0.0};
            for (j = 0; j < c->n; ++j) {
                const double *t = &c->period[2 * j * c->nperiod];
                p[0] += z[j] * t[2 * a]; p[1] += z[j] * t[2 * a + 1];
                p[2] += z[j] * t[2 * b]; p[3] += z[j] * t[2 * b + 1];
            }
            for (i = 0; i <= 3; ++i)
                for (k = -3; k <= 3; ++k) {
                    double l = fabs(i * p[0] + k * p[2]) + fabs(i * p[1] + k * p[3]);
                    if (l > 0.5 && 3.0 - l > worst) worst = 3.0 - l;
                }
        }
    return worst > 1e-6 ? worst : 0.0;
}

/* Length of an arc on the surface, in quads. */
static double lattice_arc_length(const fq_lattice_ctx *c, size_t arc)
{
    const fq_lattice_run *r = &c->runs[c->arcrun[arc]];
    double sum = 0.0;
    size_t i;
    for (i = 0; i < r->count; ++i)
        sum += (double)geomlib_vec3_length(geomlib_vec3_sub(
            c->cut->vertices[c->loop[(r->first + i + 1) % c->nloop]],
            c->cut->vertices[c->loop[(r->first + i) % c->nloop]]));
    return sum / c->bd->quad;
}

/* Whether an arc has a visible bend strictly inside its surface polyline, at
 * least a quarter quad from both ends. A bend near an end sits on the corner grid
 * vertex, and a side of three quads or more has an interior grid vertex anyway. */
static int lattice_arc_bent(const fq_lattice_ctx *c, size_t arc)
{
    const geomlib_trimesh *cut = c->cut;
    const double pi = 3.14159265358979323846, away = 0.25 * c->bd->quad;
    const fq_lattice_run *r = &c->runs[c->arcrun[arc]];
    double tot = 0.0, pre = 0.0;
    size_t k;
    for (k = 0; k < r->count; ++k)
        tot += geomlib_vec3_length(geomlib_vec3_sub(cut->vertices[c->loop[(r->first + k + 1) % c->nloop]],
                                                     cut->vertices[c->loop[(r->first + k) % c->nloop]]));
    for (k = 1; k < r->count; ++k) {
        uint32_t a = c->loop[(r->first + k - 1) % c->nloop];
        uint32_t b = c->loop[(r->first + k) % c->nloop];
        uint32_t d = c->loop[(r->first + k + 1) % c->nloop];
        geomlib_vec3 p = geomlib_vec3_sub(cut->vertices[b], cut->vertices[a]);
        geomlib_vec3 q = geomlib_vec3_sub(cut->vertices[d], cut->vertices[b]);
        double turn = atan2((double)geomlib_vec3_length(geomlib_vec3_cross(p, q)), (double)geomlib_vec3_dot(p, q));
        pre += geomlib_vec3_length(p);
        if (turn > 20.0 * pi / 180.0 && pre > away && tot - pre > away) return 1;
    }
    return 0;
}

/* Number of visible bends of loop `l`: vertices where the surface polyline of the
 * boundary turns by more than 20 degrees, taking the loop's vertices in order. */
static size_t lattice_loop_bends(const fq_lattice_ctx *c, const size_t *next, size_t l)
{
    const double pi = 3.14159265358979323846;
    size_t capn = c->nloop + 4, n = 0, k, i, pick = (size_t)-1, bends = 0, last;
    uint32_t *verts = (uint32_t *)malloc(capn * sizeof(uint32_t));
    for (i = 0; i < c->narc; ++i) {
        uint32_t f = c->orig[c->loop[c->runs[c->arcrun[i]].first]];
        if ((size_t)c->bd->loop[f] == l) { pick = i; break; }
    }
    if (!verts || pick == (size_t)-1) { free(verts); return 0; }
    for (i = pick; ; i = next[i]) {
        const fq_lattice_run *r = &c->runs[c->arcrun[i]];
        for (k = 0; k < r->count && n < capn; ++k)
            verts[n++] = c->loop[(r->first + k) % c->nloop];
        if (next[i] == pick) break;
    }
    /* The last listed vertex repeats the first; drop it for neighbour lookups. */
    last = n > 1 && verts[0] == verts[n - 1] ? n - 1 : n;
    for (k = 0; k < last; ++k) {
        const geomlib_vec3 *p = c->cut->vertices;
        geomlib_vec3 a = geomlib_vec3_sub(p[verts[(k + last - 1) % last]], p[verts[k]]);
        geomlib_vec3 b = geomlib_vec3_sub(p[verts[(k + 1) % last]], p[verts[k]]);
        double la = geomlib_vec3_length(a), lb = geomlib_vec3_length(b), ang;
        if (la < 1e-20 || lb < 1e-20) continue;
        ang = atan2((double)geomlib_vec3_length(geomlib_vec3_cross(a, b)), (double)geomlib_vec3_dot(a, b));
        /* Interior angle ang; the turn is pi - ang. */
        if (pi - ang > 20.0 * pi / 180.0) bends++;
    }
    free(verts);
    return bends;
}

/* Lengths of the boundary between corners, at least 1, and of the whole loops, at
 * least 3, as linear functions of the lattice point. */
static int lattice_lengths(fq_lattice_ctx *c, const int32_t *cones)
{
    size_t l, i, j, cap = c->narc + (c->bd ? c->bd->nloop : 0), *next;
    uint8_t *used;
    if (!c->bd) return GEOMLIB_MESH_SUCCESS;
    c->len = (double *)calloc((2 * cap + 1) * c->n, sizeof(double));
    c->lenmin = (double *)malloc((2 * cap + 1) * sizeof(double));
    c->lenloop = (uint8_t *)calloc(2 * cap + 1, 1);
    c->lengeo = (double *)calloc(2 * cap + 1, sizeof(double));
    c->lenbent = (uint8_t *)calloc(2 * cap + 1, 1);
    c->loopmin = (size_t *)calloc(2 * cap + 1, sizeof(size_t));
    next = (size_t *)malloc((c->narc + 1) * sizeof(size_t));
    used = (uint8_t *)calloc(c->narc + 1, 1);
    if (!c->len || !c->lenmin || !c->lenloop || !c->lengeo || !c->lenbent || !c->loopmin || !next || !used) {
        free(next); free(used); return GEOMLIB_MESH_ERROR_MEMORY;
    }
#define FIRST(a) c->orig[c->loop[c->runs[c->arcrun[a]].first]]
#define LAST(a) c->orig[lattice_run_end(c, c->arcrun[a])]
    for (i = 0; i < c->narc; ++i)
        for (j = 0; j < c->narc; ++j) if (FIRST(j) == LAST(i)) next[i] = j;
    for (l = 0; l < c->bd->nloop; ++l) {
        size_t loop = c->nlen++, at;
        size_t nb = lattice_loop_bends(c, next, l);
        c->lenmin[loop] = 3.0;
        c->lenloop[loop] = 1;
        /* A loop with b bends needs at least b steps, or polygon sides get merged
         * into chords that cut whole corners off (an octagon rim with 7 steps). */
        if (nb > 3 && nb < 250) c->loopmin[loop] = nb;
        for (i = 0; i < c->narc; ++i) {
            if (used[i] || c->bd->loop[FIRST(i)] != (int32_t)l) continue;
            for (j = 0; j < c->n; ++j)
                if (c->arcvar[i] >= 0) c->len[loop * c->n + j] += (double)c->basis[j * c->nside + (size_t)c->arcvar[i]];
            c->lengeo[loop] += lattice_arc_length(c, i);
            /* Mark full loops and cone-to-cone sides with their geometric
             * length, so the side-cost term keeps a grid line per unit of
             * boundary length and aligns cuts across bends. */
            if (cones[FIRST(i)] == 0) continue;
            c->lenmin[c->nlen] = 1.0;
            for (at = i;; at = next[at]) {
                c->lenbent[c->nlen] = (uint8_t)(c->lenbent[c->nlen] || lattice_arc_bent(c, at));
                for (j = 0; j < c->n; ++j)
                    if (c->arcvar[at] >= 0)
                        c->len[c->nlen * c->n + j] += (double)c->basis[j * c->nside + (size_t)c->arcvar[at]];
                c->lengeo[c->nlen] += lattice_arc_length(c, at);
                if (cones[LAST(at)] != 0 || next[at] == i) break;
            }
            if (!(c->lengeo[c->nlen] > 1.0 && c->lengeo[c->nlen] < 3.0)) c->lenbent[c->nlen] = 0;
            /* A long side with fewer steps than quads fit on it cuts across the rim. */
            if (c->floor_sides && c->lengeo[c->nlen] > FQ_LATTICE_LONG_SIDE)
                c->lenmin[c->nlen] = ceil(c->lengeo[c->nlen] - 1e-6);
            ++c->nlen;
        }
    }
#undef FIRST
#undef LAST
    free(next); free(used);
    return GEOMLIB_MESH_SUCCESS;
}

/* How much the sides on the boundary lack to their smallest length. */
static double lattice_short(const fq_lattice_ctx *c, const double *z)
{
    size_t l, j;
    double sum = 0.0, all = 0.0, sign;
    for (l = 0; l < c->nlen; ++l)
        if (c->lenloop[l]) for (j = 0; j < c->n; ++j) all += c->len[l * c->n + j] * z[j];
    sign = all < 0.0 ? -1.0 : 1.0; /* z and -z are the same grid */
    for (l = 0; l < c->nlen; ++l) {
        double x = 0.0;
        for (j = 0; j < c->n; ++j) x += c->len[l * c->n + j] * z[j];
        if (sign * x < c->lenmin[l]) sum += c->lenmin[l] - sign * x;
    }
    return sum;
}

/* Cost of a surface with a boundary, from the energy, the area and the side lengths `x`.
 * Those between corners should be as long as on the surface: a side with too few quads
 * cuts its bends. */
static double lattice_open_cost(const fq_lattice_ctx *c, double energy, double area, double want, const double *x)
{
    double lg, all = 0.0, sign, small = 0.0, uneven = 0.0, geo = 0.0;
    size_t l;
    if (!(area > 0.5)) return 1e300;
    lg = log(area / want);
    for (l = 0; l < c->nlen; ++l) if (c->lenloop[l]) all += x[l];
    sign = all < 0.0 ? -1.0 : 1.0;
    for (l = 0; l < c->nlen; ++l) {
        if (sign * x[l] < c->lenmin[l]) small += c->lenmin[l] - sign * x[l];
        if (c->even > 0.0 && c->lengeo[l] > 0.0) {
            double d = fabs(x[l]) - c->lengeo[l];
            uneven += d * d;
            geo += c->lengeo[l];
        }
        if (c->bend_search && c->even > 0.0 && c->loopmin[l] && fabs(x[l]) < (double)c->loopmin[l]) {
            double e = (double)c->loopmin[l] - fabs(x[l]);
            uneven += FQ_LATTICE_BENT_WEIGHT * e * e;
            geo += FQ_LATTICE_BENT_WEIGHT;
        }
        if (c->bend_search && c->even > 0.0 && c->lenbent && c->lenbent[l] && fabs(x[l]) < 1.5) {
            double e = 2.0 - fabs(x[l]);
            uneven += FQ_LATTICE_BENT_WEIGHT * e * e;
            geo += FQ_LATTICE_BENT_WEIGHT;
        }
    }
    return 0.5 * energy / area - 1.0 + lg * lg + 10.0 * small + (geo > 0.0 ? c->even * (uneven / geo) : 0.0);
}

static double lattice_closed_cost(const fq_lattice_ctx *c, const double *z, double want,
                                  double area, double energy, double x, double y,
                                  const double fsum[2], double sense, double *area_out, double *excess_out)
{
    double th, turn, lg;
    th = 4.0 * sense * atan2(y, x);
    turn = 0.5 * (1.0 - (fsum[0] * cos(th) - fsum[1] * sin(th)));
    lg = log(area / want);
    if (area_out) *area_out = area;
    if (excess_out) *excess_out = 0.5 * energy / area - 1.0;
    return 0.5 * energy / area - 1.0 + lg * lg + 0.25 * turn + 10.0 * lattice_narrow(c, z);
}

static double lattice_cost(const fq_lattice_ctx *c, const double *z, double want, const double *e1,
                           const double *e2, const double fsum[2], double sense,
                           double *area_out, double *excess_out)
{
    double area = lattice_form(c->s, c->n, z, z), energy;
    if (!(area > 0.5)) return 1e300;
    energy = lattice_form(c->m, c->n, z, z);
    if (c->bd) {
        size_t l, j;
        for (l = 0; l < c->nlen; ++l) {
            c->walk[l] = 0.0;
            for (j = 0; j < c->n; ++j) c->walk[l] += c->len[l * c->n + j] * z[j];
        }
        if (area_out) *area_out = area;
        if (excess_out) *excess_out = 0.5 * energy / area - 1.0;
        return lattice_open_cost(c, energy, area, want, c->walk);
    }
    return lattice_closed_cost(c, z, want, area, energy, lattice_form(c->m, c->n, e1, z),
                               lattice_form(c->m, c->n, e2, z), fsum, sense, area_out, excess_out);
}

/* Penalty for candidates that give a short bent side only one quad. Candidates from
 * both searches are ranked with it, so a map that leaves room for a bend wins when
 * its cost is close to the best. */
static double lattice_bent_penalty(const fq_lattice_ctx *c, const double *z)
{
    double pen = 0.0;
    size_t l, j;
    if (!c->lenbent || !(c->even > 0.0)) return 0.0;
    for (l = 0; l < c->nlen; ++l) {
        double x = 0.0, e;
        if (c->lenbent[l]) {
            for (j = 0; j < c->n; ++j) x += c->len[l * c->n + j] * z[j];
            x = fabs(x);
            if (x < 1.5) { e = 2.0 - x; pen += FQ_LATTICE_BENT_WEIGHT * e * e; }
        }
        if (c->loopmin[l]) {
            double lm = 0.0;
            for (j = 0; j < c->n; ++j) lm += c->len[l * c->n + j] * z[j];
            if (fabs(lm) < (double)c->loopmin[l]) {
                e = (double)c->loopmin[l] - fabs(lm);
                pen += FQ_LATTICE_LOOP_WEIGHT * e * e;
            }
        }
    }
    return pen;
}

/* Keep the best distinct lattice points in rising order of rank cost. */
static void lattice_keep(const fq_lattice_ctx *c, fq_lattice_point *pts, size_t cap, size_t *count, size_t n,
                         const double *z, double cost, double area, double excess)
{
    size_t i, at, k;
    double *slot;
    cost += lattice_bent_penalty(c, z);
    for (i = 0; i < *count; ++i)
        /* z and -z are the same grid, turned by half a circle. */
        for (k = 0; k < 2; ++k) {
            for (at = 0; at < n && pts[i].z[at] == (k ? -z[at] : z[at]); ++at) {}
            if (at == n) return;
        }
    for (at = 0; at < *count && pts[at].cost <= cost; ++at) {}
    if (at >= cap) return;
    if (*count < cap) ++*count;
    slot = pts[*count - 1].z;
    for (i = *count - 1; i > at; --i) pts[i] = pts[i - 1];
    pts[at].z = slot;
    memcpy(slot, z, n * sizeof(double));
    pts[at].cost = cost;
    pts[at].area = area;
    pts[at].excess = excess;
}

/* Improve a lattice point by single steps, for a surface with a boundary. The products of
 * z with the forms are updated, so a trial takes time linear in the number of sides. */
static void lattice_walk(const fq_lattice_ctx *c, double want, double *z)
{
    size_t n = c->n, i, j, l;
    double *gm = c->walk, *gs = gm + n, *x = gs + n, *y = x + c->nlen;
    int moved, guard, d;
    for (guard = 0, moved = 1; moved && guard < 20; ++guard) {
        /* Fresh sums in every pass, so rounding errors do not add up. */
        double energy = 0.0, area = 0.0, best;
        for (i = 0; i < n; ++i) {
            gm[i] = gs[i] = 0.0;
            for (j = 0; j < n; ++j) {
                gm[i] += (c->m[i * n + j] + c->m[j * n + i]) * z[j];
                gs[i] += (c->s[i * n + j] + c->s[j * n + i]) * z[j];
            }
            energy += 0.5 * gm[i] * z[i];
            area += 0.5 * gs[i] * z[i];
        }
        for (l = 0; l < c->nlen; ++l) {
            x[l] = 0.0;
            for (j = 0; j < n; ++j) x[l] += c->len[l * n + j] * z[j];
        }
        best = lattice_open_cost(c, energy, area, want, x);
        moved = 0;
        for (i = 0; i < n; ++i)
            for (d = -1; d <= 1; d += 2) {
                double e = energy + d * gm[i] + c->m[i * n + i], a = area + d * gs[i] + c->s[i * n + i], cost;
                for (l = 0; l < c->nlen; ++l) y[l] = x[l] + d * c->len[l * n + i];
                cost = lattice_open_cost(c, e, a, want, y);
                if (!(cost < best - 1e-12)) continue;
                best = cost;
                energy = e;
                area = a;
                z[i] += d;
                for (j = 0; j < n; ++j) {
                    gm[j] += d * (c->m[i * n + j] + c->m[j * n + i]);
                    gs[j] += d * (c->s[i * n + j] + c->s[j * n + i]);
                }
                memcpy(x, y, c->nlen * sizeof(double));
                moved = 1;
            }
    }
}

/* A closed map trial changes one coordinate. Cache the two matrix products
 * of the current map, then evaluate the trial by adding one signed column.
 * Refresh after an accepted step so rounding errors do not accumulate. */
static void lattice_map_products(const fq_lattice_ctx *c, const double *z)
{
    size_t i, j, n = c->n;
    for (i = 0; i < n; ++i) {
        double m = 0.0, s = 0.0;
        for (j = 0; j < n; ++j) {
            m += c->m[i * n + j] * z[j];
            s += c->s[i * n + j] * z[j];
        }
        c->walk[i] = m;
        c->walk[n + i] = s;
    }
}

static double lattice_trial(const fq_lattice_ctx *c, const double *z, size_t i, int d, double want,
                             const double *e1, const double *e2, const double fsum[2], double sense)
{
    size_t j, n = c->n;
    double area = 0.0, energy = 0.0, x = 0.0, y = 0.0;
    for (j = 0; j < n; ++j) {
        double m = c->walk[j] + d * c->m[j * n + i];
        area += z[j] * (c->walk[n + j] + d * c->s[j * n + i]);
        energy += z[j] * m;
        x += e1[j] * m;
        y += e2[j] * m;
    }
    /* Use the full calculation if either the area cutoff or field angle
     * is sensitive to cancellation. A zero score disables screening. */
    if (fabs(area - 0.5) < 1e-8 || fabs(x) + fabs(y) < 1e-8) return 0.0;
    if (!(area > 0.5)) return 1e300;
    return lattice_closed_cost(c, z, want, area, energy, x, y, fsum, sense, NULL, NULL);
}

/* Round tz to a lattice point in the metric with the Cholesky factor l, and improve it
 * by single steps. */
static double lattice_round(const fq_lattice_ctx *c, const double *l, const double *tz, double want,
                            const double *e1, const double *e2, const double fsum[2], double sense,
                            double *z, double *area, double *ex)
{
    size_t n = c->n, i, j;
    double best;
    /* Small maps are cheaper to score directly. Only closed maps use
     * single-coordinate trials here, leaving both halves of walk free. */
    const int cache = !c->bd && n >= 64;
    int moved, guard, d;
    for (i = n; i-- > 0;) {
        double x = tz[i];
        for (j = i + 1; j < n; ++j) x += l[j * n + i] / l[i * n + i] * (tz[j] - z[j]);
        z[i] = floor(x + 0.5) + 0.0;
    }
    if (c->bd) lattice_walk(c, want, z);
    best = lattice_cost(c, z, want, e1, e2, fsum, sense, area, ex);
    if (cache) lattice_map_products(c, z);
    for (guard = 0, moved = !c->bd; moved && guard < 20; ++guard) {
        moved = 0;
        for (i = 0; i < n; ++i)
            for (d = -1; d <= 1; d += 2) {
                double a2 = 0.0, x2 = 0.0, cost;
                z[i] += d;
                /* Only screen clear losses. Recompute close calls and all
                 * prospective improvements in the original summation order. */
                if (cache && lattice_trial(c, z, i, d, want, e1, e2, fsum, sense) >
                               best + 1e-8 * (1.0 + fabs(best))) {
                    z[i] -= d;
                    continue;
                }
                cost = lattice_cost(c, z, want, e1, e2, fsum, sense, &a2, &x2);
                if (cost < best - 1e-12) {
                    best = cost; *area = a2; *ex = x2; moved = 1;
                    if (cache) lattice_map_products(c, z);
                } else z[i] -= d;
            }
    }
    for (i = 0; i < n; ++i) z[i] += 0.0; /* no negative zero */
    return best;
}

/* On an outline with many short sides, rounding towards the least stretch leaves sides
 * without a quad. Then let the lengths of the sides take part in the rounding: least
 * squares of the stretch and of the lengths, with a rising weight on the lengths. */
static int lattice_search_sides(const fq_lattice_ctx *c, double want, const double *e1,
                                fq_lattice_point *pts, size_t cap, size_t *count)
{
    static const double weights[4] = {0.1, 0.5, 2.0, 10.0};
    const double fsum[2] = {0.0, 0.0};
    size_t n = c->n, i, j, k;
    double *a = (double *)malloc(2 * n * n * sizeof(double)), *l = a ? a + n * n : NULL;
    double *t = (double *)malloc(3 * n * sizeof(double)), *b = t ? t + n : NULL, *z = t ? t + 2 * n : NULL;
    double sign = 0.0;
    int w, si;
    if (!a || !t) { free(a); free(t); return GEOMLIB_MESH_ERROR_MEMORY; }
    for (k = 0; k < c->nlen; ++k)
        if (c->lengeo[k] == 0.0) for (j = 0; j < n; ++j) sign += c->len[k * n + j] * e1[j];
    sign = sign < 0.0 ? -1.0 : 1.0;
    for (w = 0; w < 4 && *count == 0; ++w) {
        memcpy(a, c->m, n * n * sizeof(double));
        for (k = 0; k < c->nlen; ++k)
            if (c->lengeo[k] > 0.0)
                for (i = 0; i < n; ++i)
                    for (j = 0; j < n; ++j) a[i * n + j] += weights[w] * c->len[k * n + i] * c->len[k * n + j];
        if (!lattice_chol(a, n, l)) continue;
        for (si = -20; si <= 20; ++si) {
            double scale = sign * sqrt(want) * exp(0.015 * si), area = 0.0, ex = 0.0, best;
            for (i = 0; i < n; ++i) {
                b[i] = 0.0;
                for (j = 0; j < n; ++j) b[i] += scale * c->m[i * n + j] * e1[j];
            }
            for (k = 0; k < c->nlen; ++k)
                if (c->lengeo[k] > 0.0)
                    for (i = 0; i < n; ++i) b[i] += weights[w] * c->len[k * n + i] * fmax(1.0, c->lengeo[k]);
            for (i = 0; i < n; ++i) {
                for (j = 0; j < i; ++j) b[i] -= l[i * n + j] * b[j];
                b[i] /= l[i * n + i];
            }
            for (i = n; i-- > 0;) {
                t[i] = b[i];
                for (j = i + 1; j < n; ++j) t[i] -= l[j * n + i] * t[j];
                t[i] /= l[i * n + i];
            }
            best = lattice_round(c, l, t, want, NULL, NULL, fsum, 1.0, z, &area, &ex);
            if (best < 1e299 && lattice_short(c, z) == 0.0) lattice_keep(c, pts, cap, count, n, z, best, area, ex);
        }
    }
    free(a); free(t);
    return GEOMLIB_MESH_SUCCESS;
}


/* Adjust a continuous target `tz` to the nearest point where every loop side
 * has at least its minimum length in absolute value (min-norm correction). */
static void lattice_project_loops(const fq_lattice_ctx *c, double *tz)
{
    size_t n = c->n, nl = c->nlen, l, i, j, m = 0, r;
    size_t idx[64];
    double rhs[64], G[64 * 64];
    double *L = NULL, *sol = NULL;
    if (!nl || nl > 64) return;
    for (l = 0; l < nl && m < 64; ++l) {
        double x = 0.0;
        if (!c->loopmin[l]) continue;
        for (j = 0; j < n; ++j) x += c->len[l * n + j] * tz[j];
        if (fabs(x) < (double)c->loopmin[l]) {
            idx[m] = l;
            rhs[m] = x < 0.0 ? -(double)c->loopmin[l] : (double)c->loopmin[l];
            m++;
        }
    }
    if (!m) return;
    L = (double *)malloc(m * n * sizeof(double));
    sol = (double *)malloc(m * sizeof(double));
    if (!L || !sol) { free(L); free(sol); return; }
    for (r = 0; r < m; ++r) {
        double lt = 0.0;
        for (j = 0; j < n; ++j) { L[r * n + j] = c->len[idx[r] * n + j]; lt += L[r * n + j] * tz[j]; }
        sol[r] = rhs[r] - lt;
    }
    memset(G, 0, sizeof(G));
    for (r = 0; r < m; ++r) for (i = 0; i < m; ++i) {
        double s2 = 0.0;
        for (j = 0; j < n; ++j) s2 += L[r * n + j] * L[i * n + j];
        G[r * 64 + i] = s2 + (r == i ? 1e-9 : 0.0);
    }
    /* Gaussian elimination with partial pivoting on (L L^T) y = rhs - L tz. */
    for (r = 0; r < m; ++r) {
        size_t piv = r;
        double best = fabs(G[r * 64 + r]);
        for (i = r + 1; i < m; ++i)
            if (fabs(G[i * 64 + r]) > best) { best = fabs(G[i * 64 + r]); piv = i; }
        if (best < 1e-12) continue;
        if (piv != r) {
            for (j = r; j < m; ++j) { double t = G[r * 64 + j]; G[r * 64 + j] = G[piv * 64 + j]; G[piv * 64 + j] = t; }
            { double t = sol[r]; sol[r] = sol[piv]; sol[piv] = t; }
        }
        for (i = r + 1; i < m; ++i) {
            double f = G[i * 64 + r] / G[r * 64 + r];
            for (j = r; j < m; ++j) G[i * 64 + j] -= f * G[r * 64 + j];
            sol[i] -= f * sol[r];
        }
    }
    for (r = m; r-- > 0;) {
        double s2 = sol[r];
        for (j = r + 1; j < m; ++j) s2 -= G[r * 64 + j] * sol[j];
        sol[r] = fabs(G[r * 64 + r]) > 1e-12 ? s2 / G[r * 64 + r] : 0.0;
    }
    for (r = 0; r < m; ++r) for (j = 0; j < n; ++j) tz[j] += L[r * n + j] * sol[r];
    free(L); free(sol);
}

static int lattice_search(const fq_lattice_ctx *c, const float *alpha, double want,
                          fq_lattice_point *pts, size_t cap, size_t *count, double *conformal, int merge)
{
    size_t n = c->n, i;
    double *l = (double *)malloc(n * n * sizeof(double));
    double *z = (double *)malloc(5 * n * sizeof(double));
    double *tz = z ? z + n : NULL, *e1 = z ? z + 2 * n : NULL, *e2 = z ? z + 3 * n : NULL;
    double *tzp = z ? z + 4 * n : NULL;
    double fsum[2] = {0.0, 0.0}, sense = 1.0;
    /* A merged search adds its candidates to a list already filled; on a coarser scale grid. */
    int si, ti, rc = GEOMLIB_MESH_ERROR_MEMORY, ns = c->bd ? 20 : 4, nt = c->bd ? 1 : 45;
    int step = merge ? 2 : 1;
    if (!merge) *count = 0;
    if (!l || !z) goto done;
    rc = GEOMLIB_MESH_ERROR_INVALID;
    if (!lattice_chol(c->m, n, l)) goto done;
    *conformal = lattice_plane(c, l, e1, e2);
    if (!(*conformal > 0.0)) goto done;
    if (!c->bd) lattice_field_sum(c, alpha, e1, e2, fsum, &sense);
    for (si = -ns; si <= ns; si += step) {
        double scale = sqrt(want) * exp((c->bd ? 0.015 : 0.04) * si);
        for (ti = 0; ti < nt; ++ti) {
            double th = ti * (3.14159265358979323846 / 90.0), best, area = 0.0, ex = 0.0;
            for (i = 0; i < n; ++i) tz[i] = scale * (cos(th) * e1[i] + sin(th) * e2[i]);
            if (merge) {
                /* The walk slides a loop back to a smaller length minimum, so also
                 * offer the rounded loop-projected target without walking. */
                double best2, a2 = 0.0, ex2 = 0.0;
                memcpy(tzp, tz, n * sizeof(double));
                lattice_project_loops(c, tzp);
                for (i = 0; i < n; ++i) z[i] = floor(tzp[i] + 0.5);
                best2 = lattice_cost(c, z, want, e1, e2, fsum, sense, &a2, &ex2);
                if (best2 < 1e299 && lattice_short(c, z) == 0.0)
                    lattice_keep(c, pts, cap, count, n, z, best2, a2, ex2);
            }
            best = lattice_round(c, l, tz, want, e1, e2, fsum, sense, z, &area, &ex);
            /* A side of length zero can never be unfolded. */
            if (best < 1e299 && lattice_short(c, z) == 0.0) lattice_keep(c, pts, cap, count, n, z, best, area, ex);
        }
    }
    if (!merge && *count == 0 && c->bd) {
        rc = lattice_search_sides(c, want, e1, pts, cap, count);
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }
    rc = *count ? GEOMLIB_MESH_SUCCESS : GEOMLIB_MESH_ERROR_INVALID;
done:
    free(l); free(z);
    return rc;
}

struct fq_map_stream {
    size_t V, n, nloop;
    uint32_t *loop;
    double *maps, *offs, *coeff;
};

static void combine_map(fq_lattice_map *m, const struct fq_map_stream *basis, const double *zvec)
{
    size_t j, k;
    for (j = 0; j < basis->n; ++j) {
        double z = zvec[j];
        if (z == 0.0) continue;
        for (k = 0; k < 2 * basis->V; ++k) m->uv[k] += z * basis->maps[j * 2 * basis->V + k];
        for (k = 0; k < basis->nloop; ++k) {
            m->off[2 * basis->loop[k]] += z * basis->offs[j * 2 * basis->nloop + 2 * k];
            m->off[2 * basis->loop[k] + 1] += z * basis->offs[j * 2 * basis->nloop + 2 * k + 1];
        }
    }
}

void geomlib_fq_materialize(fq_lattice *lat, size_t index, const geomlib_trimesh *cut)
{
    struct fq_map_stream *basis = lat->stream;
    fq_lattice_map *m = &lat->maps[index];
    memset(lat->fixed, 0, 4 * basis->V * sizeof(double));
    combine_map(m, basis, basis->coeff + index * basis->n);
    m->folds = geomlib_fq_count_folds(cut, m->uv);
}

void geomlib_fq_lattice_free(fq_lattice *lat)
{
    if (!lat) return;
    if (lat->stream) {
        free(lat->stream->maps); free(lat->stream->offs); free(lat->stream->loop);
        free(lat->stream->coeff); free(lat->stream);
    }
    free(lat->var); free(lat->rot); free(lat->maps); free(lat->fixed); free(lat->dof); free(lat->rim);
    memset(lat, 0, sizeof(*lat));
}

size_t geomlib_fq_count_folds(const geomlib_trimesh *cut, const double *uv)
{
    size_t t, n = 0;
    for (t = 0; t < cut->triangle_count; ++t) {
        const uint32_t *f = &cut->indices[3 * t];
        double ax = uv[2 * f[1]] - uv[2 * f[0]], ay = uv[2 * f[1] + 1] - uv[2 * f[0] + 1];
        double bx = uv[2 * f[2]] - uv[2 * f[0]], by = uv[2 * f[2] + 1] - uv[2 * f[0] + 1];
        if (!(ax * by - ay * bx > 0.0)) ++n;
    }
    return n;
}

int geomlib_fq_lattice_maps(const geomlib_trimesh *work, const geomlib_trimesh *cut,
                            const uint32_t *orig, const int32_t *cones, fq_seam_pair *pairs, size_t np,
                            const fq_boundary *bd, const float *alpha, double want, int even, int floor_sides,
                            size_t max_maps, const double *potential, fq_lattice *out)
{
    fq_lattice_ctx c;
    fq_lattice_point *pts = NULL;
    double *zs = NULL, conformal = 0.0;
    size_t i, k, count = 0, norig = work->vertex_count;
    int rc;

    memset(out, 0, sizeof(*out));
    memset(&c, 0, sizeof(c));
    if ((np == 0 && !bd) || max_maps == 0 || !(want > 0.0)) return GEOMLIB_MESH_ERROR_INVALID;
    c.bd = bd;
    c.even = even ? FQ_LATTICE_UNEVEN : 0.0;
    c.floor_sides = floor_sides;
    c.slide = -1;
    c.cut = cut;
    c.orig = orig;
    c.V = cut->vertex_count;
    c.T = cut->triangle_count;
    rc = lattice_topology(&c, pairs, np, cones, norig);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = lattice_turns(&c, work, cones, pairs, np, potential);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = lattice_unknowns(&c, cones, norig);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = lattice_basis(&c);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = lattice_weights(&c);
    if (rc == GEOMLIB_MESH_SUCCESS) rc = lattice_harmonic(&c);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    lattice_reduce(&c);
    rc = bd ? lattice_lengths(&c, cones) : lattice_periods(&c, pairs, np);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;

    pts = (fq_lattice_point *)calloc(max_maps, sizeof(fq_lattice_point));
    c.walk = (double *)malloc((2 * c.n + 2 * c.nlen + 1) * sizeof(double));
    zs = (double *)calloc(max_maps * c.n, sizeof(double));
    if (!pts || !zs || !c.walk) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    for (i = 0; i < max_maps; ++i) pts[i].z = zs + i * c.n;
    rc = lattice_search(&c, alpha, want, pts, max_maps, &count, &conformal, 0);
    if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    /* Maps that leave room for bends in short bent sides get a second search; their
     * candidates join the same list. Without side-length costs it repeats the first. */
    if (bd && even) {
        c.bend_search = 1;
        rc = lattice_search(&c, alpha, want, pts, max_maps, &count, &conformal, 1);
        c.bend_search = 0;
        if (rc != GEOMLIB_MESH_SUCCESS) goto done;
    }

    out->maps = (fq_lattice_map *)calloc(count, sizeof(fq_lattice_map));
    /* A closed part tries maps in rank order. Keep the basis and a single
     * candidate when that costs less than retaining all UV/offset pairs. */
    int stream = !bd && !c.period && c.slide < 0 && count > 1 && c.n < 2 * (count - 1);
    struct fq_map_stream basis = {c.V, c.n, c.nloop, c.loop, c.maps, c.offs, NULL};
    out->fixed = (double *)calloc((stream ? 1 : count) * 4 * c.V, sizeof(double));
    if (stream) {
        out->stream = malloc(sizeof(*out->stream));
        if (!out->stream) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        *out->stream = basis;
        c.maps = c.offs = NULL;
        c.loop = NULL;
        out->stream->coeff = malloc(count * c.n * sizeof(double));
        if (!out->stream->coeff) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    }
    if (!out->maps || !out->fixed) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    out->count = count;
    out->dim = c.n;
    out->conformal = conformal;
    out->nvar = c.nvar;
    for (i = 0; i < count; ++i) {
        fq_lattice_map *m = &out->maps[i];
        m->uv = out->fixed + (stream ? 0 : i) * 4 * c.V;
        m->off = m->uv + 2 * c.V;
        m->cost = pts[i].cost;
        m->area = pts[i].area;
        m->excess = pts[i].excess;
        if (stream) {
            memcpy(out->stream->coeff + i * c.n, pts[i].z, c.n * sizeof(double));
            continue;
        }
        combine_map(m, &basis, pts[i].z);
        /* A torus without turns can slide. Keep its grid points off the vertices
         * and edges of the input, where symmetric maps put them. */
        if (c.period)
            for (k = 0; k < c.V; ++k) {
                m->uv[2 * k] += 0.3819660113;     m->uv[2 * k + 1] += 0.2360679775;
                m->off[2 * k] += 0.3819660113;    m->off[2 * k + 1] += 0.2360679775;
            }
        /* A tube without corners and cones slides along its boundary only. */
        if (c.slide >= 0)
            for (k = 0; k < c.V; ++k) {
                m->uv[2 * k + (size_t)c.slide] += 0.3819660113;
                m->off[2 * k + (size_t)c.slide] += 0.3819660113;
            }
        m->folds = geomlib_fq_count_folds(cut, m->uv);
    }
    out->var = c.var;
    out->rot = c.rot;
    out->dof = c.dof;
    c.var = c.rot = c.dof = NULL;
    out->rim = (uint8_t *)calloc(c.V + 1, 1);
    if (!out->rim) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
    if (bd)
        for (k = 0; k < c.V; ++k) {
            uint32_t ov = orig[k];
            if (ov < norig && bd->loop[ov] >= 0) out->rim[k] = cones[ov] != 0 ? 2 : 1;
        }
done:
    if (getenv("FQ_DEBUG"))
        fprintf(stderr, "fq: lattice rc=%d chains=%zu arcs=%zu dim=%zu conformal=%.4f maps=%zu\n", rc,
                c.nchain, c.narc, c.n, conformal, count);
    free(pts); free(zs);
    free(c.runs); free(c.loop); free(c.arun); free(c.brun); free(c.ck); free(c.side);
    free(c.arcrun); free(c.ak); free(c.arcvar); free(c.dof); free(c.len); free(c.lenmin); free(c.lenloop); free(c.lengeo);
    free(c.lenbent); free(c.loopmin); free(c.walk);
    free(c.pchain); free(c.pside);
    free(c.var); free(c.rot); free(c.w); free(c.basis); free(c.offs); free(c.maps);
    free(c.m); free(c.s); free(c.period);
    if (rc != GEOMLIB_MESH_SUCCESS) geomlib_fq_lattice_free(out);
    return rc;
}
