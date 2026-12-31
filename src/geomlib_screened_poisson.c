/*
 * geomlib - Screened Poisson surface reconstruction on an octree (see
 * geomlib_screened_poisson.h and docs/contracts/screened_poisson.md)
 *
 * Clean-room implementation from Kazhdan, Bolitho, Hoppe 2006 and Kazhdan, Hoppe 2013: the
 * gradient of the solution fits the normals, its value is zero at the points. Trilinear
 * elements live on the nodes of every level, in blocks of 8x8x8 near the points. A level holds
 * what the coarser ones cannot express, and is solved after them.
 *
 * C11, no external dependencies, wasm32 safe.
 */

#include "geomlib/geomlib_screened_poisson.h"
#include "geomlib/geomlib_kdtree.h"
#include "geomlib/geomlib_parallel.h"
#include "geomlib/geomlib_topology.h"
#include "geomlib_sparse_contour.h"

#include <math.h>

#define BASE 5                     /* level of the dense grid */
#define SIDE ((1 << BASE) + 1)     /* its nodes per side */
#define DENSE ((size_t)SIDE * SIDE * SIDE)
#define MAX_DEPTH 10
#define NEAR 8                     /* neighbors that tell the spacing */
#define PADDED 1000                /* a block with one more node on every side */

geomlib_screened_poisson_params geomlib_screened_poisson_params_default(void)
{
    geomlib_screened_poisson_params p;
    memset(&p, 0, sizeof(p));
    p.depth = 8;
    p.samples_per_cell = 1.5f;
    p.screening = 4.0f;
    p.scale = 1.2f;
    p.min_part = 4.0f;
    return p;
}

typedef struct {
    double p[3];             /* in cells of the finest grid */
    geomlib_vec3 normal;
    float area;              /* of the surface that the point stands for */
    float spacing;
    uint64_t code;           /* Morton code of its cell on the finest grid */
    uint32_t from;
    int level;               /* the finest one that sees its normal */
} sample;

typedef struct { float p[3], weight; } pull;    /* the points of one cell: place in the block */

typedef struct {
    int depth;
    double h;                /* cell size */
    /* Sparse levels: blocks of nodes; the dense one has a single array of DENSE nodes. */
    key_set blocks;          /* block coordinates */
    uint32_t *around;        /* 27 per block, NONE where there is none */
    size_t nodes;
    float *field[3];         /* normals: first those of this level, then with coarser ones */
    float *finer;            /* right side from the normals of finer levels */
    float *value;            /* the solution up to this level */
    pull *pulls;
    size_t pull_count;
    uint32_t *first_pull;    /* per block, and the end; for the dense level all are one block */
} level;

typedef struct {
    geomlib_screened_poisson_params p;
    budget mem;
    sample *samples;
    size_t count;
    int depth;
    double origin[3], h;     /* of the finest grid */
    level l[MAX_DEPTH + 1];
    float iso;
} solver;

/* --------------------------------------------------------------- nodes */

static size_t dense_at(int x, int y, int z) { return (size_t)x + SIDE * ((size_t)y + SIDE * (size_t)z); }

static size_t padded_at(int x, int y, int z)
{
    return (size_t)(x + 1) + 10 * ((size_t)(y + 1) + 10 * (size_t)(z + 1));
}

static const float *channel(const level *l, int c) { return c < 3 ? l->field[c] : l->value; }

/* Channel c of the solution up to level d at one of its nodes. Where the level has no block,
 * coarser ones say it all. */
static float node_value(const solver *s, int d, int c, int x, int y, int z)
{
    const level *l = &s->l[d];
    int top = 1 << d, n[3], k = 0;
    float sum = 0.0f;
    n[0] = x < 0 ? 0 : x > top ? top : x;
    n[1] = y < 0 ? 0 : y > top ? top : y;
    n[2] = z < 0 ? 0 : z > top ? top : z;
    if (d == BASE) return channel(l, c)[dense_at(n[0], n[1], n[2])];
    {
        uint32_t b = set_find(&l->blocks, make_key((uint32_t)n[0] >> 3, (uint32_t)n[1] >> 3, (uint32_t)n[2] >> 3));
        if (b != NONE) return channel(l, c)[(size_t)b * 512 + (size_t)((n[0] & 7) + 8 * (n[1] & 7) + 64 * (n[2] & 7))];
    }
    for (int i = 0; i < 8; ++i) {
        if ((i & 1 && !(n[0] & 1)) || (i & 2 && !(n[1] & 1)) || (i & 4 && !(n[2] & 1))) continue;
        sum += node_value(s, d - 1, c, (n[0] >> 1) + (i & 1), (n[1] >> 1) + (i >> 1 & 1), (n[2] >> 1) + (i >> 2));
        ++k;
    }
    return sum / (float)k;
}

/* The same from the coarser levels only */
static float coarse_value(const solver *s, int d, int c, int x, int y, int z)
{
    int top = 1 << d, k = 0;
    float sum = 0.0f;
    x = x < 0 ? 0 : x > top ? top : x;
    y = y < 0 ? 0 : y > top ? top : y;
    z = z < 0 ? 0 : z > top ? top : z;
    for (int i = 0; i < 8; ++i) {
        if ((i & 1 && !(x & 1)) || (i & 2 && !(y & 1)) || (i & 4 && !(z & 1))) continue;
        sum += node_value(s, d - 1, c, (x >> 1) + (i & 1), (y >> 1) + (i >> 1 & 1), (z >> 1) + (i >> 2));
        ++k;
    }
    return sum / (float)k;
}

/* A block with its surroundings, zero where there is no block */
static void pad_block(const level *l, const float *v, size_t b, float *out)
{
    for (int z = -1; z <= 8; ++z)
        for (int y = -1; y <= 8; ++y) {
            int row = 9 * ((z >> 3) + 1) + 3 * ((y >> 3) + 1);
            size_t inner = (size_t)(8 * (y & 7) + 64 * (z & 7));
            const uint32_t *near = &l->around[27 * b + (size_t)row];
            float *o = &out[padded_at(-1, y, z)];
            o[0] = near[0] == NONE ? 0.0f : v[(size_t)near[0] * 512 + inner + 7];
            if (near[1] == NONE) memset(o + 1, 0, 8 * sizeof(float));
            else memcpy(o + 1, &v[(size_t)near[1] * 512 + inner], 8 * sizeof(float));
            o[9] = near[2] == NONE ? 0.0f : v[(size_t)near[2] * 512 + inner];
        }
}

/* Fill in what pad_block left at zero from the levels below. */
static void pad_from_coarse(const solver *s, int d, int c, size_t b, float *out)
{
    const level *l = &s->l[d];
    uint64_t key = l->blocks.key[b];
    int x0 = 8 * (int)key_axis(key, 0), y0 = 8 * (int)key_axis(key, 1), z0 = 8 * (int)key_axis(key, 2);
    for (int z = -1; z <= 8; ++z)
        for (int y = -1; y <= 8; ++y)
            for (int x = -1; x <= 8; ++x) {
                int n = 9 * ((z >> 3) + 1) + 3 * ((y >> 3) + 1) + (x >> 3) + 1;
                if (l->around[27 * b + (size_t)n] == NONE)
                    out[padded_at(x, y, z)] = coarse_value(s, d, c, x0 + x, y0 + y, z0 + z);
            }
}

/* ----------------------------------------------------------- operators */

/* The gradient of the hat function of each node times the field, over one cell size squared */
static void block_divergence(float pad[3][PADDED], float *out)
{
    static const float m[3] = {1.0f / 6, 4.0f / 6, 1.0f / 6}, g[3] = {0.5f, 0.0f, -0.5f};
    for (int z = 0; z < 8; ++z)
        for (int y = 0; y < 8; ++y)
            for (int x = 0; x < 8; ++x) {
                float sum = 0.0f;
                for (int k = 0; k < 3; ++k)
                    for (int j = 0; j < 3; ++j) {
                        size_t row = padded_at(x - 1, y + j - 1, z + k - 1);
                        for (int i = 0; i < 3; ++i)
                            sum += g[i] * m[j] * m[k] * pad[0][row + (size_t)i] +
                                   m[i] * g[j] * m[k] * pad[1][row + (size_t)i] +
                                   m[i] * m[j] * g[k] * pad[2][row + (size_t)i];
                    }
                out[x + 8 * y + 64 * z] = sum;
            }
}

static void corner_weights(const float p[3], int cell[3], float w[8])
{
    float f[3];
    for (int k = 0; k < 3; ++k) {
        cell[k] = (int)p[k];
        f[k] = p[k] - (float)cell[k];
    }
    for (int i = 0; i < 8; ++i)
        w[i] = (i & 1 ? f[0] : 1 - f[0]) * (i & 2 ? f[1] : 1 - f[1]) * (i & 4 ? f[2] : 1 - f[2]);
}

/* Add the pull of the points to `out`, or to its diagonal if there are no values. */
static void block_pull(const level *l, size_t b, const float *pad, float *out)
{
    for (int n = 0; n < 8; ++n) {
        int off[3] = {n & 1, n >> 1 & 1, n >> 2};
        uint32_t o = l->around[27 * b + (size_t)(13 - off[0] - 3 * off[1] - 9 * off[2])];
        if (o == NONE) continue;
        for (size_t i = l->first_pull[o]; i < l->first_pull[o + 1]; ++i) {
            const pull *q = &l->pulls[i];
            int cell[3];
            float w[8], v = 0.0f;
            if ((off[0] && q->p[0] < 7.0f) || (off[1] && q->p[1] < 7.0f) || (off[2] && q->p[2] < 7.0f)) continue;
            corner_weights(q->p, cell, w);
            for (int k = 0; k < 3; ++k) cell[k] -= 8 * off[k];
            if (pad)
                for (int k = 0; k < 8; ++k)
                    v += w[k] * pad[padded_at(cell[0] + (k & 1), cell[1] + (k >> 1 & 1), cell[2] + (k >> 2))];
            for (int k = 0; k < 8; ++k) {
                int x = cell[0] + (k & 1), y = cell[1] + (k >> 1 & 1), z = cell[2] + (k >> 2);
                if (x < 0 || y < 0 || z < 0 || x > 7 || y > 7 || z > 7) continue;
                out[x + 8 * y + 64 * z] += q->weight * w[k] * (pad ? v : w[k]);
            }
        }
    }
}

/* Left side of the equations over the cell size: the Laplacian and the pull of the points */
static void block_apply(const level *l, size_t b, const float *pad, float *out)
{
    for (int z = 0; z < 8; ++z)
        for (int y = 0; y < 8; ++y) {
            const float *c = &pad[padded_at(0, y, z)];
            float *o = &out[8 * y + 64 * z];
            for (int x = 0; x < 8; ++x) {
                const float *q = c + x;
                float edges = q[-11] + q[-9] + q[9] + q[11] + q[-101] + q[-99] + q[99] + q[101] +
                              q[-110] + q[-90] + q[90] + q[110];
                float corners = q[-111] + q[-109] + q[-91] + q[-89] + q[89] + q[91] + q[109] + q[111];
                o[x] = (8.0f / 3) * q[0] - (1.0f / 6) * edges - (1.0f / 12) * corners;
            }
        }
    block_pull(l, b, pad, out);
}

/* ------------------------------------------------------- the dense level */

/* One-dimensional parts by where the node lies: at the low end, inside, at the high end */
static const double MASS[3][3] = {{0, 1.0 / 3, 1.0 / 6}, {1.0 / 6, 2.0 / 3, 1.0 / 6}, {1.0 / 6, 1.0 / 3, 0}};
static const double STIFF[3][3] = {{0, 1, -1}, {-1, 2, -1}, {-1, 1, 0}};
static const double SLOPE[3][3] = {{0, -0.5, -0.5}, {0.5, 0, -0.5}, {0.5, 0.5, 0}};

static int end_of(int x) { return x == 0 ? 0 : x == SIDE - 1 ? 2 : 1; }

static void dense_divergence(const level *l, double *out)
{
    for (int z = 0; z < SIDE; ++z) for (int y = 0; y < SIDE; ++y) for (int x = 0; x < SIDE; ++x) {
        int ex = end_of(x), ey = end_of(y), ez = end_of(z);
        double sum = 0.0;
        for (int k = 0; k < 3; ++k) for (int j = 0; j < 3; ++j) for (int i = 0; i < 3; ++i) {
            size_t o;
            if (MASS[ex][i] == 0.0 || MASS[ey][j] == 0.0 || MASS[ez][k] == 0.0) continue;
            o = dense_at(x + i - 1, y + j - 1, z + k - 1);
            sum += SLOPE[ex][i] * MASS[ey][j] * MASS[ez][k] * l->field[0][o] +
                   MASS[ex][i] * SLOPE[ey][j] * MASS[ez][k] * l->field[1][o] +
                   MASS[ex][i] * MASS[ey][j] * SLOPE[ez][k] * l->field[2][o];
        }
        out[dense_at(x, y, z)] = sum;
    }
}

static void dense_pull(const level *l, const double *v, double *out)
{
    for (size_t n = 0; n < l->pull_count; ++n) {
        const pull *q = &l->pulls[n];
        int cell[3];
        float w[8];
        double sum = 0.0;
        corner_weights(q->p, cell, w);
        for (int k = 0; v && k < 8; ++k)
            sum += w[k] * v[dense_at(cell[0] + (k & 1), cell[1] + (k >> 1 & 1), cell[2] + (k >> 2))];
        for (int k = 0; k < 8; ++k)
            out[dense_at(cell[0] + (k & 1), cell[1] + (k >> 1 & 1), cell[2] + (k >> 2))] +=
                (double)q->weight * w[k] * (v ? sum : w[k]);
    }
}

static void dense_apply(const level *l, const double *v, double *out)
{
    for (int z = 0; z < SIDE; ++z) for (int y = 0; y < SIDE; ++y) for (int x = 0; x < SIDE; ++x) {
        int ex = end_of(x), ey = end_of(y), ez = end_of(z);
        double sum = 0.0;
        for (int k = 0; k < 3; ++k) for (int j = 0; j < 3; ++j) for (int i = 0; i < 3; ++i) {
            if (MASS[ex][i] == 0.0 || MASS[ey][j] == 0.0 || MASS[ez][k] == 0.0) continue;
            sum += (STIFF[ex][i] * MASS[ey][j] * MASS[ez][k] + MASS[ex][i] * STIFF[ey][j] * MASS[ez][k] +
                    MASS[ex][i] * MASS[ey][j] * STIFF[ez][k]) * v[dense_at(x + i - 1, y + j - 1, z + k - 1)];
        }
        out[dense_at(x, y, z)] = sum;
    }
    dense_pull(l, v, out);
}

static int solve_dense(solver *s, int *iterations)
{
    level *l = &s->l[BASE];
    double *v = (double *)take(&s->mem, NULL, 0, 6 * DENSE * sizeof(double));
    double *x = v, *r, *z, *q, *a, *diagonal, rz = 0.0, first;
    if (!v) return GEOMLIB_MESH_ERROR_MEMORY;
    memset(v, 0, 6 * DENSE * sizeof(double));
    r = v + DENSE; z = r + DENSE; q = z + DENSE; a = q + DENSE; diagonal = a + DENSE;
    dense_divergence(l, r);
    for (size_t i = 0; i < DENSE; ++i) r[i] = l->h * r[i] + l->finer[i] / l->h;
    dense_pull(l, NULL, diagonal);
    for (int k = 0; k < SIDE; ++k) for (int j = 0; j < SIDE; ++j) for (int i = 0; i < SIDE; ++i) {
        int ex = end_of(i), ey = end_of(j), ez = end_of(k);
        diagonal[dense_at(i, j, k)] += STIFF[ex][1] * MASS[ey][1] * MASS[ez][1] +
            MASS[ex][1] * STIFF[ey][1] * MASS[ez][1] + MASS[ex][1] * MASS[ey][1] * STIFF[ez][1];
    }
    for (size_t i = 0; i < DENSE; ++i) { z[i] = q[i] = r[i] / diagonal[i]; rz += r[i] * z[i]; }
    first = rz;
    for (int n = 0; n < 500 && rz > 1e-12 * first && rz > 0.0; ++n) {
        double qa = 0.0, step, next = 0.0;
        dense_apply(l, q, a);
        for (size_t i = 0; i < DENSE; ++i) qa += q[i] * a[i];
        if (!(qa > 0.0)) break;
        step = rz / qa;
        for (size_t i = 0; i < DENSE; ++i) {
            x[i] += step * q[i];
            r[i] -= step * a[i];
            z[i] = r[i] / diagonal[i];
            next += r[i] * z[i];
        }
        for (size_t i = 0; i < DENSE; ++i) q[i] = z[i] + next / rz * q[i];
        rz = next;
        ++*iterations;
    }
    for (size_t i = 0; i < DENSE; ++i) l->value[i] = (float)x[i];
    give(&s->mem, v, 6 * DENSE * sizeof(double));
    return GEOMLIB_MESH_SUCCESS;
}

/* ------------------------------------------------------ the sparse levels */

typedef struct {
    solver *s;
    int d;
    float *x, *r, *q, *a, *scale;  /* scale: one over the diagonal, 0 for fixed nodes */
    double *part;                  /* sums per block */
    double step;
} level_job;

static void divergence_range(size_t begin, size_t end, unsigned worker, void *user)
{
    level_job *j = (level_job *)user;
    level *l = &j->s->l[j->d];
    float pad[3][PADDED];
    (void)worker;
    for (size_t b = begin; b < end; ++b) {
        for (int c = 0; c < 3; ++c) pad_block(l, l->field[c], b, pad[c]);
        block_divergence(pad, &j->r[512 * b]);
    }
}

/* Add the coarser levels to the field, block by block, and start the solution from them. */
static void prolong_range(size_t begin, size_t end, unsigned worker, void *user)
{
    level_job *j = (level_job *)user;
    level *l = &j->s->l[j->d];
    (void)worker;
    for (size_t b = begin; b < end; ++b) {
        uint64_t key = l->blocks.key[b];
        int o[3];
        for (int k = 0; k < 3; ++k) o[k] = 8 * (int)key_axis(key, k);
        for (int i = 0; i < 512; ++i) {
            int x = o[0] + (i & 7), y = o[1] + (i >> 3 & 7), z = o[2] + (i >> 6);
            for (int c = 0; c < 3; ++c) l->field[c][512 * b + (size_t)i] += coarse_value(j->s, j->d, c, x, y, z);
            l->value[512 * b + (size_t)i] = coarse_value(j->s, j->d, 3, x, y, z);
        }
    }
}

/* Right side less what the coarser levels already do, and the diagonal */
static void residual_range(size_t begin, size_t end, unsigned worker, void *user)
{
    level_job *j = (level_job *)user;
    level *l = &j->s->l[j->d];
    float pad[3][PADDED], out[512];
    int top = 1 << j->d;
    (void)worker;
    for (size_t b = begin; b < end; ++b) {
        float *r = &j->r[512 * b], *scale = &j->scale[512 * b];
        uint64_t key = l->blocks.key[b];
        for (int c = 0; c < 3; ++c) {
            pad_block(l, l->field[c], b, pad[c]);
            pad_from_coarse(j->s, j->d, c, b, pad[c]);
        }
        block_divergence(pad, r);
        pad_block(l, l->value, b, pad[0]);
        pad_from_coarse(j->s, j->d, 3, b, pad[0]);
        block_apply(l, b, pad[0], out);
        for (int i = 0; i < 512; ++i) {
            r[i] = (float)(l->h * r[i] + l->finer[512 * b + (size_t)i] / l->h) - out[i];
            scale[i] = 8.0f / 3;
        }
        block_pull(l, b, NULL, scale);
        for (int i = 0; i < 512; ++i) {
            int x = 8 * (int)key_axis(key, 0) + (i & 7), y = 8 * (int)key_axis(key, 1) + (i >> 3 & 7);
            int z = 8 * (int)key_axis(key, 2) + (i >> 6);
            /* The border of the grid belongs to the dense level alone. */
            bool fixed = x <= 0 || y <= 0 || z <= 0 || x >= top || y >= top || z >= top;
            scale[i] = fixed ? 0.0f : 1.0f / scale[i];
            if (fixed) r[i] = 0.0f;
        }
    }
}

static void apply_range(size_t begin, size_t end, unsigned worker, void *user)
{
    level_job *j = (level_job *)user;
    const level *l = &j->s->l[j->d];
    float pad[PADDED];
    (void)worker;
    for (size_t b = begin; b < end; ++b) {
        float *a = &j->a[512 * b], *q = &j->q[512 * b];
        const float *scale = &j->scale[512 * b];
        double sum = 0.0;
        pad_block(l, j->q, b, pad);
        block_apply(l, b, pad, a);
        for (int i = 0; i < 512; ++i) {
            if (scale[i] == 0.0f) a[i] = 0.0f;
            sum += (double)a[i] * q[i];
        }
        j->part[b] = sum;
    }
}

static void step_range(size_t begin, size_t end, unsigned worker, void *user)
{
    level_job *j = (level_job *)user;
    float step = (float)j->step;
    (void)worker;
    for (size_t b = begin; b < end; ++b) {
        double sum = 0.0;
        for (size_t i = 512 * b; i < 512 * (b + 1); ++i) {
            j->x[i] += step * j->q[i];
            j->r[i] -= step * j->a[i];
            sum += (double)j->r[i] * j->r[i] * j->scale[i];
        }
        j->part[b] = sum;
    }
}

static void turn_range(size_t begin, size_t end, unsigned worker, void *user)
{
    level_job *j = (level_job *)user;
    float keep = (float)j->step;
    (void)worker;
    for (size_t i = 512 * begin; i < 512 * end; ++i) j->q[i] = j->r[i] * j->scale[i] + keep * j->q[i];
}

static double add_parts(const double *part, size_t n)
{
    double sum = 0.0;
    for (size_t i = 0; i < n; ++i) sum += part[i];
    return sum;
}

static int solve_level(solver *s, int d, int *iterations)
{
    level *l = &s->l[d];
    size_t blocks = l->blocks.count, bytes = l->nodes * 5 * sizeof(float);
    unsigned threads = s->p.num_threads;
    level_job j;
    double rz, first;
    float *v;
    if (!blocks) return GEOMLIB_MESH_SUCCESS;
    memset(&j, 0, sizeof(j));
    j.s = s;
    j.d = d;
    v = (float *)take(&s->mem, NULL, 0, bytes);
    j.part = (double *)take(&s->mem, NULL, 0, blocks * sizeof(double));
    if (!v || !j.part) {
        give(&s->mem, v, bytes);
        give(&s->mem, j.part, blocks * sizeof(double));
        return GEOMLIB_MESH_ERROR_MEMORY;
    }
    memset(v, 0, bytes);
    j.x = v; j.r = j.x + l->nodes; j.q = j.r + l->nodes; j.a = j.q + l->nodes; j.scale = j.a + l->nodes;
    geomlib_parallel_for(blocks, 16, threads, prolong_range, &j);
    geomlib_parallel_for(blocks, 16, threads, residual_range, &j);
    geomlib_parallel_for(blocks, 64, threads, turn_range, &j);
    geomlib_parallel_for(blocks, 64, threads, step_range, &j);
    rz = first = add_parts(j.part, blocks);
    for (int n = 0; n < 60 && rz > 1e-6 * first && rz > 0.0; ++n) {
        double qa, next;
        geomlib_parallel_for(blocks, 16, threads, apply_range, &j);
        qa = add_parts(j.part, blocks);
        if (!(qa > 0.0)) break;
        j.step = rz / qa;
        geomlib_parallel_for(blocks, 64, threads, step_range, &j);
        next = add_parts(j.part, blocks);
        j.step = next / rz;
        geomlib_parallel_for(blocks, 64, threads, turn_range, &j);
        rz = next;
        ++*iterations;
    }
    for (size_t i = 0; i < l->nodes; ++i) l->value[i] += j.x[i];
    give(&s->mem, v, bytes);
    give(&s->mem, j.part, blocks * sizeof(double));
    return GEOMLIB_MESH_SUCCESS;
}

/* --------------------------------------------------------------- setup */

static int cmp_sample(const void *pa, const void *pb)
{
    const sample *a = (const sample *)pa, *b = (const sample *)pb;
    if (a->code != b->code) return a->code < b->code ? -1 : 1;
    return a->from < b->from ? -1 : a->from > b->from;
}

static uint64_t morton(uint32_t x, uint32_t y, uint32_t z)
{
    uint64_t c = 0;
    for (int k = 0; k <= MAX_DEPTH; ++k)
        c |= (uint64_t)(x >> k & 1) << (3 * k) | (uint64_t)(y >> k & 1) << (3 * k + 1) |
             (uint64_t)(z >> k & 1) << (3 * k + 2);
    return c;
}

static int cell_at(const solver *s, const sample *q, int d, int axis)
{
    int top = (1 << d) - 1, c = (int)floor(q->p[axis] / (1 << (s->depth - d)));
    return c < 0 ? 0 : c > top ? top : c;
}

typedef struct {
    const geomlib_pointcloud *cloud;
    geomlib_kdtree *tree;
    sample *samples;
    size_t near;
} spacing_job;

/* What each point stands for: its share of the circle that holds its neighbors */
static void spacing_range(size_t begin, size_t end, unsigned worker, void *user)
{
    spacing_job *j = (spacing_job *)user;
    const geomlib_pointcloud *c = j->cloud;
    (void)worker;
    for (size_t i = begin; i < end; ++i) {
        uint32_t found[NEAR + 1];
        float distance[NEAR + 1];
        size_t got = geomlib_kdtree_knn(j->tree, c->points[i], j->near + 1, found, distance);
        double sum = 0.0, trust = 0.0, own = c->confidences ? c->confidences[i] : 1.0;
        for (size_t m = 0; m < got; ++m) {
            geomlib_vec3 d = geomlib_vec3_sub(c->points[found[m]], c->points[i]);
            sum += geomlib_vec3_dot(d, d);
            trust += c->confidences ? c->confidences[found[m]] : 1.0;
        }
        sum /= (double)j->near;
        trust /= (double)got;
        j->samples[i].spacing = (float)sqrt(sum);
        j->samples[i].area = trust > 0.0 ? (float)(6.283185307 * sum / (double)j->near * own / trust) : 0.0f;
    }
}

static int read_samples(solver *s, const geomlib_pointcloud *cloud, geomlib_kdtree *tree)
{
    geomlib_vec3 lo = cloud->points[0], hi = lo;
    double longest, side, finest;
    int deepest = BASE;
    size_t seen[MAX_DEPTH + 1] = {0}, enough;
    spacing_job j;
    s->count = cloud->point_count;
    s->samples = (sample *)take(&s->mem, NULL, 0, s->count * sizeof(sample));
    if (!s->samples) return GEOMLIB_MESH_ERROR_MEMORY;
    for (size_t i = 0; i < s->count; ++i) {
        geomlib_vec3 p = cloud->points[i];
        lo = geomlib_vec3_create(fminf(lo.x, p.x), fminf(lo.y, p.y), fminf(lo.z, p.z));
        hi = geomlib_vec3_create(fmaxf(hi.x, p.x), fmaxf(hi.y, p.y), fmaxf(hi.z, p.z));
    }
    longest = fmax((double)hi.x - lo.x, fmax((double)hi.y - lo.y, (double)hi.z - lo.z));
    if (!(longest > 0.0) || !isfinite(longest)) return GEOMLIB_MESH_ERROR_INVALID;
    side = longest * s->p.scale;
    j.cloud = cloud;
    j.samples = s->samples;
    j.near = s->count > NEAR ? NEAR : s->count - 1;
    j.tree = tree;
    geomlib_parallel_for(s->count, 512, s->p.num_threads, spacing_range, &j);

    finest = s->p.min_cell > 0.0f ? s->p.min_cell : 0.0;
    for (size_t i = 0; i < s->count; ++i) {
        sample *q = &s->samples[i];
        double cell = fmax(q->spacing * sqrt(6.283185307 / (double)j.near * s->p.samples_per_cell), finest);
        double d = cell > 0.0 ? floor(log2(side / cell)) : s->p.depth;
        q->level = d < BASE ? BASE : d > s->p.depth ? s->p.depth : (int)d;
        q->from = (uint32_t)i;
        seen[q->level]++;
    }
    /* The finest level that some part of the points needs, not just a few of them */
    enough = s->count / 1000 + 1;
    for (int d = s->p.depth; d > BASE; --d) {
        if (seen[d] >= enough) { deepest = d; break; }
        seen[d - 1] += seen[d];
    }
    s->depth = deepest;
    s->h = side / (1 << deepest);
    s->origin[0] = 0.5 * ((double)lo.x + hi.x) - 0.5 * side;
    s->origin[1] = 0.5 * ((double)lo.y + hi.y) - 0.5 * side;
    s->origin[2] = 0.5 * ((double)lo.z + hi.z) - 0.5 * side;
    for (size_t i = 0; i < s->count; ++i) {
        sample *q = &s->samples[i];
        geomlib_vec3 p = cloud->points[i], n = cloud->normals[i];
        float length = geomlib_vec3_length(n);
        if (q->level > deepest) q->level = deepest;
        q->normal = length > 0.0f && isfinite(length) ? geomlib_vec3_mul(n, 1.0f / length)
                                                      : geomlib_vec3_create(0, 0, 0);
        q->p[0] = (p.x - s->origin[0]) / s->h;
        q->p[1] = (p.y - s->origin[1]) / s->h;
        q->p[2] = (p.z - s->origin[2]) / s->h;
        q->code = morton((uint32_t)cell_at(s, q, deepest, 0), (uint32_t)cell_at(s, q, deepest, 1),
                         (uint32_t)cell_at(s, q, deepest, 2));
    }
    qsort(s->samples, s->count, sizeof(sample), cmp_sample);
    return GEOMLIB_MESH_SUCCESS;
}

/* Blocks with the nodes of the 27 cells around every point that reaches this level */
static bool make_blocks(solver *s, int d)
{
    level *l = &s->l[d];
    uint64_t last = UINT64_MAX;
    size_t bytes;
    if (d == BASE) l->nodes = DENSE;
    for (size_t i = 0; d > BASE && i < s->count; ++i) {
        const sample *q = &s->samples[i];
        uint64_t code = q->code >> (3 * (s->depth - d));
        int lo[3], hi[3], top = 1 << d;
        if (q->level < d || code == last) continue;
        last = code;
        for (int k = 0; k < 3; ++k) {
            int c = cell_at(s, q, d, k);
            lo[k] = (c > 0 ? c - 1 : 0) >> 3;
            hi[k] = (c + 2 < top ? c + 2 : top) >> 3;
        }
        for (int z = lo[2]; z <= hi[2]; ++z) for (int y = lo[1]; y <= hi[1]; ++y) for (int x = lo[0]; x <= hi[0]; ++x)
            if (set_add(&s->mem, &l->blocks, make_key((uint32_t)x, (uint32_t)y, (uint32_t)z)) == NONE) return false;
    }
    if (d > BASE) l->nodes = 512 * l->blocks.count;
    if (!l->nodes) return true;
    bytes = l->nodes * sizeof(float);
    for (int c = 0; c < 3; ++c) {
        l->field[c] = (float *)take(&s->mem, NULL, 0, bytes);
        if (!l->field[c]) return false;
        memset(l->field[c], 0, bytes);
    }
    l->finer = (float *)take(&s->mem, NULL, 0, bytes);
    l->value = (float *)take(&s->mem, NULL, 0, bytes);
    if (!l->finer || !l->value) return false;
    memset(l->finer, 0, bytes);
    memset(l->value, 0, bytes);
    if (d == BASE) return true;
    l->around = (uint32_t *)take(&s->mem, NULL, 0, 27 * l->blocks.count * sizeof(uint32_t));
    if (!l->around) return false;
    for (size_t b = 0; b < l->blocks.count; ++b)
        for (int n = 0; n < 27; ++n) {
            int c[3] = {(int)key_axis(l->blocks.key[b], 0) + n % 3 - 1,
                        (int)key_axis(l->blocks.key[b], 1) + n / 3 % 3 - 1,
                        (int)key_axis(l->blocks.key[b], 2) + n / 9 - 1};
            l->around[27 * b + (size_t)n] = c[0] < 0 || c[1] < 0 || c[2] < 0 ? NONE
                : set_find(&l->blocks, make_key((uint32_t)c[0], (uint32_t)c[1], (uint32_t)c[2]));
        }
    return true;
}

/* One pull for all points of a cell. The points are sorted along a curve on which cells and
 * blocks are in one piece. */
static bool make_pulls(solver *s, int d)
{
    level *l = &s->l[d];
    size_t blocks = d == BASE ? 1 : l->blocks.count, n = 0;
    double scale = 1.0 / (1 << (s->depth - d)), strength = s->p.screening / (l->h * l->h);
    uint32_t *start;
    if (!l->nodes) return true;
    l->first_pull = start = (uint32_t *)take(&s->mem, NULL, 0, (blocks + 1) * sizeof(uint32_t));
    if (!start) return false;
    memset(start, 0, (blocks + 1) * sizeof(uint32_t));
    /* Count, then fill in */
    for (int round = 0; round < 2; ++round) {
        uint64_t last = UINT64_MAX;
        uint32_t block = 0, at = 0;
        double sum[3] = {0, 0, 0}, weight = 0.0;
        for (size_t i = 0; i <= s->count; ++i) {
            const sample *q = &s->samples[i < s->count ? i : 0];
            uint64_t code = i < s->count ? q->code >> (3 * (s->depth - d)) : UINT64_MAX;
            if (code != last) {
                if (round && last != UINT64_MAX && block != NONE && weight > 0.0) {
                    pull *o = &l->pulls[at];
                    for (int k = 0; k < 3; ++k) o->p[k] = (float)(sum[k] / weight);
                    o->weight = (float)(strength * weight);
                }
                if (i == s->count) break;
                last = code;
                block = d == BASE ? 0 : set_find(&l->blocks, make_key((uint32_t)cell_at(s, q, d, 0) >> 3,
                                                                      (uint32_t)cell_at(s, q, d, 1) >> 3,
                                                                      (uint32_t)cell_at(s, q, d, 2) >> 3));
                sum[0] = sum[1] = sum[2] = weight = 0.0;
                if (block != NONE) { if (round) at = start[block]++; else { start[block]++; ++n; } }
            }
            for (int k = 0; k < 3; ++k) {
                int c = cell_at(s, q, d, k);
                double p = q->p[k] * scale;
                p = fmin(fmax(p, c), c + 1.0 - 1e-5);
                sum[k] += q->area * (d == BASE ? p : p - 8 * (c >> 3));
            }
            weight += q->area;
        }
        if (round) {
            for (size_t b = blocks; b > 0; --b) start[b] = start[b - 1];
            start[0] = 0;
        } else {
            uint32_t total = 0;
            for (size_t b = 0; b <= blocks; ++b) { uint32_t c = start[b]; start[b] = total; total += c; }
            l->pull_count = n;
            l->pulls = (pull *)take(&s->mem, NULL, 0, (n + 1) * sizeof(pull));
            if (!l->pulls) return false;
            memset(l->pulls, 0, (n + 1) * sizeof(pull));
        }
    }
    return true;
}

/* Each normal goes to the corners of its cell on its level. */
static void splat_normals(solver *s)
{
    for (size_t i = 0; i < s->count; ++i) {
        const sample *q = &s->samples[i];
        level *l = &s->l[q->level];
        int cell[3];
        float p[3], w[8], amount = (float)(q->area / (l->h * l->h * l->h));
        for (int k = 0; k < 3; ++k) {
            int c = cell_at(s, q, q->level, k);
            p[k] = (float)fmin(fmax(q->p[k] / (1 << (s->depth - q->level)) - c, 0.0), 1.0 - 1e-6);
            cell[k] = c;
        }
        {
            int zero[3];
            corner_weights(p, zero, w);
        }
        for (int k = 0; k < 8; ++k) {
            int x = cell[0] + (k & 1), y = cell[1] + (k >> 1 & 1), z = cell[2] + (k >> 2);
            size_t at;
            if (q->level == BASE) at = dense_at(x, y, z);
            else at = (size_t)set_find(&l->blocks, make_key((uint32_t)x >> 3, (uint32_t)y >> 3, (uint32_t)z >> 3)) *
                      512 + (size_t)((x & 7) + 8 * (y & 7) + 64 * (z & 7));
            l->field[0][at] += w[k] * amount * q->normal.x;
            l->field[1][at] += w[k] * amount * q->normal.y;
            l->field[2][at] += w[k] * amount * q->normal.z;
        }
    }
}

/* Hand the right side of a level on to the next coarser one. */
static bool restrict_level(solver *s, int d)
{
    level *l = &s->l[d], *to = &s->l[d - 1];
    level_job j;
    size_t bytes = l->nodes * sizeof(float);
    if (!l->nodes) return true;
    memset(&j, 0, sizeof(j));
    j.s = s;
    j.d = d;
    j.r = (float *)take(&s->mem, NULL, 0, bytes);
    if (!j.r) return false;
    geomlib_parallel_for(l->blocks.count, 16, s->p.num_threads, divergence_range, &j);
    for (size_t b = 0; b < l->blocks.count; ++b) {
        uint64_t key = l->blocks.key[b];
        for (int i = 0; i < 512; ++i) {
            float v = (float)(l->h * l->h) * j.r[512 * b + (size_t)i] + l->finer[512 * b + (size_t)i];
            int x = 8 * (int)key_axis(key, 0) + (i & 7), y = 8 * (int)key_axis(key, 1) + (i >> 3 & 7);
            int z = 8 * (int)key_axis(key, 2) + (i >> 6), odd = (x & 1) + (y & 1) + (z & 1);
            if (v == 0.0f || x > 1 << d || y > 1 << d || z > 1 << d) continue;
            v /= (float)(1 << odd);
            for (int k = 0; k < 8; ++k) {
                int cx = (x >> 1) + (k & 1), cy = (y >> 1) + (k >> 1 & 1), cz = (z >> 1) + (k >> 2);
                if ((k & 1 && !(x & 1)) || (k & 2 && !(y & 1)) || (k & 4 && !(z & 1))) continue;
                if (d - 1 == BASE) { to->finer[dense_at(cx, cy, cz)] += v; continue; }
                {
                    uint32_t o = set_find(&to->blocks, make_key((uint32_t)cx >> 3, (uint32_t)cy >> 3,
                                                                (uint32_t)cz >> 3));
                    if (o != NONE) to->finer[(size_t)o * 512 + (size_t)((cx & 7) + 8 * (cy & 7) + 64 * (cz & 7))] += v;
                }
            }
        }
    }
    give(&s->mem, j.r, bytes);
    return true;
}

static void free_level(solver *s, level *l)
{
    size_t blocks = l->blocks.count, bytes = l->nodes * sizeof(float);
    for (int c = 0; c < 3; ++c) give(&s->mem, l->field[c], bytes);
    give(&s->mem, l->finer, bytes);
    give(&s->mem, l->value, bytes);
    give(&s->mem, l->around, 27 * blocks * sizeof(uint32_t));
    give(&s->mem, l->pulls, (l->pull_count + 1) * sizeof(pull));
    give(&s->mem, l->first_pull, ((blocks ? blocks : 1) + 1) * sizeof(uint32_t));
    set_free(&s->mem, &l->blocks);
    memset(l, 0, sizeof(*l));
}

/* ------------------------------------------------------------- surface */

typedef struct {
    contour c;               /* first, so that its callbacks can get back here */
    const solver *s;
    geomlib_vec3 *normals;   /* per crossing */
} surface;

static float finest_value(const solver *s, uint64_t key)
{
    return node_value(s, s->depth, 3, (int)key_axis(key, 0), (int)key_axis(key, 1), (int)key_axis(key, 2)) - s->iso;
}

static bool node_inside(const contour *c, uint64_t key)
{
    /* The surface closes before it leaves the grid. */
    for (int k = 0; k < 3; ++k)
        if (key_axis(key, k) == 0 || key_axis(key, k) >= c->size[k]) return false;
    return finest_value(((const surface *)c)->s, key) < 0.0f;
}

static geomlib_vec3 node_gradient(const solver *s, uint64_t key)
{
    int x = (int)key_axis(key, 0), y = (int)key_axis(key, 1), z = (int)key_axis(key, 2), d = s->depth;
    return geomlib_vec3_create(node_value(s, d, 3, x + 1, y, z) - node_value(s, d, 3, x - 1, y, z),
                               node_value(s, d, 3, x, y + 1, z) - node_value(s, d, 3, x, y - 1, z),
                               node_value(s, d, 3, x, y, z + 1) - node_value(s, d, 3, x, y, z - 1));
}

static void find_crossings(contour *c, size_t begin, size_t end)
{
    surface *f = (surface *)c;
    for (size_t i = begin; i < end; ++i) {
        uint64_t key = c->crossings.key[i] & (((uint64_t)1 << (3 * BITS)) - 1);
        uint64_t other = key + axis_step((int)(c->crossings.key[i] >> (3 * BITS)));
        float a = finest_value(f->s, key), b = finest_value(f->s, other), t = 0.5f, length;
        geomlib_vec3 n;
        if ((a < 0.0f) != (b < 0.0f)) t = a / (a - b);
        c->cross_t[i] = t;
        n = geomlib_vec3_add(geomlib_vec3_mul(node_gradient(f->s, key), 1.0f - t),
                             geomlib_vec3_mul(node_gradient(f->s, other), t));
        length = geomlib_vec3_length(n);
        c->cross_tag[i] = length > 1e-12f ? 0 : NONE;
        f->normals[i] = length > 1e-12f ? geomlib_vec3_mul(n, 1.0f / length) : n;
    }
}

static geomlib_vec3 crossing_normal(const contour *c, uint32_t crossing)
{
    return ((const surface *)c)->normals[crossing];
}

/* The solution at a point, in cells of the finest grid */
static float value_at(const solver *s, const double p[3])
{
    int c[3], top = 1 << s->depth;
    float f[3], w[8], sum = 0.0f;
    int zero[3];
    for (int k = 0; k < 3; ++k) {
        c[k] = (int)floor(p[k]);
        c[k] = c[k] < 0 ? 0 : c[k] >= top ? top - 1 : c[k];
        f[k] = (float)fmin(fmax(p[k] - c[k], 0.0), 1.0 - 1e-6);
    }
    corner_weights(f, zero, w);
    for (int k = 0; k < 8; ++k)
        sum += w[k] * node_value(s, s->depth, 3, c[0] + (k & 1), c[1] + (k >> 1 & 1), c[2] + (k >> 2));
    return sum;
}

typedef struct { const solver *s; float *value; } value_job;

static void value_range(size_t begin, size_t end, unsigned worker, void *user)
{
    value_job *j = (value_job *)user;
    (void)worker;
    for (size_t i = begin; i < end; ++i) j->value[i] = value_at(j->s, j->s->samples[i].p);
}

/* Start from cells next to the points, found by going along their normals. */
static bool seed_surface(surface *f, const float *value)
{
    const solver *s = f->s;
    size_t step = s->count / 100000 + 1;
    for (size_t i = 0; i < s->count; i += step) {
        const sample *q = &s->samples[i];
        double at[3] = {q->p[0], q->p[1], q->p[2]}, way = value[i] - s->iso < 0.0f ? 0.5 : -0.5;
        float v = value[i] - s->iso;
        for (int n = 0; n < 8; ++n) {
            double to[3] = {at[0] + way * q->normal.x, at[1] + way * q->normal.y, at[2] + way * q->normal.z};
            uint32_t cell[3];
            float w = value_at(s, to) - s->iso;
            bool found = (w < 0.0f) != (v < 0.0f);
            for (int k = 0; k < 3; ++k) {
                double a = fmin(at[k], to[k]), top = (1 << s->depth) - 1;
                cell[k] = (uint32_t)fmin(fmax(floor(a), 0.0), top);
            }
            if (found) {
                /* Half a step can touch two cells per axis. */
                for (uint32_t k = 0; k < 8; ++k) {
                    uint32_t x = cell[0] + (k & 1), y = cell[1] + (k >> 1 & 1), z = cell[2] + (k >> 2);
                    if (x >= f->c.size[0] || y >= f->c.size[1] || z >= f->c.size[2]) continue;
                    if (set_add(&f->c.mem, &f->c.cells, make_key(x, y, z)) == NONE) return false;
                }
                break;
            }
            memcpy(at, to, sizeof(at));
        }
    }
    return true;
}

static int extract(solver *s, const float *value, geomlib_trimesh *out, size_t *crossing_pairs)
{
    surface f;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    memset(&f, 0, sizeof(f));
    f.s = s;
    f.c.h = s->h;
    for (int k = 0; k < 3; ++k) {
        f.c.origin[k] = s->origin[k];
        f.c.size[k] = 1u << s->depth;
    }
    f.c.num_threads = s->p.num_threads;
    f.c.mem = s->mem;
    f.c.inside = node_inside;
    f.c.cross = find_crossings;
    f.c.normal = crossing_normal;
    if (!seed_surface(&f, value) || !contour_follow(&f.c, 0)) goto done;
    if (!f.c.cells.count) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
    /* At most three crossings per node of a surface cell are possible, far fewer are there. */
    {
        size_t most = 0;
        for (size_t i = 0; i < f.c.nodes.count; ++i)
            for (int k = 0; k < 3; ++k) {
                int o = state_of(&f.c, f.c.nodes.key[i] + axis_step(k));
                most += o >= 0 && (o > 0) != (f.c.state[i] > 0);
            }
        f.normals = (geomlib_vec3 *)take(&f.c.mem, NULL, 0, (2 * most + 64) * sizeof(geomlib_vec3));
        if (!f.normals) goto done;
    }
    if (!contour_cross(&f.c)) goto done;
    rc = contour_build(&f.c, out);
    *crossing_pairs = f.c.crossing_pairs;
done:
    s->mem.peak = f.c.mem.peak;
    contour_free(&f.c);
    free(f.normals);
    return rc;
}

/* ---------------------------------------------------------------- trim */

typedef struct {
    const geomlib_trimesh *mesh;
    geomlib_kdtree *tree;
    float *distance;
    uint32_t *nearest;
} reach_job;

static void reach_range(size_t begin, size_t end, unsigned worker, void *user)
{
    reach_job *j = (reach_job *)user;
    (void)worker;
    for (size_t i = begin; i < end; ++i)
        if (!geomlib_kdtree_knn(j->tree, j->mesh->vertices[i], 1, &j->nearest[i], &j->distance[i])) {
            j->distance[i] = INFINITY;
            j->nearest[i] = 0;
        }
}

/* Small gaps between points are no rims: take back cuts that are not much wider than what
 * `limit` allows at their vertices. */
static int restore_gaps(const geomlib_trimesh *m, uint8_t *keep, const float *limit)
{
    geomlib_trimesh cut = *m;
    geomlib_component_info info;
    geomlib_aabb *box = NULL;
    float *widest = NULL;
    size_t n = 0;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    memset(&info, 0, sizeof(info));
    cut.indices = (uint32_t *)malloc(m->triangle_count * 3 * sizeof(uint32_t));
    if (!cut.indices) return rc;
    for (size_t t = 0; t < m->triangle_count; ++t)
        if (!keep[t]) memcpy(&cut.indices[3 * n++], &m->indices[3 * t], 3 * sizeof(uint32_t));
    cut.triangle_count = n;
    rc = GEOMLIB_MESH_SUCCESS;
    if (!n) goto done;
    rc = GEOMLIB_MESH_ERROR_MEMORY;
    info = geomlib_find_connected_components(&cut);
    box = (geomlib_aabb *)malloc((info.component_count + 1) * sizeof(*box));
    widest = (float *)calloc(info.component_count + 1, sizeof(float));
    if (!info.face_labels || !box || !widest) goto done;
    for (size_t t = 0; t < n; ++t) {
        geomlib_aabb *b = &box[info.face_labels[t]];
        float *w = &widest[info.face_labels[t]];
        for (int k = 0; k < 3; ++k) {
            uint32_t v = cut.indices[3 * t + (size_t)k];
            geomlib_vec3 p = m->vertices[v];
            if (*w == 0.0f) b->min = b->max = p;
            b->min = geomlib_vec3_create(fminf(b->min.x, p.x), fminf(b->min.y, p.y), fminf(b->min.z, p.z));
            b->max = geomlib_vec3_create(fmaxf(b->max.x, p.x), fmaxf(b->max.y, p.y), fmaxf(b->max.z, p.z));
            *w = fmaxf(*w, limit[v]);
        }
    }
    n = 0;
    for (size_t t = 0; t < m->triangle_count; ++t) {
        size_t c;
        if (keep[t]) continue;
        c = info.face_labels[n++];
        keep[t] = geomlib_vec3_length(geomlib_aabb_size(box[c])) < 3.0f * widest[c];
    }
    rc = GEOMLIB_MESH_SUCCESS;
done:
    geomlib_component_info_free(&info);
    free(cut.indices); free(box); free(widest);
    return rc;
}

/* Keep the marked faces, then drop pieces with a smaller diagonal than `min_size` or fewer faces
 * than `min_faces`, but never the largest one, and close up the vertices. */
static int keep_faces(geomlib_trimesh *m, const uint8_t *keep, float min_size, size_t min_faces)
{
    size_t w = 0, vertices = 0, parts;
    geomlib_component_info info;
    uint32_t *size, *map, most = 0;
    geomlib_aabb *box;
    int rc = GEOMLIB_MESH_ERROR_MEMORY;
    for (size_t t = 0; t < m->triangle_count; ++t)
        if (!keep || keep[t]) memmove(&m->indices[3 * w++], &m->indices[3 * t], 3 * sizeof(uint32_t));
    m->triangle_count = w;
    if (!w) return GEOMLIB_MESH_ERROR_INVALID;
    info = geomlib_find_connected_components(m);
    parts = info.component_count + 1;
    size = (uint32_t *)calloc(parts, sizeof(uint32_t));
    box = (geomlib_aabb *)malloc(parts * sizeof(*box));
    map = (uint32_t *)malloc(m->vertex_count * sizeof(uint32_t));
    if (!info.face_labels || !size || !map || !box) goto done;
    for (size_t t = 0; t < w; ++t) {
        geomlib_aabb *b = &box[info.face_labels[t]];
        for (int k = 0; k < 3; ++k) {
            geomlib_vec3 p = m->vertices[m->indices[3 * t + (size_t)k]];
            if (!size[info.face_labels[t]] && !k) b->min = b->max = p;
            b->min = geomlib_vec3_create(fminf(b->min.x, p.x), fminf(b->min.y, p.y), fminf(b->min.z, p.z));
            b->max = geomlib_vec3_create(fmaxf(b->max.x, p.x), fmaxf(b->max.y, p.y), fmaxf(b->max.z, p.z));
        }
        if (++size[info.face_labels[t]] > most) most = size[info.face_labels[t]];
    }
    m->triangle_count = 0;
    memset(map, 0xff, m->vertex_count * sizeof(uint32_t));
    for (size_t t = 0; t < w; ++t) {
        size_t part = info.face_labels[t];
        if (size[part] < most && (size[part] < min_faces ||
                                  geomlib_vec3_length(geomlib_aabb_size(box[part])) < min_size)) continue;
        memmove(&m->indices[3 * m->triangle_count++], &m->indices[3 * t], 3 * sizeof(uint32_t));
    }
    for (size_t c = 0; c < 3 * m->triangle_count; ++c) map[m->indices[c]] = 0;
    for (size_t v = 0; v < m->vertex_count; ++v) {
        if (map[v] == NONE) continue;
        m->vertices[vertices] = m->vertices[v];
        map[v] = (uint32_t)vertices++;
    }
    m->vertex_count = vertices;
    for (size_t c = 0; c < 3 * m->triangle_count; ++c) m->indices[c] = map[m->indices[c]];
    rc = GEOMLIB_MESH_SUCCESS;
done:
    geomlib_component_info_free(&info);
    free(size); free(map); free(box);
    return rc;
}

/* ----------------------------------------------------------------- all */

int geomlib_reconstruct_screened_poisson(const geomlib_pointcloud *cloud,
                                         const geomlib_screened_poisson_params *params,
                                         geomlib_trimesh *out, float **distance,
                                         geomlib_screened_poisson_stats *stats)
{
    solver s;
    geomlib_screened_poisson_stats local;
    geomlib_kdtree *tree = NULL;
    float *value = NULL, *reach = NULL, *spacing = NULL, *limit = NULL;
    uint32_t *nearest = NULL;
    int rc;

    if (!stats) stats = &local;
    memset(stats, 0, sizeof(*stats));
    memset(&s, 0, sizeof(s));
    if (distance) *distance = NULL;
    if (!out) return GEOMLIB_MESH_ERROR_INVALID;
    memset(out, 0, sizeof(*out));
    s.p = params ? *params : geomlib_screened_poisson_params_default();
    if (!cloud || !cloud->points || !cloud->normals || cloud->point_count < 4 ||
        cloud->point_count > ((size_t)1 << 28) || s.p.depth < BASE || s.p.depth > MAX_DEPTH ||
        !(s.p.min_cell >= 0.0f) || !(s.p.samples_per_cell > 0.0f) || !isfinite(s.p.samples_per_cell) ||
        !(s.p.screening >= 0.0f) || !isfinite(s.p.screening) || !(s.p.scale >= 1.1f) || !(s.p.scale <= 4.0f) ||
        !(s.p.trim >= 0.0f) || !(s.p.min_part >= 0.0f))
        return GEOMLIB_MESH_ERROR_INVALID;
    for (size_t i = 0; i < cloud->point_count; ++i) {
        geomlib_vec3 p = cloud->points[i];
        if (!isfinite(p.x) || !isfinite(p.y) || !isfinite(p.z)) return GEOMLIB_MESH_ERROR_INVALID;
        if (cloud->confidences && (!(cloud->confidences[i] >= 0.0f) || !isfinite(cloud->confidences[i])))
            return GEOMLIB_MESH_ERROR_INVALID;
    }
    s.mem.limit = s.p.max_memory ? s.p.max_memory : (size_t)1 << 31;

    rc = GEOMLIB_MESH_ERROR_MEMORY;
    tree = geomlib_kdtree_build(cloud->points, cloud->point_count);
    if (!tree) goto done;
    if ((rc = read_samples(&s, cloud, tree)) != GEOMLIB_MESH_SUCCESS) goto done;
    rc = GEOMLIB_MESH_ERROR_MEMORY;
    for (int d = BASE; d <= s.depth; ++d) {
        s.l[d].depth = d;
        s.l[d].h = s.h * (1 << (s.depth - d));
        if (!make_blocks(&s, d) || !make_pulls(&s, d)) goto done;
        stats->unknowns += s.l[d].nodes;
    }
    splat_normals(&s);
    for (int d = s.depth; d > BASE; --d) if (!restrict_level(&s, d)) goto done;
    if ((rc = solve_dense(&s, &stats->iterations)) != GEOMLIB_MESH_SUCCESS) goto done;
    for (int d = BASE + 1; d <= s.depth; ++d)
        if ((rc = solve_level(&s, d, &stats->iterations)) != GEOMLIB_MESH_SUCCESS) goto done;
    stats->depth = s.depth;
    stats->cell_size = (float)s.h;

    rc = GEOMLIB_MESH_ERROR_MEMORY;
    value = (float *)malloc(s.count * sizeof(float));
    if (!value) goto done;
    {
        value_job j = {&s, value};
        double sum = 0.0, weight = 0.0;
        geomlib_parallel_for(s.count, 512, s.p.num_threads, value_range, &j);
        for (size_t i = 0; i < s.count; ++i) {
            sum += (double)value[i] * s.samples[i].area;
            weight += s.samples[i].area;
        }
        if (!(weight > 0.0)) { rc = GEOMLIB_MESH_ERROR_INVALID; goto done; }
        s.iso = (float)(sum / weight);
    }
    if ((rc = extract(&s, value, out, &stats->crossing_pairs)) != GEOMLIB_MESH_SUCCESS) goto done;

    if ((rc = keep_faces(out, NULL, s.p.min_part * (float)s.h, 0)) != GEOMLIB_MESH_SUCCESS) goto done;

    for (int round = 0; round < 2; ++round) {
        /* First to trim, then for the vertices that are left */
        reach_job j;
        size_t n = out->vertex_count;
        if (round == 0 ? !(s.p.trim > 0.0f) : !distance) continue;
        rc = GEOMLIB_MESH_ERROR_MEMORY;
        free(reach); free(nearest);
        reach = (float *)malloc(n * sizeof(float));
        nearest = (uint32_t *)malloc(n * sizeof(uint32_t));
        if (!reach || !nearest) goto done;
        j.mesh = out;
        j.tree = tree;
        j.distance = reach;
        j.nearest = nearest;
        geomlib_parallel_for(n, 512, s.p.num_threads, reach_range, &j);
        rc = GEOMLIB_MESH_SUCCESS;
        if (round == 0) {
            uint8_t *keep = (uint8_t *)malloc(out->triangle_count);
            spacing = (float *)malloc(s.count * sizeof(float));
            limit = (float *)malloc(n * sizeof(float));
            if (!keep || !spacing || !limit) { free(keep); rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
            for (size_t i = 0; i < s.count; ++i) spacing[s.samples[i].from] = s.samples[i].spacing;
            for (size_t v = 0; v < n; ++v) limit[v] = s.p.trim * fmaxf(spacing[nearest[v]], (float)s.h);
            for (size_t t = 0; t < out->triangle_count; ++t) {
                keep[t] = 1;
                for (int k = 0; k < 3; ++k) {
                    uint32_t v = out->indices[3 * t + (size_t)k];
                    if (!(reach[v] <= limit[v])) keep[t] = 0;
                }
            }
            /* What is left of a wrong sheet is small. */
            rc = restore_gaps(out, keep, limit);
            if (rc == GEOMLIB_MESH_SUCCESS) rc = keep_faces(out, keep, 0.0f, out->triangle_count / 100);
            free(keep);
            if (rc != GEOMLIB_MESH_SUCCESS) goto done;
            /* Cutting can leave two fans that meet in a vertex. */
            if (geomlib_split_nonmanifold_vertices(out) < 0) { rc = GEOMLIB_MESH_ERROR_MEMORY; goto done; }
        }
    }
    if (distance) { *distance = reach; reach = NULL; }
    rc = geomlib_trimesh_compute_normals(out);
    if (rc != GEOMLIB_MESH_SUCCESS && distance) { free(*distance); *distance = NULL; }
done:
    stats->peak_memory = s.mem.peak;
    if (rc != GEOMLIB_MESH_SUCCESS) { geomlib_trimesh_free(out); memset(out, 0, sizeof(*out)); }
    for (int d = BASE; d <= MAX_DEPTH; ++d) free_level(&s, &s.l[d]);
    free(s.samples); free(value); free(reach); free(nearest); free(spacing); free(limit);
    geomlib_kdtree_free(tree);
    return rc;
}
