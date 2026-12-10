/* Consistent normal orientation tests: sphere and torus with flipped normals. */
#include <geomlib/geomlib_normal_orient.h>
#include <geomlib/geomlib_random.h>

#include <math.h>
#include <stdio.h>
#include <vector>

static int g_fail = 0;
#define CHECK(c) do { if (!(c)) { fprintf(stderr, "FAIL %s:%d %s\n", __FILE__, __LINE__, #c); ++g_fail; } } while (0)

static const float PI = 3.14159265358979f;

static geomlib_vec3 V(float x, float y, float z) { return geomlib_vec3_create(x, y, z); }

/* Fibonacci sphere. */
static void make_sphere(size_t n, std::vector<geomlib_vec3> &P, std::vector<geomlib_vec3> &N)
{
    float ga = PI * (3.0f - sqrtf(5.0f));
    for (size_t i = 0; i < n; ++i) {
        float z = 1.0f - 2.0f * (i + 0.5f) / n, r = sqrtf(1.0f - z * z), a = ga * i;
        P.push_back(V(r * cosf(a), r * sinf(a), z));
        N.push_back(P.back());
    }
}

/* Torus around z, major radius R, minor r, on a nu x nv grid. */
static void make_torus(int nu, int nv, float R, float r, std::vector<geomlib_vec3> &P,
                       std::vector<geomlib_vec3> &N)
{
    for (int i = 0; i < nu; ++i)
        for (int j = 0; j < nv; ++j) {
            float u = 2 * PI * (i + 0.5f * (j & 1)) / nu, v = 2 * PI * j / nv;
            geomlib_vec3 n = V(cosf(v) * cosf(u), cosf(v) * sinf(u), sinf(v));
            P.push_back(V((R + r * cosf(v)) * cosf(u), (R + r * cosf(v)) * sinf(u), r * sinf(v)));
            N.push_back(n);
        }
}

static void scramble(std::vector<geomlib_vec3> &N, uint64_t seed)
{
    geomlib_pcg32 rng;
    geomlib_pcg32_init(&rng, seed, 1);
    for (auto &n : N)
        if (geomlib_pcg32_nextf(&rng) < 0.5f) n = V(-n.x, -n.y, -n.z);
}

static size_t count_outward(const std::vector<geomlib_vec3> &N, const std::vector<geomlib_vec3> &ref)
{
    size_t ok = 0;
    for (size_t i = 0; i < N.size(); ++i)
        ok += (N[i].x * ref[i].x + N[i].y * ref[i].y + N[i].z * ref[i].z) > 0;
    return ok;
}

int main()
{
    geomlib_normal_orient_params p = geomlib_normal_orient_params_default();
    size_t ncomp = 0;

    /* sphere, exact normals randomly flipped */
    {
        std::vector<geomlib_vec3> P, N;
        make_sphere(2000, P, N);
        std::vector<geomlib_vec3> ref = N;
        scramble(N, 7);
        CHECK(count_outward(N, ref) < 1500);
        CHECK(geomlib_normal_orient(P.data(), N.data(), P.size(), &p, &ncomp) == GEOMLIB_NORMAL_ORIENT_SUCCESS);
        CHECK(ncomp == 1);
        CHECK(count_outward(N, ref) == P.size());
    }
    /* torus, exact normals randomly flipped */
    {
        std::vector<geomlib_vec3> P, N;
        make_torus(96, 32, 1.0f, 0.35f, P, N);
        std::vector<geomlib_vec3> ref = N;
        scramble(N, 11);
        CHECK(geomlib_normal_orient(P.data(), N.data(), P.size(), &p, &ncomp) == GEOMLIB_NORMAL_ORIENT_SUCCESS);
        printf("torus: %zu/%zu outward\n", count_outward(N, ref), P.size());
        CHECK(count_outward(N, ref) == P.size());
    }
    /* torus, all normals flipped inward and no seed help: the vote fixes it */
    {
        std::vector<geomlib_vec3> P, N;
        make_torus(96, 32, 1.0f, 0.35f, P, N);
        std::vector<geomlib_vec3> ref = N;
        for (auto &n : N) n = V(-n.x, -n.y, -n.z);
        CHECK(geomlib_normal_orient(P.data(), N.data(), P.size(), &p, &ncomp) == GEOMLIB_NORMAL_ORIENT_SUCCESS);
        CHECK(count_outward(N, ref) == P.size());
    }
    /* estimate + orient on sphere and torus (PCA normals) */
    {
        std::vector<geomlib_vec3> P, N, ref;
        make_sphere(3000, P, ref);
        N.resize(P.size());
        CHECK(geomlib_normal_estimate_orient(P.data(), P.size(), &p, N.data(), &ncomp) == GEOMLIB_NORMAL_ORIENT_SUCCESS);
        CHECK(count_outward(N, ref) == P.size());
        float worst = 1;
        for (size_t i = 0; i < P.size(); ++i) {
            float d = N[i].x * ref[i].x + N[i].y * ref[i].y + N[i].z * ref[i].z;
            if (d < worst) worst = d;
        }
        CHECK(worst > 0.95f);
    }
    {
        std::vector<geomlib_vec3> P, N, ref;
        make_torus(120, 40, 1.0f, 0.35f, P, ref);
        N.resize(P.size());
        CHECK(geomlib_normal_estimate_orient(P.data(), P.size(), &p, N.data(), &ncomp) == GEOMLIB_NORMAL_ORIENT_SUCCESS);
        printf("torus estimate: %zu/%zu outward\n", count_outward(N, ref), P.size());
        CHECK(count_outward(N, ref) == P.size());
    }
    /* two separate spheres without EMST: two components, both outward */
    {
        std::vector<geomlib_vec3> P, N;
        make_sphere(800, P, N);
        size_t n0 = P.size();
        for (size_t i = 0; i < n0; ++i) {
            P.push_back(V(P[i].x + 5, P[i].y, P[i].z - 3));
            N.push_back(N[i]);
        }
        std::vector<geomlib_vec3> ref = N;
        for (auto &n : N) n = V(-n.x, -n.y, -n.z);
        geomlib_normal_orient_params q = p;
        q.use_emst = false;
        CHECK(geomlib_normal_orient(P.data(), N.data(), P.size(), &q, &ncomp) == GEOMLIB_NORMAL_ORIENT_SUCCESS);
        CHECK(ncomp == 2);
        CHECK(count_outward(N, ref) == P.size());
    }
    CHECK(geomlib_normal_orient(NULL, NULL, 3, &p, NULL) == GEOMLIB_NORMAL_ORIENT_ERROR_INVALID);

    if (g_fail) { fprintf(stderr, "%d failure(s)\n", g_fail); return 1; }
    printf("All normal_orient tests passed\n");
    return 0;
}
