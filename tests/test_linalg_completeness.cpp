/*
 * Linalg completeness: vector/matrix operations not covered by test_linalg.
 *
 * Checks are against exact identities: scaling/translation of zero matrices,
 * rotation by known angles acting on known vectors, transpose involution,
 * matrix inverse round trip, and perspective/ortho mapping known depths to
 * [-1,1] in NDC.
 */
#include <geomlib/geomlib_linalg.h>

#include <cmath>
#include <cstdio>

static int failures = 0;
static void check(bool ok, const char *name)
{
    if (!ok) { std::printf("FAIL %s\n", name); failures++; }
}
static bool near(float a, float b, float e = 1e-5f) { return std::fabs(a - b) <= e; }
static bool neard(double a, double b, double e = 1e-9) { return std::fabs(a - b) <= e; }

int main(void)
{
    /* --- vec2 scalar/vector ops --- */
    {
        geomlib_vec2 a = {3, 4}, b = {1, 2};
        geomlib_vec2 d = geomlib_vec2_div(a, 2.0f);
        check(near(d.x, 1.5f) && near(d.y, 2.0f), "vec2_div");
        check(near(geomlib_vec2_length_squared(a), 25.0f), "vec2_length_squared = 25");
        geomlib_vec2 n = geomlib_vec2_negate(b);
        check(near(n.x, -1) && near(n.y, -2), "vec2_negate");
    }

    /* --- vec3 div/negate --- */
    {
        geomlib_vec3 a = {2, 4, 6};
        geomlib_vec3 d = geomlib_vec3_div(a, 2.0f);
        check(near(d.x, 1) && near(d.y, 2) && near(d.z, 3), "vec3_div");
        geomlib_vec3 n = geomlib_vec3_negate(a);
        check(near(n.x, -2) && near(n.y, -4) && near(n.z, -6), "vec3_negate");
    }

    /* --- vec4 --- */
    {
        geomlib_vec4 a = {1, 2, 3, 4}, b = {4, 3, 2, 1};
        geomlib_vec4 s = geomlib_vec4_sub(a, b);
        check(near(s.x, -3) && near(s.y, -1) && near(s.z, 1) && near(s.w, 3), "vec4_sub");
        geomlib_vec4 d = geomlib_vec4_div(a, 2.0f);
        check(near(d.x, 0.5f) && near(d.w, 2.0f), "vec4_div");
        check(near(geomlib_vec4_length_squared(a), 30.0f), "vec4_length_squared = 30");
        geomlib_vec4 nrm = geomlib_vec4_normalize(a);
        float l2 = nrm.x*nrm.x + nrm.y*nrm.y + nrm.z*nrm.z + nrm.w*nrm.w;
        check(near(l2, 1.0f, 1e-5f), "vec4_normalize unit length");
        geomlib_vec4 ng = geomlib_vec4_negate(a);
        check(near(ng.x, -1) && near(ng.w, -4), "vec4_negate");
    }

    /* --- mat3 ops --- */
    {
        geomlib_mat3 z = geomlib_mat3_zero();
        bool zero = true;
        for (int i = 0; i < 9; ++i) if (z.m[i] != 0.0f) zero = false;
        check(zero, "mat3_zero is all zero");

        geomlib_mat3 a, b;
        for (int i = 0; i < 9; ++i) { a.m[i] = (float)(i + 1); b.m[i] = (float)(9 - i); }
        geomlib_mat3 sum = geomlib_mat3_add(a, b);
        bool add_ok = true;
        for (int i = 0; i < 9; ++i) if (!near(sum.m[i], 10.0f)) add_ok = false;
        check(add_ok, "mat3_add is elementwise (1..9)+(9..1)=10");

        geomlib_mat3 diff = geomlib_mat3_sub(a, b);
        check(near(diff.m[0], 1.0f - 9.0f) && near(diff.m[8], 9.0f - 1.0f), "mat3_sub");

        geomlib_mat3 sc = geomlib_mat3_scale(a, 2.0f);
        check(near(sc.m[0], 2.0f) && near(sc.m[8], 18.0f), "mat3_scale");

        geomlib_mat3 t = geomlib_mat3_transpose(a);
        check(near(t.m[0], a.m[0]) && near(t.m[1], a.m[3]) && near(t.m[3], a.m[1]),
              "mat3_transpose swaps off-diagonals (column-major)");
        geomlib_mat3 tt = geomlib_mat3_transpose(t);
        bool inv = true;
        for (int i = 0; i < 9; ++i) if (!near(tt.m[i], a.m[i])) inv = false;
        check(inv, "mat3_transpose is an involution");
    }

    /* --- mat4 ops --- */
    {
        geomlib_mat4 z = geomlib_mat4_zero();
        bool zero = true;
        for (int i = 0; i < 16; ++i) if (z.m[i] != 0.0f) zero = false;
        check(zero, "mat4_zero is all zero");

        geomlib_mat4 a, b;
        for (int i = 0; i < 16; ++i) { a.m[i] = (float)i; b.m[i] = (float)(16 - i); }
        geomlib_mat4 sum = geomlib_mat4_add(a, b);
        bool add_ok = true;
        for (int i = 0; i < 16; ++i) if (!near(sum.m[i], 16.0f)) add_ok = false;
        check(add_ok, "mat4_add elementwise sums to 16");
        geomlib_mat4 diff = geomlib_mat4_sub(a, b);
        check(near(diff.m[0], -16.0f) && near(diff.m[15], 14.0f), "mat4_sub");
        geomlib_mat4 sc = geomlib_mat4_scale(a, 0.5f);
        check(near(sc.m[15], 7.5f), "mat4_scale");
        geomlib_mat4 t = geomlib_mat4_transpose(a);
        check(near(t.m[1], a.m[4]) && near(t.m[4], a.m[1]), "mat4_transpose (column-major)");
        geomlib_mat4 tt = geomlib_mat4_transpose(t);
        bool inv = true;
        for (int i = 0; i < 16; ++i) if (!near(tt.m[i], a.m[i])) inv = false;
        check(inv, "mat4_transpose involution");
    }

    /* --- rotation matrices acting on basis vectors (column-major: apply as M*v) --- */
    {
        /* rotate_z(90deg) maps +x -> +y. */
        geomlib_mat4 rz = geomlib_mat4_rotate_z((float)(M_PI / 2.0));
        /* Column-major: world = column0*x + column1*y + column2*z + column3. */
        geomlib_vec3 x = {rz.m[0], rz.m[1], rz.m[2]}; /* first column = image of +x */
        check(near(x.x, 0.0f, 1e-4f) && near(x.y, 1.0f, 1e-4f), "rotate_z(90) maps +x to +y");

        geomlib_mat4 ry = geomlib_mat4_rotate_y((float)(M_PI / 2.0));
        geomlib_vec3 zc = {ry.m[8], ry.m[9], ry.m[10]}; /* image of +z */
        check(near(zc.x, 1.0f, 1e-4f) && near(zc.z, 0.0f, 1e-4f), "rotate_y(90) maps +z to +x");
    }

    /* --- perspective maps near/far depth to NDC -1/+1 --- */
    {
        geomlib_mat4 p = geomlib_mat4_perspective((float)(M_PI / 4.0), 1.0f, 0.1f, 100.0f);
        /* For a point on the -z axis at depth d, clip.w = -z = d, and
         * NDC_z = clip.z / clip.w. Near plane -> -1, far -> +1. */
        float zn = -0.1f, zf = -100.0f;
        float clip_z_n = p.m[10] * zn + p.m[14];  /* row 2 */
        float w_n = -zn;
        float clip_z_f = p.m[10] * zf + p.m[14];
        float w_f = -zf;
        check(near(clip_z_n / w_n, -1.0f, 1e-3f), "perspective maps near plane to NDC -1");
        check(near(clip_z_f / w_f, 1.0f, 2e-4f), "perspective maps far plane to NDC +1");
    }

    /* --- ortho maps the box corners to NDC -1/+1 --- */
    {
        geomlib_mat4 o = geomlib_mat4_ortho(-1, 1, -1, 1, 0.1f, 100.0f);
        /* x=-1 -> -1, x=+1 -> +1 (row 0). */
        float xl = o.m[0] * (-1.0f) + o.m[12];
        float xr = o.m[0] * (1.0f) + o.m[12];
        check(near(xl, -1.0f, 1e-4f) && near(xr, 1.0f, 1e-4f), "ortho maps x range to [-1,1]");
        float zn = o.m[10] * (-0.1f) + o.m[14]; /* near plane at z=-near */
        float zf = o.m[10] * (-100.0f) + o.m[14];
        check(near(zn, -1.0f, 1e-3f) && near(zf, 1.0f, 1e-3f), "ortho maps depth to [-1,1]");
    }

    /* --- look_at: eye maps to origin, target lies on -z --- */
    {
        geomlib_vec3 eye = {0, 0, 5}, target = {0, 0, 0}, up = {0, 1, 0};
        geomlib_mat4 v = geomlib_mat4_look_at(eye, target, up);
        /* Transform eye: row-dot with eye + translation column (column-major m[12..14]). */
        float ex = v.m[0]*eye.x + v.m[4]*eye.y + v.m[8]*eye.z + v.m[12];
        float ey = v.m[1]*eye.x + v.m[5]*eye.y + v.m[9]*eye.z + v.m[13];
        float ez = v.m[2]*eye.x + v.m[6]*eye.y + v.m[10]*eye.z + v.m[14];
        check(near(ex, 0.0f, 1e-4f) && near(ey, 0.0f, 1e-4f) && near(ez, 0.0f, 1e-4f),
              "look_at places the eye at the origin");
        /* Target (0,0,0): should be on -z. */
        float tz = v.m[2]*target.x + v.m[6]*target.y + v.m[10]*target.z + v.m[14];
        check(near(tz, -5.0f, 1e-4f), "look_at places the target at -distance on z");
    }

    /* --- double-precision vector ops --- */
    {
        geomlib_vec2d a = {1, 2}, b = {3, 4};
        geomlib_vec2d s = geomlib_vec2d_sub(a, b);
        check(neard(s.x, -2) && neard(s.y, -2), "vec2d_sub");
        geomlib_vec2d m = geomlib_vec2d_mul(a, 3.0);
        check(neard(m.x, 3) && neard(m.y, 6), "vec2d_mul");
        check(neard(geomlib_vec2d_dot(a, b), 11.0), "vec2d_dot = 11");

        geomlib_vec3d p = geomlib_vec3d_create(1, 2, 3), q = geomlib_vec3d_create(4, 5, 6);
        geomlib_vec3d add = geomlib_vec3d_add(p, q);
        check(neard(add.x, 5) && neard(add.z, 9), "vec3d_add");
        geomlib_vec3d sub = geomlib_vec3d_sub(q, p);
        check(neard(sub.x, 3) && neard(sub.z, 3), "vec3d_sub");
        geomlib_vec3d mul = geomlib_vec3d_mul(p, 2.0);
        check(neard(mul.y, 4), "vec3d_mul");
        check(neard(geomlib_vec3d_dot(p, q), 32.0), "vec3d_dot = 32");
        geomlib_vec3d cr = geomlib_vec3d_cross(geomlib_vec3d_create(1,0,0),
                                               geomlib_vec3d_create(0,1,0));
        check(neard(cr.x, 0) && neard(cr.y, 0) && neard(cr.z, 1), "vec3d_cross x cross y = z");
        check(neard(geomlib_vec3d_length(geomlib_vec3d_create(3,4,0)), 5.0), "vec3d_length = 5");
        geomlib_vec3d nrm = geomlib_vec3d_normalize(geomlib_vec3d_create(0,0,7));
        check(neard(nrm.z, 1.0), "vec3d_normalize");
    }

    /* --- mat4d identity and multiply --- */
    {
        geomlib_mat4d i = geomlib_mat4d_identity();
        geomlib_mat4d a;
        for (int k = 0; k < 16; ++k) a.m[k] = (double)(k + 1);
        geomlib_mat4d ia = geomlib_mat4d_mul(i, a);
        bool ok = true;
        for (int k = 0; k < 16; ++k) if (!neard(ia.m[k], a.m[k])) ok = false;
        check(ok, "mat4d_identity * A = A");
    }

    /* --- mat4d inverse: A * A^-1 = I for a translation --- */
    {
        geomlib_mat4d t = geomlib_mat4d_identity();
        t.m[12] = 3.0; t.m[13] = -2.0; t.m[14] = 5.0; /* column-major translation */
        geomlib_mat4d inv;
        int rc = geomlib_mat4d_inverse(t, &inv);
        check(rc != 0, "mat4d_inverse succeeds (returns nonzero) on translation");
        geomlib_mat4d prod = geomlib_mat4d_mul(t, inv);
        geomlib_mat4d id = geomlib_mat4d_identity();
        bool ok = true;
        for (int k = 0; k < 16; ++k) if (!neard(prod.m[k], id.m[k], 1e-9)) ok = false;
        check(ok, "translation * inverse = identity");
    }

    if (failures != 0) {
        std::printf("%d linalg completeness test(s) failed\n", failures);
        return 1;
    }
    std::printf("All linalg completeness tests passed\n");
    return 0;
}
