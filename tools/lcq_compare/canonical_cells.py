#!/usr/bin/env python3
"""Canonical integer-grid cell extraction prototype (offline).

Reads a prefix dumped by the gated hard-seam solve (FQ_DUMP_UV):
  prefix.mesh  V T, then V lines "x y z orig", then T lines "i j k"
  prefix.uv    V lines "u v"
  prefix.pairs np, then np lines "a0 b0 a1 b1 k orig_a orig_b"

Pipeline:
  1. Rasterize every cut triangle in UV space onto integer lattice points.
  2. For every seam pair, map integer points on the side0 half-edge to side1
     through x1 = R^k x0 + t and union them (t from the final UVs).
  3. A cell (i,j) exists when its four canonical corners are covered.
  4. Report V, E, F and chi of the cell complex.

For a torus the result should be chi = 0, for a sphere chi = 2.
"""
import sys
from collections import defaultdict

import numpy as np


def rot(k, x, y):
    k = ((k % 4) + 4) % 4
    for _ in range(k):
        x, y = -y, x
    return x, y


def read_dump(prefix):
    with open(prefix + ".mesh") as fh:
        V, T = map(int, fh.readline().split())
        xyz = np.zeros((V, 3))
        orig = np.zeros(V, dtype=np.int64)
        for i in range(V):
            a, b, c, o = fh.readline().split()
            xyz[i] = (float(a), float(b), float(c))
            orig[i] = int(o)
        tris = np.array([list(map(int, fh.readline().split())) for _ in range(T)],
                        dtype=np.int64)
    uv = np.loadtxt(prefix + ".uv")
    with open(prefix + ".pairs") as fh:
        n = int(fh.readline())
        pairs = []
        for _ in range(n):
            a0, b0, a1, b1, k, oa, ob = map(int, fh.readline().split())
            pairs.append((a0, b0, a1, b1, k, oa, ob))
    return xyz, orig, tris, uv, pairs


def integer_points_on_segment(p, q, eps=1e-6):
    """Integer lattice points on the UV segment p->q, as a list of
    (ix, iy, s) with s the parameter along p->q."""
    p = np.asarray(p, dtype=np.float64)
    q = np.asarray(q, dtype=np.float64)
    d = q - p
    out = []
    if np.linalg.norm(d) < 1e-12:
        return out
    lo = np.floor(np.minimum(p, q) - eps).astype(int)
    hi = np.ceil(np.maximum(p, q) + eps).astype(int)
    for ix in range(lo[0], hi[0] + 1):
        for iy in range(lo[1], hi[1] + 1):
            w = np.array([ix, iy], dtype=np.float64) - p
            s = float(np.dot(w, d) / np.dot(d, d))
            if s < -eps or s > 1 + eps:
                continue
            r = p + s * d
            if np.hypot(r[0] - ix, r[1] - iy) < 1e-6:
                out.append((ix, iy, min(1.0, max(0.0, s))))
    return out


class UF:
    def __init__(self):
        self.p = {}

    def find(self, a):
        p = self.p
        if a not in p:
            p[a] = a
            return a
        root = a
        while p[root] != root:
            root = p[root]
        while p[a] != root:
            p[a], a = root, p[a]
        return root

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[rb] = ra


def main(prefix):
    xyz, orig, tris, uv, pairs = read_dump(prefix)
    covered = set()
    # 1. rasterize triangles in UV
    for t in tris:
        P = uv[t]
        lo = np.floor(P.min(axis=0)).astype(int) - 0
        hi = np.ceil(P.max(axis=0)).astype(int)
        # barycentric
        A = np.array([P[1] - P[0], P[2] - P[0]]).T
        if abs(np.linalg.det(A)) < 1e-14:
            continue
        for ix in range(lo[0], hi[0] + 1):
            for iy in range(lo[1], hi[1] + 1):
                w = np.linalg.solve(A, np.array([ix, iy]) - P[0])
                b0, b1, b2 = 1 - w[0] - w[1], w[0], w[1]
                if min(b0, b1, b2) >= -1e-7:
                    covered.add((ix, iy))
    # 2. union seam copies
    uf = UF()
    n_union = 0
    for a0, b0, a1, b1, k, oa, ob in pairs:
        p0, q0 = uv[a0], uv[b0]
        p1, q1 = uv[a1], uv[b1]
        # t from x1 = R^k x0 + t (use midpoint for stability)
        m0 = 0.5 * (p0 + q0)
        m1 = 0.5 * (p1 + q1)
        rx, ry = rot(k, m0[0], m0[1])
        t = (m1[0] - rx, m1[1] - ry)
        for ix, iy, s in integer_points_on_segment(p0, q0):
            x, y = p0 + s * (q0 - p0)
            rx, ry = rot(k, x, y)
            jx, jy = int(round(rx + t[0])), int(round(ry + t[1]))
            if abs(rx + t[0] - jx) > 1e-5 or abs(ry + t[1] - jy) > 1e-5:
                continue  # not an integer point on the other side
            if (jx, jy) in covered or True:
                uf.union((ix, iy), (jx, jy))
                n_union += 1
    canon = {p: uf.find(p) for p in covered}
    cset = set(canon.values())
    # 3. cells
    cells = []
    for ix, iy in cset:
        c = [(ix, iy), (ix + 1, iy), (ix + 1, iy + 1), (ix, iy + 1)]
        if all(uf.find(q) in cset for q in c):
            cells.append((ix, iy))
    V = set()
    E = set()
    for ix, iy in cells:
        c = [uf.find((ix, iy)), uf.find((ix + 1, iy)),
             uf.find((ix + 1, iy + 1)), uf.find((ix, iy + 1))]
        V.update(c)
        for k in range(4):
            a, b = c[k], c[(k + 1) % 4]
            E.add((a, b) if a < b else (b, a))
    chi = len(V) - len(E) + len(cells)
    print(f"lattice points covered {len(covered)} canonical {len(cset)} unions {n_union}")
    print(f"cells {len(cells)} V {len(V)} E {len(E)} chi {chi}")
    # boundary loops of the cell complex
    edge_use = defaultdict(int)
    for ix, iy in cells:
        c = [uf.find((ix, iy)), uf.find((ix + 1, iy)),
             uf.find((ix + 1, iy + 1)), uf.find((ix, iy + 1))]
        for k in range(4):
            a, b = c[k], c[(k + 1) % 4]
            edge_use[(a, b) if a < b else (b, a)] += 1
    bnd = sum(1 for v in edge_use.values() if v == 1)
    over = sum(1 for v in edge_use.values() if v > 2)
    print(f"boundary edges {bnd} over-used edges {over}")
    return chi


if __name__ == "__main__":
    main(sys.argv[1])
