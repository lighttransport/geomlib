#!/usr/bin/env python3
"""Exact integer-grid cell extraction prototype (offline).

Reads a prefix dumped by the gated hard-seam solve (FQ_DUMP_UV):
  prefix.mesh  V T, then V lines "x y z orig", then T lines "i j k"
  prefix.uv    V lines "u v"
  prefix.pairs np, then np lines "a0 b0 a1 b1 k orig_a orig_b"

Cell-level seam gluing, no rasterized boundary inference:
  1. A cell (i,j) exists when its centre (i+0.5, j+0.5) is covered by the
     UV image of some triangle.
  2. For every seam pair, the sequence of cells crossed by the side0
     half-edge (in UV parameter order) is matched, parameter by parameter,
     to the sequence crossed by the side1 half-edge under x1 = R^k x0 + t,
     and corresponding cells are unioned.
  3. Integer lattice points lying exactly on a seam half-edge are likewise
     matched to their image on the other side.
  4. V, E, F, chi and the boundary loop count of the resulting complex.

A torus must give chi = 0 with no boundary; a sphere chi = 2.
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


def rasterize(P, out):
    lo = np.floor(P.min(axis=0)).astype(int)
    hi = np.ceil(P.max(axis=0)).astype(int)
    A = np.array([P[1] - P[0], P[2] - P[0]]).T
    if abs(np.linalg.det(A)) < 1e-14:
        return
    for ix in range(lo[0], hi[0] + 1):
        for iy in range(lo[1], hi[1] + 1):
            w = np.linalg.solve(A, np.array([ix, iy]) - P[0])
            if min(1 - w[0] - w[1], w[0], w[1]) >= -1e-7:
                out.add((ix, iy))


def cell_sequence(p, q, eps=1e-9):
    """Ordered (s_start, s_end, cell) intervals of the cell squares crossed by
    the UV segment p->q, parameter s in [0,1]."""
    d = q - p
    if np.linalg.norm(d) < 1e-12:
        return []
    # breakpoints where the segment crosses an integer x or y
    ts = {0.0, 1.0}
    for axis in (0, 1):
        if abs(d[axis]) < 1e-15:
            continue
        lo = min(p[axis], q[axis])
        hi = max(p[axis], q[axis])
        for g in range(int(np.ceil(lo)), int(np.floor(hi)) + 1):
            s = (g - p[axis]) / d[axis]
            if eps < s < 1 - eps:
                ts.add(float(s))
    ts = sorted(ts)
    out = []
    for a, b in zip(ts[:-1], ts[1:]):
        if b - a < 1e-12:
            continue
        mid = p + 0.5 * (a + b) * d
        cell = (int(np.floor(mid[0] + 1e-9)), int(np.floor(mid[1] + 1e-9)))
        if out and out[-1][2] == cell:
            out[-1] = (out[-1][0], b, cell)
        else:
            out.append((a, b, cell))
    return out


def integer_points_on_segment(p, q, eps=1e-6):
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


def main(prefix):
    xyz, orig, tris, uv, pairs = read_dump(prefix)
    # cells from centres
    centers = set()
    for t in tris:
        rasterize(uv[t] - np.array([0.5, 0.5]), centers)
    cell_uf = UF()
    pt_uf = UF()
    for (a0, b0, a1, b1, k, oa, ob) in pairs:
        p0, q0 = uv[a0], uv[b0]
        p1, q1 = uv[a1], uv[b1]
        m0 = 0.5 * (p0 + q0)
        m1 = 0.5 * (p1 + q1)
        rx, ry = rot(k, m0[0], m0[1])
        t = (round(m1[0] - rx), round(m1[1] - ry))
        seq0 = cell_sequence(p0, q0)
        seq1 = cell_sequence(p1, q1)
        d1 = q1 - p1
        for (s0, s1_, c0) in seq0:
            sm = 0.5 * (s0 + s1_)
            x, y = p0 + sm * (q0 - p0)
            rx, ry = rot(k, x, y)
            q = np.array([rx + t[0], ry + t[1]])
            sp = float(np.dot(q - p1, d1) / np.dot(d1, d1)) if np.dot(d1, d1) > 0 else 0.0
            for (r0, r1, c1) in seq1:
                if r0 - 1e-9 <= sp <= r1 + 1e-9:
                    cell_uf.union(c0, c1)
                    break
        for ix, iy, s in integer_points_on_segment(p0, q0):
            x, y = p0 + s * (q0 - p0)
            rx, ry = rot(k, x, y)
            q = (int(round(rx + t[0])), int(round(ry + t[1])))
            pt_uf.union((ix, iy), q)
    # canonical cells
    classes = {}
    for c in centers:
        classes.setdefault(cell_uf.find(c), c)
    # corners
    Vset, Eset = set(), set()
    Fcnt = 0
    for key, (ix, iy) in classes.items():
        c = [pt_uf.find((ix, iy)), pt_uf.find((ix + 1, iy)),
             pt_uf.find((ix + 1, iy + 1)), pt_uf.find((ix, iy + 1))]
        if len(set(c)) < 4:
            continue
        Fcnt += 1
        Vset.update(c)
        for k in range(4):
            a, b = c[k], c[(k + 1) % 4]
            Eset.add((a, b) if a < b else (b, a))
    edge_use = defaultdict(int)
    for (a, b) in Eset:
        edge_use[(a, b)] = 0
    for key, (ix, iy) in classes.items():
        c = [pt_uf.find((ix, iy)), pt_uf.find((ix + 1, iy)),
             pt_uf.find((ix + 1, iy + 1)), pt_uf.find((ix, iy + 1))]
        if len(set(c)) < 4:
            continue
        for k in range(4):
            a, b = c[k], c[(k + 1) % 4]
            edge_use[(a, b) if a < b else (b, a)] += 1
    chi = len(Vset) - len(Eset) + Fcnt
    bnd = sum(1 for n in edge_use.values() if n == 1)
    over = sum(1 for n in edge_use.values() if n > 2)
    bnext = defaultdict(list)
    for (a, b), n in edge_use.items():
        if n == 1:
            bnext[a].append(b)
            bnext[b].append(a)
    seen, loops = set(), 0
    for start in list(bnext):
        if start in seen:
            continue
        stack = [start]
        comp = []
        while stack:
            x = stack.pop()
            if x in seen:
                continue
            seen.add(x)
            comp.append(x)
            stack.extend(bnext[x])
        if all(len(bnext[x]) == 2 for x in comp):
            loops += 1
    print(f"cells {Fcnt} V {len(Vset)} E {len(Eset)} chi {chi}")
    print(f"boundary edges {bnd} over-used edges {over} boundary loops {loops}")
    return chi


if __name__ == "__main__":
    main(sys.argv[1])
