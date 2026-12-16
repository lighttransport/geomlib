#!/usr/bin/env python3
"""Canonical integer-grid cell extraction prototype (offline).

Reads a prefix dumped by the gated hard-seam solve (FQ_DUMP_UV):
  prefix.mesh  V T, then V lines "x y z orig", then T lines "i j k"
  prefix.uv    V lines "u v"
  prefix.pairs np, then np lines "a0 b0 a1 b1 k orig_a orig_b"

Pipeline:
  1. Rasterize every cut triangle onto integer lattice points, mapping side1
     triangles into the side0 chart with x1 = R^k x0 + t.
  2. Propagate a chart transform per face (identity across ordinary edges,
     (R^k,t) across seam pairs) and read the deck (period) translations off
     the charted copies of each original vertex.
  3. Quotient the covered lattice points by the period translations.
  4. A cell (i,j) exists when its four (quotiented) corners are covered;
     report V, E, F, chi and the boundary loop count.

A torus should give chi = 0 with no boundary, a sphere chi = 2.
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


def lattice_basis(vectors):
    """A reduced Z-basis of the 2D integer lattice spanned by vectors."""
    def reduce_pair(b1, b2):
        while b2 != (0, 0):
            if b1[0] * b1[0] + b1[1] * b1[1] > b2[0] * b2[0] + b2[1] * b2[1]:
                b1, b2 = b2, b1
            den = b1[0] * b1[0] + b1[1] * b1[1]
            if den == 0:
                break
            mu = round((b1[0] * b2[0] + b1[1] * b2[1]) / den)
            if mu == 0:
                break
            b2 = (b2[0] - mu * b1[0], b2[1] - mu * b1[1])
        return b1, b2

    b1, b2 = (0, 0), (0, 0)
    for v in vectors:
        v = (int(v[0]), int(v[1]))
        if b1 == (0, 0):
            b1 = v
        elif b2 == (0, 0):
            b2 = v
        else:
            b1, b2 = reduce_pair(b1, b2)
            b2 = (b2[0] + v[0], b2[1] + v[1])
        b1, b2 = reduce_pair(b1, b2)
    out = [x for x in (b1, b2) if x != (0, 0)]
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


def rasterize(P, out):
    """Add integer points inside the 2D UV triangle P (3x2) to out."""
    lo = np.floor(P.min(axis=0)).astype(int)
    hi = np.ceil(P.max(axis=0)).astype(int)
    A = np.array([P[1] - P[0], P[2] - P[0]]).T
    if abs(np.linalg.det(A)) < 1e-14:
        return
    for ix in range(lo[0], hi[0] + 1):
        for iy in range(lo[1], hi[1] + 1):
            w = np.linalg.solve(A, np.array([ix, iy]) - P[0])
            b = (1 - w[0] - w[1], w[0], w[1])
            if min(b) >= -1e-7:
                out.add((ix, iy))


def main(prefix):
    xyz, orig, tris, uv, pairs = read_dump(prefix)
    # --- pair transforms: x_side1 = R^k x_side0 + t, t integer.
    pair_t = []
    edge_pair = {}
    for pi, (a0, b0, a1, b1, k, oa, ob) in enumerate(pairs):
        m0 = 0.5 * (uv[a0] + uv[b0])
        m1 = 0.5 * (uv[a1] + uv[b1])
        rx, ry = rot(k, m0[0], m0[1])
        tt = (round(m1[0] - rx), round(m1[1] - ry))
        pair_t.append(tt)
        edge_pair[(a0, b0)] = (k, tt, 0)
        edge_pair[(a1, b1)] = (k, tt, 1)
    # --- 1. rasterize, side1 triangles into the side0 chart.
    covered = set()
    centers = set()
    for t in tris:
        P = uv[t].copy()
        ktr, ttr, side = 0, (0, 0), 0
        for m in range(3):
            a, b = int(t[m]), int(t[(m + 1) % 3])
            if (a, b) in edge_pair:
                ktr, ttr, side = edge_pair[(a, b)]
                break
            if (b, a) in edge_pair:
                kk, tt, ss = edge_pair[(b, a)]
                ktr, ttr, side = (-kk) % 4, tt, 1 - ss
                break
        if side == 1:
            for v in range(3):
                P[v] = np.array(rot((-ktr) % 4, P[v][0] - ttr[0], P[v][1] - ttr[1]))
        rasterize(P, covered)
        rasterize(P - np.array([0.5, 0.5]), centers)
    # --- 2. chart transform per face via BFS; periods from orig copies.
    ftrans = {0: (0, 0.0, 0.0)}   # x_chart = R^m x_face + T
    eadj = defaultdict(list)
    for fi, t in enumerate(tris):
        for m in range(3):
            a, b = int(t[m]), int(t[(m + 1) % 3])
            eadj[(min(a, b), max(a, b))].append(fi)
    stack = [0]
    while stack:
        f = stack.pop()
        mf, Tfx, Tfy = ftrans[f]
        for m in range(3):
            a, b = int(tris[f][m]), int(tris[f][(m + 1) % 3])
            for g in eadj[(min(a, b), max(a, b))]:
                if g == f or g in ftrans:
                    continue
                if (a, b) in edge_pair:
                    k, tt, side = edge_pair[(a, b)]
                    if side == 0:   # f side0 -> g side1: x_g = R^k x_f + t
                        mg = (mf - k) % 4
                        rx, ry = rot(mg, tt[0], tt[1])
                        ftrans[g] = (mg, Tfx - rx, Tfy - ry)
                    else:           # f side1 -> g side0: x_f = R^k x_g + t
                        mg = (mf + k) % 4
                        rx, ry = rot(mf, tt[0], tt[1])
                        for qq in range(k):
                            rx, ry = -ry, rx
                        ftrans[g] = (mg, Tfx + rx, Tfy + ry)
                else:
                    ftrans[g] = (mf, Tfx, Tfy)
                stack.append(g)
    vface = defaultdict(list)
    for fi, t in enumerate(tris):
        for v in t:
            vface[int(v)].append(fi)
    copies = defaultdict(list)
    for v, fl in vface.items():
        f0 = fl[0]
        mf, Tfx, Tfy = ftrans[f0]
        x, y, = rot(mf, uv[v][0], uv[v][1])
        copies[int(orig[v])].append((round(x + Tfx), round(y + Tfy)))
    periods = set()
    for o, cs in copies.items():
        for i in range(len(cs)):
            for j in range(i + 1, len(cs)):
                d = (cs[j][0] - cs[i][0], cs[j][1] - cs[i][1])
                if d != (0, 0):
                    periods.add(d)
                    periods.add((-d[0], -d[1]))
    periods = lattice_basis(sorted(periods))
    # --- 3. quotient covered points by the periods.
    uf = UF()
    for p in covered:
        uf.find(p)
    for p in covered:
        for d in periods:
            q = (p[0] + d[0], p[1] + d[1])
            if q in covered:
                uf.union(p, q)
    # Full affine generators (R^k, t) and inverses: cone holonomy is a
    # rotation, which pure translations cannot close on the sphere.
    gens = []
    for (a0, b0, a1, b1, k, oa, ob), tt in zip(pairs, pair_t):
        gens.append((k, tt[0], tt[1]))
        rk = (-k) % 4
        rx, ry = rot(rk, tt[0], tt[1])
        gens.append((rk, -rx, -ry))
    for p in covered:
        for (k, tx, ty) in gens:
            rx, ry = rot(k, p[0], p[1])
            q = (int(round(rx + tx)), int(round(ry + ty)))
            if q in covered:
                uf.union(p, q)
    cset = set(uf.find(p) for p in covered)
    # --- 4. cells and topology.
    cells = []
    for ix, iy in cset:
        c = [(ix, iy), (ix + 1, iy), (ix + 1, iy + 1), (ix, iy + 1)]
        if all(uf.find(q) in cset for q in c):
            cells.append((ix, iy))
    # Close the cell set under the integer grid: a cell sharing an edge with
    # an existing cell is added when its remaining corners are covered. This
    # removes the staircase trimming of the rasterized boundary.
    cellset = set(cells)
    for _ in range(16):
        added = 0
        for (ix, iy) in list(cellset):
            for ddx, ddy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                nb = (ix + ddx, iy + ddy)
                if nb in cellset:
                    continue
                c = [(nb[0], nb[1]), (nb[0] + 1, nb[1]),
                     (nb[0] + 1, nb[1] + 1), (nb[0], nb[1] + 1)]
                if all(uf.find(q) in cset for q in c):
                    cellset.add(nb)
                    added += 1
        if not added:
            break
    # Quotient the cells themselves: two cells with the same canonical corner
    # cycle are one cell.
    canon_cells = {}
    for (ix, iy) in cellset:
        c = (uf.find((ix, iy)), uf.find((ix + 1, iy)),
             uf.find((ix + 1, iy + 1)), uf.find((ix, iy + 1)))
        if len(set(c)) < 4:
            continue
        key = min(tuple(c[i:] + c[:i]) for i in range(4))
        canon_cells[key] = c
    Vc, Ec = set(), set()
    for c in canon_cells.values():
        Vc.update(c)
        for k in range(4):
            a, b = c[k], c[(k + 1) % 4]
            Ec.add((a, b) if a < b else (b, a))
    print(f"closed cells {len(canon_cells)} V {len(Vc)} E {len(Ec)} "
          f"chi {len(Vc) - len(Ec) + len(canon_cells)}")
    Vset, Eset = set(), set()
    edge_use = defaultdict(int)
    for ix, iy in cells:
        c = [uf.find((ix, iy)), uf.find((ix + 1, iy)),
             uf.find((ix + 1, iy + 1)), uf.find((ix, iy + 1))]
        Vset.update(c)
        for k in range(4):
            a, b = c[k], c[(k + 1) % 4]
            e = (a, b) if a < b else (b, a)
            Eset.add(e)
            edge_use[e] += 1
    chi = len(Vset) - len(Eset) + len(cells)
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
    print(f"periods {periods}")
    print(f"covered {len(covered)} canonical {len(cset)} cells {len(cells)} "
          f"V {len(Vset)} E {len(Eset)} chi {chi}")
    print(f"boundary edges {bnd} over-used edges {over} boundary loops {loops}")
    return chi


if __name__ == "__main__":
    main(sys.argv[1])
