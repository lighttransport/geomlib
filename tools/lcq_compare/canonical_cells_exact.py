#!/usr/bin/env python3
"""Exact integer-grid cell extraction prototype (offline, validation form).

Reads a prefix dumped by the gated hard-seam solve (FQ_DUMP_UV):
  prefix.mesh  V T, then V lines "x y z orig", then T lines "i j k"
  prefix.uv    V lines "u v"
  prefix.pairs np, then np lines "a0 b0 a1 b1 k orig_a orig_b"

The integer-grid arrangement of the cut mesh (a disk) is rasterized: cells
are the unit squares intersecting the UV image, vertices their lattice
corners and edges their unit edges. Its Euler characteristic is chi_arr.
The seam pairs identify boundary vertices (a0~a1, b0~b1) and boundary
edges (one pair per seam edge), so the quotient surface has

    chi = chi_arr - (boundary occurrences - classes) + edge pairs.

The script prints both numbers. Acceptance (the P5 extraction criterion):
torus chi=0, sphere chi=2 on the FQ_DUMP_UV dumps.
"""
import sys
from collections import Counter, defaultdict

import numpy as np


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
        pairs = [tuple(map(int, fh.readline().split())) for _ in range(n)]
    return xyz, orig, tris, uv, pairs


def clip_area(cell, P):
    """Area of the unit square at `cell` clipped to triangle P (3x2)."""
    poly = [np.array([cell[0], cell[1]], float), np.array([cell[0] + 1, cell[1]], float),
            np.array([cell[0] + 1, cell[1] + 1], float), np.array([cell[0], cell[1] + 1], float)]

    def c2(a, b):
        return a[0] * b[1] - a[1] * b[0]

    sign = 1.0 if c2(P[1] - P[0], P[2] - P[0]) >= 0 else -1.0
    for m in range(3):
        A, B = P[m], P[(m + 1) % 3]
        e = B - A
        out = []
        n = len(poly)
        for i in range(n):
            pc, pn = poly[i], poly[(i + 1) % n]
            fc, fn = sign * c2(e, pc - A), sign * c2(e, pn - A)
            if fc >= -1e-12:
                out.append(pc)
            if (fc > 1e-12 and fn < -1e-12) or (fc < -1e-12 and fn > 1e-12):
                t = fc / (fc - fn)
                out.append(pc + t * (pn - pc))
        poly = out
        if len(poly) < 3:
            return 0.0
    ar = 0.0
    for i in range(len(poly)):
        a, b = poly[i], poly[(i + 1) % len(poly)]
        ar += a[0] * b[1] - b[0] * a[1]
    return 0.5 * abs(ar)


def main(prefix):
    xyz, orig, tris, uv, pairs = read_dump(prefix)
    V = len(xyz)
    # --- arrangement of the integer grid on the disk
    cells = set()
    for t in tris:
        P = uv[t]
        lo = np.floor(P.min(axis=0)).astype(int)
        hi = np.ceil(P.max(axis=0)).astype(int)
        for ix in range(lo[0], hi[0] + 1):
            for iy in range(lo[1], hi[1] + 1):
                if clip_area((ix, iy), P) > 1e-9:
                    cells.add((ix, iy))
    verts, edges = set(), set()
    for (ix, iy) in cells:
        for c in ((ix, iy), (ix + 1, iy), (ix + 1, iy + 1), (ix, iy + 1)):
            verts.add(c)
        for a, b in (((ix, iy), (ix + 1, iy)), ((ix + 1, iy), (ix + 1, iy + 1)),
                     ((ix + 1, iy + 1), (ix, iy + 1)), ((ix, iy + 1), (ix, iy))):
            edges.add((a, b) if a < b else (b, a))
    chi_arr = len(verts) - len(edges) + len(cells)
    # --- seam pairing of the cut boundary (a0~a1, b0~b1 per pair)
    ec = Counter()
    for t in tris:
        for m in range(3):
            a, b = int(t[m]), int(t[(m + 1) % 3])
            ec[(min(a, b), max(a, b))] += 1
    occ = set()
    for (a, b), n in ec.items():
        if n == 1:
            occ.add(a)
            occ.add(b)
    par = list(range(V))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x

    for (a0, b0, a1, b1, k, oa, ob) in pairs:
        for va, vb in ((a0, a1), (b0, b1)):
            ra, rb = find(va), find(vb)
            if ra != rb:
                par[rb] = ra
    classes = len({find(v) for v in occ})
    vp = len(occ) - classes
    ep = len(pairs)
    chi = chi_arr - vp + ep
    print(f"{prefix}: arrangement V={len(verts)} E={len(edges)} F={len(cells)} "
          f"chi_arr={chi_arr}")
    print(f"{prefix}: boundary occurrences={len(occ)} classes={classes} vp={vp} ep={ep} "
          f"chi_quotient={chi}")
    return chi


if __name__ == "__main__":
    main(sys.argv[1])
