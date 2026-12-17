#!/usr/bin/env python3
"""Offline search over quad edge flips (simulated annealing) on a dumped quad mesh.

Reads an OBJ of quads (FQ_DUMP_QUADS) and searches for a configuration with
fewer irregular vertices (interior valence != 4) than the greedy flip pass
reaches, to decide whether a better acceptance rule is worth porting.

  python3 quad_flip_search.py mesh.obj [seconds] [seed]
"""
import math
import random
import sys
import time
from collections import defaultdict


def load(path):
    V, F = [], []
    for line in open(path):
        p = line.split()
        if not p:
            continue
        if p[0] == "v":
            V.append(tuple(map(float, p[1:4])))
        elif p[0] == "f":
            F.append([int(x.split("/")[0]) - 1 for x in p[1:]])
    return V, F


def edge_map(F):
    em = defaultdict(list)
    for fi, f in enumerate(F):
        for k in range(len(f)):
            a, b = f[k], f[(k + 1) % len(f)]
            em[(min(a, b), max(a, b))].append(fi)
    return em


def valences(F, nv):
    val = [0] * nv
    for e in edge_map(F):
        val[e[0]] += 1
        val[e[1]] += 1
    return val


def boundary(V, F):
    em = edge_map(F)
    b = set()
    for e, fs in em.items():
        if len(fs) == 1:
            b.add(e[0])
            b.add(e[1])
    return b


def irregular_count(F, nv, bnd):
    val = valences(F, nv)
    return sum(1 for v in range(nv) if v not in bnd and val[v] != 4 and val[v] > 0)


def try_flip(F, em, q1, q2, V):
    """Return the two new quads for the hexagon re-split with better shape, or None."""
    f1, f2 = F[q1], F[q2]
    if len(f1) != 4 or len(f2) != 4:
        return None
    shared = [e for e in em if q1 in em[e] and q2 in em[e]]
    if len(shared) != 1:
        return None  # only simple edge flips (one shared edge)
    e = shared[0]
    s0, s1 = e
    # order q1 as (s0, s1, x, y) up to rotation, q2 as (s1, s0, y2, x2)
    def rot_to(f, a, b):
        for i in range(4):
            if f[i] == a and f[(i + 1) % 4] == b:
                return f[i:] + f[:i]
        return None
    o1 = rot_to(f1, s0, s1)
    o2 = rot_to(f2, s1, s0)
    if o1 is None or o2 is None:
        return None
    # hexagon boundary in cyclic order after removing the shared edge:
    # q1=(s0,s1,a,b), q2=(s1,s0,c,d) -> a, b, s0, c, d, s1
    h = [o1[2], o1[3], s0, o2[2], o2[3], s1]
    # alternatives: split hexagon along a diagonal that is not the current one
    best = None
    for alt in (0, 1):
        if alt == 0:
            nq1 = [h[0], h[1], h[2], h[3]]
            nq2 = [h[3], h[4], h[5], h[0]]
            du, dv = h[0], h[3]
        else:
            nq1 = [h[1], h[2], h[3], h[4]]
            nq2 = [h[4], h[5], h[0], h[1]]
            du, dv = h[1], h[4]
        if du == dv:
            continue
        if (min(du, dv), max(du, dv)) in em:
            continue
        if len(set(nq1)) < 4 or len(set(nq2)) < 4:
            continue
        # area guard in 3D
        def area(q):
            a = V[q[0]]
            d1 = [V[q[2]][i] - a[i] for i in range(3)]
            d2 = [V[q[3]][i] - V[q[1]][i] for i in range(3)]
            cr = [d1[1] * d2[2] - d1[2] * d2[1], d1[2] * d2[0] - d1[0] * d2[2], d1[0] * d2[1] - d1[1] * d2[0]]
            return 0.5 * math.sqrt(sum(c * c for c in cr))
        if area(nq1) < 1e-12 or area(nq2) < 1e-12:
            continue
        best = (nq1, nq2)
    return best


def main(path, seconds=30.0, seed=1):
    random.seed(seed)
    V, F0 = load(path)
    nv = len(V)
    F = [list(q) for q in F0]
    bnd = boundary(V, F)
    cur = irregular_count(F, nv, bnd)
    best_irr = cur
    best_F = [list(q) for q in F]
    t_end = time.time() + seconds
    T0, T1 = 2.0, 0.05
    it = 0
    acc = 0
    while time.time() < t_end:
        it += 1
        frac = 1.0 - (t_end - time.time()) / seconds
        T = T0 * (T1 / T0) ** frac
        em = edge_map(F)
        q1, q2 = random.randrange(len(F)), random.randrange(len(F))
        if q1 == q2:
            continue
        res = try_flip(F, em, q1, q2, V)
        if not res:
            continue
        nq1, nq2 = res
        old1, old2 = F[q1], F[q2]
        F[q1], F[q2] = nq1, nq2
        new = irregular_count(F, nv, bnd)
        d = new - cur
        if d <= 0 or random.random() < math.exp(-d / max(T, 1e-9)):
            cur = new
            acc += 1
            if cur < best_irr:
                best_irr = cur
                best_F = [list(q) for q in F]
        else:
            F[q1], F[q2] = old1, old2
    print(f"start irr {irregular_count(F0, nv, bnd)}  best irr {best_irr}  "
          f"iterations {it} accepted {acc}")
    return best_irr


if __name__ == "__main__":
    main(sys.argv[1], float(sys.argv[2]) if len(sys.argv) > 2 else 30.0,
         int(sys.argv[3]) if len(sys.argv) > 3 else 1)
