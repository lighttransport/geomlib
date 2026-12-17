#!/usr/bin/env python3
"""Exact integer-grid extraction prototype on the cut mesh (pullback form).

Unlike the earlier raster prototype (which rasterized the global UV image and
therefore fails when the UV map overlaps), this builds the cell complex as the
pullback of the integer grid onto the cut surface:

  - face pieces (triangle, unit cell) glued across mesh edges and seam pairs;
  - edge pieces (triangle, unit grid segment) glued the same way;
  - vertex pieces (triangle, integer lattice point) glued the same way.

V, E, F, chi and the vertex valence histogram are purely topological, so they
remain well-defined for a non-injective UV map as long as every triangle has
non-zero UV area. Seam transitions are used per pair (a0~a1, b0~b1,
x1 = R^k x0 + t); chart transforms are never propagated.
"""
import sys
from collections import Counter, defaultdict

import numpy as np

EPS = 1e-9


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


def rot(k, x, y):
    k = ((k % 4) + 4) % 4
    for _ in range(k):
        x, y = -y, x
    return x, y


def clip_poly_area(cell, P):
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


def clip_segment_to_tri(p, q, P):
    """Return the clipped segment (r,s) of p->q inside triangle P, or None."""
    # Parametric clipping of line against 3 half-planes.
    def c2(a, b):
        return a[0] * b[1] - a[1] * b[0]

    sign = 1.0 if c2(P[1] - P[0], P[2] - P[0]) >= 0 else -1.0
    t0, t1 = 0.0, 1.0
    d = q - p
    for m in range(3):
        A, B = P[m], P[(m + 1) % 3]
        e = B - A
        # inside: sign*c2(e, p + t d - A) >= 0
        a = sign * c2(e, d)
        b = sign * c2(e, p - A)
        if abs(a) < 1e-15:
            if b < -1e-12:
                return None
        elif a > 0:
            t0 = max(t0, -b / a)
        else:
            t1 = min(t1, -b / a)
        if t0 > t1 + 1e-12:
            return None
    t0 = max(t0, 0.0)
    t1 = min(t1, 1.0)
    if t1 - t0 < 1e-9:
        return None
    return p + t0 * d, p + t1 * d


def seg_seg_dist(a, b, c, d):
    """Minimum distance between segments ab and cd (2D)."""
    def pt_seg(p, x, y):
        d = y - x
        L = float(d @ d)
        if L < 1e-30:
            return float(np.linalg.norm(p - x))
        t = float((p - x) @ d) / L
        t = min(1.0, max(0.0, t))
        return float(np.linalg.norm(p - (x + t * d)))

    def orient(p, q, r):
        return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])

    o1, o2 = orient(a, b, c), orient(a, b, d)
    o3, o4 = orient(c, d, a), orient(c, d, b)
    if (o1 * o2 <= 1e-18) and (o3 * o4 <= 1e-18):
        return 0.0
    return min(pt_seg(a, c, d), pt_seg(b, c, d), pt_seg(c, a, b), pt_seg(d, a, b))


def point_in_tri_closed(p, P, tol=1e-7):
    def c2(a, b):
        return a[0] * b[1] - a[1] * b[0]

    s = 1.0 if c2(P[1] - P[0], P[2] - P[0]) >= 0 else -1.0
    for m in range(3):
        A, B = P[m], P[(m + 1) % 3]
        if s * c2(B - A, p - A) < -tol:
            return False
    return True


class DSU:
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


def transform_cell(c, k, t):
    ix, iy = c
    pts = [rot(k, ix, iy), rot(k, ix + 1, iy), rot(k, ix, iy + 1), rot(k, ix + 1, iy + 1)]
    xs = [p[0] + t[0] for p in pts]
    ys = [p[1] + t[1] for p in pts]
    return (int(round(min(xs))), int(round(min(ys))))


def transform_point(p, k, t):
    x, y = rot(k, p[0], p[1])
    return (int(round(x + t[0])), int(round(y + t[1])))


def transform_seg(s, k, t):
    a, b = s
    a2 = transform_point(a, k, t)
    b2 = transform_point(b, k, t)
    return (a2, b2) if a2 <= b2 else (b2, a2)


def main(prefix):
    xyz, orig, tris, uv, pairs = read_dump(prefix)
    T = len(tris)
    Vcut = len(uv)
    P = [uv[t] for t in tris]  # per triangle 3x2

    # mesh edge -> list of (tri, directed edge a->b)
    e2t = defaultdict(list)
    for ti, tri in enumerate(tris):
        for m in range(3):
            a, b = int(tri[m]), int(tri[(m + 1) % 3])
            e2t[(min(a, b), max(a, b))].append((ti, (a, b)))
    # seam pair lookup: directed boundary edge (a0,b0) -> (a1,b1,k,t, side)
    seam = {}
    for (a0, b0, a1, b1, k, oa, ob) in pairs:
        m0 = 0.5 * (uv[a0] + uv[b0])
        m1 = 0.5 * (uv[a1] + uv[b1])
        rx, ry = rot(k, m0[0], m0[1])
        tv = (int(round(m1[0] - rx)), int(round(m1[1] - ry)))
        # (a0,b0) is the CCW directed boundary edge; partner is (b1,a1)
        ik = (-k) % 4
        irx, iry = rot(ik, tv[0], tv[1])
        itv = (int(round(-irx)), int(round(-iry)))
        seam[(a0, b0)] = ((b1, a1), k, tv)
        seam[(b1, a1)] = ((a0, b0), ik, itv)

    # ---- face pieces (triangle, unit cell)
    face_pieces = {}  # (t, cell) -> True
    for ti in range(T):
        Pt = P[ti]
        lo = np.floor(Pt.min(axis=0)).astype(int)
        hi = np.ceil(Pt.max(axis=0)).astype(int)
        for ix in range(lo[0], hi[0] + 1):
            for iy in range(lo[1], hi[1] + 1):
                if clip_poly_area((ix, iy), Pt) > 1e-8:
                    face_pieces[(ti, (ix, iy))] = True

    # ---- edge pieces (triangle, unit grid segment)
    edge_pieces = {}  # (t, seg) -> True
    for ti in range(T):
        Pt = P[ti]
        lo = np.floor(Pt.min(axis=0)).astype(int)
        hi = np.ceil(Pt.max(axis=0)).astype(int)
        for ix in range(lo[0], hi[0] + 2):
            seg = ((ix, int(lo[1])), (ix, int(hi[1]) + 1))
            # handle each unit vertical segment in y range
            for iy in range(lo[1], hi[1] + 1):
                p = np.array([float(ix), float(iy)])
                q = np.array([float(ix), float(iy + 1)])
                if clip_segment_to_tri(p, q, Pt) is not None:
                    edge_pieces[(ti, ((ix, iy), (ix, iy + 1)))] = True
        for iy in range(lo[1], hi[1] + 2):
            for ix in range(lo[0], hi[0] + 1):
                p = np.array([float(ix), float(iy)])
                q = np.array([float(ix + 1), float(iy)])
                if clip_segment_to_tri(p, q, Pt) is not None:
                    seg = ((ix, iy), (ix + 1, iy))
                    edge_pieces[(ti, seg)] = True

    # ---- vertex pieces (triangle, integer point)
    vert_pieces = {}  # (t, point) -> True
    for ti in range(T):
        Pt = P[ti]
        lo = np.floor(Pt.min(axis=0)).astype(int)
        hi = np.ceil(Pt.max(axis=0)).astype(int)
        for ix in range(lo[0], hi[0] + 1):
            for iy in range(lo[1], hi[1] + 1):
                p = np.array([float(ix), float(iy)])
                if point_in_tri_closed(p, Pt):
                    vert_pieces[(ti, (ix, iy))] = True

    # ---- glue helper across mesh edges
    fd = DSU()
    ed = DSU()
    vd = DSU()
    for key in face_pieces:
        fd.find(key)
    for key in edge_pieces:
        ed.find(key)
    for key in vert_pieces:
        vd.find(key)

    dbg = Counter()
    for (u, v), entries in e2t.items():
        is_seam = len(entries) == 1
        if len(entries) == 2:
            (t1, d1), (t2, d2) = entries
            trans = None
            dbg['interior'] += 1
        elif is_seam:
            (t1, d1) = entries[0]
            if d1 not in seam:
                dbg['seam_not_in_lookup'] += 1
                continue
            (a2, b2), k, tv = seam[d1]
            # find partner triangle containing directed edge (a2,b2) or reversed
            partner = None
            for ekey, lst in [(None, None)]:
                pass
            # locate triangle with boundary edge a2->b2
            # build quick lookup: directed edge -> tri
            partner = None
            for t, tri in enumerate(tris):
                if t == t1:
                    continue
                for m in range(3):
                    if int(tri[m]) == a2 and int(tri[(m + 1) % 3]) == b2:
                        partner = t
                        break
                if partner is not None:
                    break
            if partner is None:
                dbg['no_partner'] += 1
                continue
            t2 = partner
            trans = (k, tv)
            dbg['seam'] += 1
        else:
            continue

        # UV endpoints of the shared edge in t1 coordinates.
        if trans is None:
            e_uv = (np.array(uv[u], float), np.array(uv[v], float))
        else:
            a0, b0 = d1
            e_uv = (np.array(uv[a0], float), np.array(uv[b0], float))

        # Map a piece in t1 coordinates to the partner triangle's coordinates.
        # For a seam pair x1 = R^k x0 + tv maps side0 (t1) to side1 (t2).
        if trans is not None:
            k, tv = trans

            def map_cell(c):
                return transform_cell(c, k, tv)

            def map_point(p):
                return transform_point(p, k, tv)

            def map_seg(s):
                return transform_seg(s, k, tv)
        else:
            def map_cell(c):
                return c

            def map_point(p):
                return p

            def map_seg(s):
                return s

        # edge segment in t1 coordinates (same for t2 transformed)
        ea, eb = e_uv
        # ---- face glue: cells positive on both sides touching edge interior
        cells1 = [(c) for (tt, c) in face_pieces if tt == t1]
        cells2 = [(c) for (tt, c) in face_pieces if tt == t2]
        set2 = set(cells2)
        for c in set1 if False else cells1:
            c2 = map_cell(c)
            if c2 not in set2:
                continue
            # does edge segment intersect interior of cell c on t1 side?
            box = (np.array([c[0], c[1]], float), np.array([c[0] + 1, c[1] + 1], float))
            # positive length intersection of e_uv with cell
            polyclip = clip_segment_to_rect(ea, eb, box)
            if polyclip is not None and polyclip > 1e-7:
                fd.union((t1, c), (t2, c2))

        # ---- edge glue: same unit grid segment positive and touching edge
        segs1 = [(s) for (tt, s) in edge_pieces if tt == t1]
        segs2 = set((s) for (tt, s) in edge_pieces if tt == t2)
        for s in segs1:
            s2 = map_seg(s)
            if s2 not in segs2:
                continue
            # does segment s touch shared edge e_uv?
            pa = np.array([s[0][0], s[0][1]], float)
            pb = np.array([s[1][0], s[1][1]], float)
            if seg_seg_dist(pa, pb, ea, eb) < 1e-6:
                ed.union((t1, s), (t2, s2))

        # ---- vertex glue: integer point on shared edge
        verts1 = [(p) for (tt, p) in vert_pieces if tt == t1]
        verts2 = set((p) for (tt, p) in vert_pieces if tt == t2)
        for p in verts1:
            p2 = map_point(p)
            if p2 not in verts2:
                continue
            pp = np.array([float(p[0]), float(p[1])])
            if point_on_seg(pp, ea, eb, tol=1e-6):
                vd.union((t1, p), (t2, p2))

    Vc = len({vd.find(k) for k in vert_pieces})
    Ec = len({ed.find(k) for k in edge_pieces})
    Fc = len({fd.find(k) for k in face_pieces})
    chi = Vc - Ec + Fc
    # valence: edge components incident to vertex components
    e2v = set()
    e2v_count = defaultdict(int)
    for (tt, s), _ in edge_pieces.items():
        eco = ed.find((tt, s))
        pts = []
        for p in s:
            if (tt, p) in vert_pieces:
                pts.append(vd.find((tt, p)))
        # unique incident vertex components of this edge piece
        for pv in set(pts):
            key = (eco, pv)
            if key not in e2v:
                e2v.add(key)
                e2v_count[pv] += 1
    # edge components that only touch one vertex count as loop incidence
    e_verts = defaultdict(set)
    for (eco, pv) in e2v:
        e_verts[eco].add(pv)
    for eco, vs in e_verts.items():
        if len(vs) == 1:
            pv = next(iter(vs))
            e2v_count[pv] += 1
    # real face incidence: for each edge piece, test the two sides of the
    # clipped segment midpoint for adjacent cell pieces in the same triangle.
    efaces = defaultdict(set)
    for (ti, s) in edge_pieces:
        Pt = P[ti]
        pa = np.array([s[0][0], s[0][1]], float)
        pb = np.array([s[1][0], s[1][1]], float)
        cl = clip_segment_to_tri(pa, pb, Pt)
        if cl is None:
            continue
        r, q = cl
        mid = 0.5 * (r + q)
        d = q - r
        L = float(np.linalg.norm(d))
        if L < 1e-12:
            continue
        nrm = np.array([-d[1], d[0]]) / L
        for sgn in (-1.0, 1.0):
            pt = mid + sgn * 1e-5 * nrm
            if point_in_tri_closed(pt, Pt):
                c = (int(np.floor(pt[0])), int(np.floor(pt[1])))
                if (ti, c) in face_pieces:
                    efaces[ed.find((ti, s))].add(fd.find((ti, c)))
    eface_hist = Counter(len(v) for v in efaces.values())
    # face degree via real incidence
    face_n_edges = defaultdict(set)
    for ei, fs in efaces.items():
        for fi in fs:
            face_n_edges[fi].add(ei)
    fedge_hist = Counter(len(v) for v in face_n_edges.values())
    fpieces_by_root = defaultdict(list)
    for (ti, c) in face_pieces:
        fpieces_by_root[fd.find((ti, c))].append((ti, c))
    fold_tris = set()
    for ti in range(T):
        Pt = P[ti]
        if (Pt[1][0] - Pt[0][0]) * (Pt[2][1] - Pt[0][1]) - (Pt[2][0] - Pt[0][0]) * (Pt[1][1] - Pt[0][1]) <= 0:
            fold_tris.add(ti)
    nf_by_fold = Counter()
    for fi, eis in face_n_edges.items():
        if len(eis) != 4:
            hasf = any(ti in fold_tris for ti, c in fpieces_by_root[fi])
            nf_by_fold[(len(eis), hasf)] += 1
    print(f"{prefix}: face_edge_hist={dict(fedge_hist)} eface_hist={dict(eface_hist)}")
    print(f"{prefix}: nonquad (deg, has_foldpiece)={dict(nf_by_fold)}")
    print(f"{prefix}: folded_triangles={len(fold_tris)}")
    # component breakdown over face adjacency via edge components
    fadj = defaultdict(set)
    for ei, fs in efaces.items():
        fs = list(fs)
        for i in range(len(fs)):
            for j in range(i + 1, len(fs)):
                fadj[fs[i]].add(fs[j]); fadj[fs[j]].add(fs[i])
    allf = {fd.find(k) for k in face_pieces}
    seen = set()
    comps = []
    for f0 in allf:
        if f0 in seen: continue
        st = [f0]; seen.add(f0); comp = set()
        while st:
            x = st.pop(); comp.add(x)
            for y in fadj[x]:
                if y not in seen: seen.add(y); st.append(y)
        fs = set(comp)
        es = {ei for ei, ff in efaces.items() if any(f in fs for f in ff)}
        vs = set()
        for ee in es:
            for (ti, ss) in edge_pieces:
                if ed.find((ti, ss)) == ee:
                    for pp in ss:
                        if (ti, pp) in vert_pieces:
                            vs.add(vd.find((ti, pp)))
        comps.append((len(fs), len(es), len(vs), len(vs) - len(es) + len(fs)))
    comps.sort(reverse=True)
    print(f"{prefix}: components (F,E,V,chi)={comps[:8]} ncomp={len(comps)}")
    isolated = Vc - len(e2v_count)
    hist = Counter(e2v_count.values())
    irregular = sum(n for d, n in hist.items() if d != 4)
    print(f"{prefix}: faces={len(face_pieces)} pieces -> F={Fc}; "
          f"edges={len(edge_pieces)} pieces -> E={Ec}; "
          f"verts={len(vert_pieces)} pieces -> V={Vc} (isolated={isolated})")
    print(f"{prefix}: chi={chi} valence_hist={dict(sorted(hist.items()))} irregular={irregular}")
    return chi


def clip_segment_to_rect(a, b, box):
    """Length of segment ab inside axis-aligned rectangle box (xmin,ymin)-(xmax,ymax)."""
    xmin, ymin = box[0]
    xmax, ymax = box[1]
    lo, hi = 0.0, 1.0
    d = b - a
    for p0, q0, mn, mx in ((a[0], d[0], xmin, xmax), (a[1], d[1], ymin, ymax)):
        if abs(q0) < 1e-15:
            if p0 < mn - 1e-12 or p0 > mx + 1e-12:
                return None
        else:
            t1 = (mn - p0) / q0
            t2 = (mx - p0) / q0
            if t1 > t2:
                t1, t2 = t2, t1
            lo = max(lo, t1)
            hi = min(hi, t2)
            if lo > hi + 1e-12:
                return None
    lo = max(lo, 0.0)
    hi = min(hi, 1.0)
    if hi <= lo:
        return 0.0
    return hi - lo


def point_on_seg(p, a, b, tol=1e-7):
    d = b - a
    L = float(d @ d)
    if L < 1e-30:
        return float(np.linalg.norm(p - a)) <= tol
    t = float((p - a) @ d) / L
    if t < -tol or t > 1 + tol:
        return False
    proj = a + min(1.0, max(0.0, t)) * d
    return float(np.linalg.norm(p - proj)) <= tol


if __name__ == "__main__":
    main(sys.argv[1])
