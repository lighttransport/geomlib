#!/usr/bin/env python3
"""Generate small OBJ fixtures for tools/quad_compare.

Run from anywhere:
    python3 tools/quad_compare/fixtures/make_fixtures.py [outdir]

The generated meshes are plain text and intentionally small. No binary assets
are checked into the repository.
"""
import math
import os
import sys


def write_obj(path, verts, faces):
    with open(path, "w", encoding="utf-8") as f:
        for v in verts:
            f.write("v %.9g %.9g %.9g\n" % v)
        for face in faces:
            f.write("f " + " ".join(str(i + 1) for i in face) + "\n")


def sphere(nu=16, nr=7):
    verts = [(0.0, 1.0, 0.0)]
    for j in range(1, nr + 1):
        v = math.pi * j / (nr + 1)
        for i in range(nu):
            u = 2.0 * math.pi * i / nu
            verts.append((math.sin(v) * math.cos(u), math.cos(v),
                          math.sin(v) * math.sin(u)))
    verts.append((0.0, -1.0, 0.0))
    south = len(verts) - 1
    faces = []
    for i in range(nu):
        faces.append((0, 1 + i, 1 + (i + 1) % nu))
    for j in range(nr - 1):
        r0 = 1 + j * nu
        r1 = r0 + nu
        for i in range(nu):
            a, b = r0 + i, r0 + (i + 1) % nu
            c, d = r1 + i, r1 + (i + 1) % nu
            faces.append((a, c, b))
            faces.append((b, c, d))
    last = 1 + (nr - 1) * nu
    for i in range(nu):
        faces.append((last + i, south, last + (i + 1) % nu))
    return verts, faces


def torus(nu=16, nv=8, R=1.0, r=0.35):
    verts = []
    for i in range(nu):
        u = 2.0 * math.pi * i / nu
        for j in range(nv):
            v = 2.0 * math.pi * j / nv
            verts.append(((R + r * math.cos(v)) * math.cos(u),
                          r * math.sin(v),
                          (R + r * math.cos(v)) * math.sin(u)))
    faces = []
    for i in range(nu):
        for j in range(nv):
            a = i * nv + j
            b = ((i + 1) % nu) * nv + j
            c = i * nv + (j + 1) % nv
            d = ((i + 1) % nu) * nv + (j + 1) % nv
            faces.append((a, b, c))
            faces.append((b, d, c))
    return verts, faces


def cube():
    verts = [(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1),
             (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1)]
    quads = [(0, 3, 2, 1), (4, 5, 6, 7), (0, 1, 5, 4),
             (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)]
    faces = []
    for q in quads:
        faces.append((q[0], q[1], q[2]))
        faces.append((q[0], q[2], q[3]))
    return verts, faces


def main():
    outdir = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        os.path.dirname(os.path.abspath(__file__)), "out")
    os.makedirs(outdir, exist_ok=True)
    for name, (verts, faces) in {
        "sphere": sphere(),
        "torus": torus(),
        "cube": cube(),
    }.items():
        path = os.path.join(outdir, name + ".obj")
        write_obj(path, verts, faces)
        print("%s: %d vertices, %d triangles" % (path, len(verts), len(faces)))


if __name__ == "__main__":
    main()
