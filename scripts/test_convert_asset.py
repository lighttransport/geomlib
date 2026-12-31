#!/usr/bin/env python3
"""Tests of convert_asset.py on small files built in memory."""

import io
import json
import math
import os
import struct
import subprocess
import sys
import tempfile
import unittest

import convert_asset as c

QUAD = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)]


def text(asset):
    out = io.StringIO()
    c.write_text(asset, out)
    return out.getvalue()


def ply(kind, properties, rows, faces=None, eol="\n"):
    head = ["ply", "format %s 1.0" % kind, "comment made by a test", "element vertex %d" % len(rows)]
    head += ["property %s %s" % (t, n) for t, n in properties]
    if faces is not None:
        head += ["element face %d" % len(faces), "property uchar flag", "property list uchar int vertex_indices"]
    data = (eol.join(head + ["end_header"]) + eol).encode()
    if kind == "ascii":
        lines = [" ".join(map(str, r)) for r in rows]
        lines += ["7 %d %s" % (len(f), " ".join(map(str, f))) for f in faces or []]
        return data + ("\n".join(lines) + "\n").encode()
    order = "<" if "little" in kind else ">"
    for r in rows:
        data += struct.pack(order + "".join(c.PLY_TYPES[t] for t, _ in properties), *r)
    for f in faces or []:
        data += struct.pack("%sBB%di" % (order, len(f)), 7, len(f), *f)
    return data


XYZ = [("float", "x"), ("float", "y"), ("float", "z")]
KINDS = ("ascii", "binary_little_endian", "binary_big_endian")


class Ply(unittest.TestCase):
    def test_mesh(self):
        for kind in KINDS:
            for eol in ("\n", "\r\n"):
                a = c.convert(ply(kind, XYZ, QUAD, [(0, 1, 2, 3), (0, 2, 1)], eol))
                self.assertEqual(a.points, [tuple(map(float, p)) for p in QUAD])
                self.assertEqual(a.faces, [(0, 1, 2), (0, 2, 3), (0, 2, 1)])
        self.assertIn("f 1 2 3\n", text(a))

    def test_points(self):
        properties = XYZ + [("float", "nx"), ("float", "ny"), ("float", "nz"),
                            ("uchar", "red"), ("uchar", "green"), ("uchar", "blue")]
        rows = [(1, 2, 3, 0, 0, 1, 255, 0, 51), (4, 5, 6, 0, 1, 0, 0, 255, 0)]
        for kind in KINDS:
            t = text(c.convert(ply(kind, properties, rows)))
            self.assertEqual(t, "v 1 2 3 1 0 0.2\nv 4 5 6 0 1 0\nvn 0 0 1\nvn 0 1 0\n")

    def test_not_finite(self):
        a = c.convert(ply(KINDS[1], XYZ, [(1, 2, 3), (math.nan, 0, 0)]))
        self.assertEqual((len(a.points), a.dropped), (1, 1))
        with self.assertRaises(c.ConvertError):
            c.convert(ply(KINDS[1], XYZ, [(1, 2, 3), (math.nan, 0, 0), (0, 0, 0)], [(0, 1, 2)]))

    def test_splats(self):
        names = ["f_dc_0", "f_dc_1", "f_dc_2", "f_rest_0", "opacity", "scale_0", "scale_1", "scale_2",
                 "rot_0", "rot_1", "rot_2", "rot_3"]
        properties = XYZ + [("float", n) for n in names]
        row = (1, 2, 3, 0, 1, -9, 5, 0, math.log(0.5), 0, math.log(2), 2, 0, 0, 0)
        for kind in KINDS:
            a = c.convert(ply(kind, properties, [row, row[:-4] + (0, 0, 0, 0), row[:8] + (1e30,) + row[9:]]))
            self.assertEqual((len(a.splats), a.dropped), (1, 2))
            want = [1, 2, 3, 0.5, 1, 2, 1, 0, 0, 0, 0.5, 0.5, 0.5 + c.SH_C0, 0]
            for x, y in zip(a.splats[0], want):
                self.assertAlmostEqual(x, y, 5)
        self.assertTrue(text(a).startswith("# splats\n"))
        self.assertEqual(len(text(a).splitlines()[2].split()), 14)

    def test_broken(self):
        for kind in KINDS:
            whole = ply(kind, XYZ, QUAD, [(0, 1, 2)])
            for end in (2, 30, len(whole) - 5, len(whole) - 30):
                with self.assertRaises(c.ConvertError):
                    c.convert(whole[:end])
            for face in ((0, 1, 4), (0, -1, 2)):
                with self.assertRaises(c.ConvertError):
                    c.convert(ply(kind, XYZ, QUAD, [face]))
        for data in (b"", b"solid x", ply("ascii", [("float", "x")], [(1,)]), ply("odd", XYZ, []),
                     ply("ascii", XYZ, [("a", 1, 2)])):
            with self.assertRaises(c.ConvertError):
                c.convert(data)


class Builder:
    def __init__(self):
        self.bin, self.json = b"", {"asset": {"version": "2.0"}, "bufferViews": [], "accessors": []}

    def view(self, data, stride=None):
        self.bin += b"\0" * (-len(self.bin) % 4)
        v = {"buffer": 0, "byteOffset": len(self.bin), "byteLength": len(data)}
        if stride:
            v["byteStride"] = stride
        self.bin += data
        self.json["bufferViews"].append(v)
        return len(self.json["bufferViews"]) - 1

    def accessor(self, rows, component=5126, pad=0, **more):
        code = c.COMPONENTS[component][0]
        data = b"".join(struct.pack("<%d%s" % (len(r), code), *r) + b"\0" * pad for r in rows)
        size = struct.calcsize("<%d%s" % (len(rows[0]), code))
        a = {"bufferView": self.view(data, size + pad if pad else None), "componentType": component,
             "count": len(rows), "type": [None, "SCALAR", "VEC2", "VEC3", "VEC4"][len(rows[0])], **more}
        self.json["accessors"].append(a)
        return len(self.json["accessors"]) - 1

    def scene(self, primitives, nodes=None):
        self.json["meshes"] = [{"primitives": primitives}]
        self.json["nodes"] = nodes or [{"mesh": 0}]
        self.json["scenes"] = [{"nodes": [0]}]
        return self

    def data(self):
        self.json["buffers"] = [{"byteLength": len(self.bin)}]
        j = json.dumps(self.json).encode()
        j += b" " * (-len(j) % 4)
        b = self.bin + b"\0" * (-len(self.bin) % 4)
        body = struct.pack("<I4s", len(j), b"JSON") + j + struct.pack("<I4s", len(b), b"BIN\0") + b
        return b"glTF" + struct.pack("<II", 2, 12 + len(body)) + body


class GlbFiles(unittest.TestCase):
    def test_indices(self):
        for component in (5121, 5123, 5125, None):
            b = Builder()
            corners = [0, 1, 2, 0, 2, 3]
            rows = QUAD if component else [QUAD[i] for i in corners]
            p = {"attributes": {"POSITION": b.accessor(rows, pad=8)}}
            if component:
                p["indices"] = b.accessor([(i,) for i in corners], component)
            a = c.convert(b.scene([p]).data())
            got = [tuple(a.points[i] for i in f) for f in a.faces]
            self.assertEqual(got, [(QUAD[0], QUAD[1], QUAD[2]), (QUAD[0], QUAD[2], QUAD[3])])

    def test_strip_and_fan(self):
        for mode, order in ((5, [0, 1, 3, 2]), (6, [0, 1, 2, 3])):
            b = Builder()
            p = {"mode": mode, "attributes": {"POSITION": b.accessor([QUAD[i] for i in order])}}
            a = c.convert(b.scene([p]).data())
            self.assertEqual(len(a.faces), 2)
            for f in a.faces:   # all face up
                x, y, z = (a.points[i] for i in f)
                self.assertGreater((y[0] - x[0]) * (z[1] - x[1]) - (y[1] - x[1]) * (z[0] - x[0]), 0)

    def test_transforms(self):
        b = Builder()
        p = {"attributes": {"POSITION": b.accessor(QUAD), "NORMAL": b.accessor([(0, 0, 1)] * 4)},
             "indices": b.accessor([(0,), (1,), (2,)], 5123)}
        half = math.sqrt(0.5)
        nodes = [{"translation": [10, 0, 0], "children": [1, 2]},
                 {"mesh": 0, "rotation": [0, 0, half, half], "scale": [2, 1, 1]},
                 {"mesh": 0, "matrix": [-1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 5, 1]}]
        a = c.convert(b.scene([p], nodes).data())
        for x, y in zip(a.points[1] + a.points[5], (10, 2, 0, 9, 0, 5)):
            self.assertAlmostEqual(x, y)
        self.assertEqual(a.faces, [(0, 1, 2), (4, 6, 5)])   # the mirrored one turns
        for n in a.normals:
            self.assertGreater(n[2], 0)

    def test_sparse_color_uv(self):
        b = Builder()
        position = b.accessor(QUAD)
        b.json["accessors"][position]["sparse"] = {
            "count": 1, "indices": {"bufferView": b.view(struct.pack("<H", 2)), "componentType": 5123},
            "values": {"bufferView": b.view(struct.pack("<3f", 5, 6, 7))}}
        plain = {"mode": 0, "attributes": {"POSITION": b.accessor(QUAD)}}
        p = {"attributes": {"POSITION": position,
                            "COLOR_0": b.accessor([(255, 0, 51, 255)] * 4, 5121, normalized=True),
                            "TEXCOORD_0": b.accessor([(0.25, 0.25)] * 4)},
             "indices": b.accessor([(0,), (1,), (2,)], 5121)}
        a = c.convert(b.scene([plain, p]).data())
        self.assertEqual(a.points[6], (5, 6, 7))
        self.assertEqual(a.colors, [(1, 1, 1)] * 4 + [(1, 0, 0.2)] * 4)
        self.assertEqual(a.uvs[7], (0.25, 0.75))
        self.assertIn("f 5/5 6/6 7/7\n", text(a))

    def test_points_and_image(self):
        b = Builder()
        b.scene([{"mode": 0, "attributes": {"POSITION": b.accessor(QUAD)}}])
        b.json["images"] = [{"bufferView": b.view(b"picture"), "mimeType": "image/png"}]
        with tempfile.TemporaryDirectory() as d:
            source, target = os.path.join(d, "a.glb"), os.path.join(d, "a.obj")
            with open(source, "wb") as f:
                f.write(b.data())
            script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "convert_asset.py")
            run = subprocess.run([sys.executable, script, source, target], capture_output=True, text=True)
            self.assertEqual((run.returncode, run.stdout), (0, "4 points, 1 images\n"))
            with open(os.path.join(d, "a_image0.png"), "rb") as f:
                self.assertEqual(f.read(), b"picture")
            with open(source, "wb") as f:
                f.write(b.data()[:100])
            run = subprocess.run([sys.executable, script, source, os.path.join(d, "b.obj")], capture_output=True)
            self.assertEqual(run.returncode, 1)
            self.assertEqual(sorted(os.listdir(d)), ["a.glb", "a.obj", "a_image0.png"])

    def test_broken(self):
        def good():
            b = Builder()
            return b.scene([{"attributes": {"POSITION": b.accessor(QUAD)},
                             "indices": b.accessor([(0,), (1,), (2,)], 5123)}])

        def refuse(change):
            b = good()
            change(b.json)
            with self.assertRaises(c.ConvertError):
                c.convert(b.data())

        whole = good().data()
        for end in range(4, len(whole), 7):
            with self.assertRaises(c.ConvertError):
                c.convert(whole[:end])
        refuse(lambda j: j.update(extensionsRequired=["KHR_draco_mesh_compression"]))
        refuse(lambda j: j["meshes"][0]["primitives"][0].update(extensions={"KHR_draco_mesh_compression": {}}))
        refuse(lambda j: j["accessors"][0].update(count=5))
        refuse(lambda j: j["accessors"][0].update(count=2))
        refuse(lambda j: j["accessors"][0].update(bufferView=9))
        refuse(lambda j: j["bufferViews"][0].update(byteLength=10 ** 9))
        refuse(lambda j: j["nodes"][0].update(children=[0]))
        refuse(lambda j: j["nodes"][0].pop("mesh"))


if __name__ == "__main__":
    unittest.main()
