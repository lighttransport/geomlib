#!/usr/bin/env python3
"""Convert PLY and GLB files to text that geomlib tools read. Standard library only.

    convert_asset.py input.ply|input.glb output

Meshes become OBJ (v x y z [r g b], vt, f). Points become OBJ without faces (v x y z [r g b],
vn). Gaussian splats become a table with one splat per line, behind a line "# splats":

    x y z  sx sy sz  qw qx qy qz  opacity  r g b

with scales as lengths, unit quaternions, and opacity and color from 0 to 1. Images inside a
GLB are written next to the output, unchanged.
"""

import base64
import json
import math
import os
import re
import struct
import sys

SH_C0 = 0.28209479177387814  # constant spherical harmonic


class ConvertError(Exception):
    pass


class Asset:
    """points: (x, y, z). The other lists are empty or as long as points."""

    def __init__(self):
        self.points, self.normals, self.colors, self.uvs = [], [], [], []
        self.faces = []      # (a, b, c)
        self.splats = []     # rows of the table
        self.images = []     # (extension, bytes)
        self.dropped = 0     # points or splats that were not finite


# ------------------------------------------------------------------------------- PLY

PLY_TYPES = {
    "char": "b", "int8": "b", "uchar": "B", "uint8": "B", "short": "h", "int16": "h",
    "ushort": "H", "uint16": "H", "int": "i", "int32": "i", "uint": "I", "uint32": "I",
    "float": "f", "float32": "f", "double": "d", "float64": "d",
}
FULL_SCALE = {"B": 255.0, "H": 65535.0}


def ply_header(data):
    match = re.search(rb"(?:^|\n)end_header[ \t]*\r?\n", data)
    if not data.startswith(b"ply") or not match:
        raise ConvertError("not a PLY file, or its header is cut off")
    kind, elements = None, []
    for line in data[:match.start()].decode("latin-1").splitlines()[1:]:
        words = line.split()
        if not words or words[0] in ("comment", "obj_info"):
            continue
        try:
            if words[0] == "format":
                kind = words[1]
            elif words[0] == "element":
                elements.append((words[1], int(words[2]), []))
            elif words[0] == "property" and words[1] == "list":
                elements[-1][2].append((words[4], PLY_TYPES[words[3]], PLY_TYPES[words[2]]))
            elif words[0] == "property":
                elements[-1][2].append((words[2], PLY_TYPES[words[1]], None))
            else:
                raise ValueError
        except (IndexError, KeyError, ValueError):
            raise ConvertError("bad PLY header line: " + line) from None
    if kind not in ("ascii", "binary_little_endian", "binary_big_endian"):
        raise ConvertError("unknown PLY format: %s" % kind)
    if any(count < 0 for _, count, _ in elements):
        raise ConvertError("negative element count")
    return kind, elements, match.end()


class Rows:
    """Rows of a fixed layout, unpacked only while they are read."""

    def __init__(self, layout, data):
        self.layout, self.data = layout, data

    def __len__(self):
        return len(self.data) // self.layout.size if self.layout.size else 0

    def __iter__(self):
        return self.layout.iter_unpack(self.data) if self.layout.size else iter(())


def ply_rows(data):
    """Yield (element name, properties, rows). A list property is a tuple within its row."""
    kind, elements, at = ply_header(data)
    cut = ConvertError("the PLY data is cut off")
    if kind == "ascii":
        words = iter(data[at:].split())
        for name, count, properties in elements:
            rows = []
            try:
                for _ in range(count):
                    row = []
                    for _, code, length in properties:
                        read = float if code in "fd" else int
                        if length:
                            row.append(tuple(read(next(words)) for _ in range(int(next(words)))))
                        else:
                            row.append(read(next(words)))
                    rows.append(row)
            except (StopIteration, RuntimeError):
                raise cut from None
            except ValueError:
                raise ConvertError("bad number in the PLY data") from None
            yield name, properties, rows
        return
    order = "<" if kind == "binary_little_endian" else ">"
    for name, count, properties in elements:
        if not any(length for _, _, length in properties):
            layout = struct.Struct(order + "".join(code for _, code, _ in properties))
            end = at + layout.size * count
            if end > len(data):
                raise cut
            rows = Rows(layout, memoryview(data)[at:end])
            at = end
        else:
            rows = []
            try:
                for _ in range(count):
                    row = []
                    for _, code, length in properties:
                        n = 1
                        if length:
                            n = struct.unpack_from(order + length, data, at)[0]
                            at += struct.calcsize(order + length)
                            if n < 0:
                                raise ConvertError("negative list length")
                        layout = "%s%d%s" % (order, n, code)
                        values = struct.unpack_from(layout, data, at)
                        at += struct.calcsize(layout)
                        row.append(values if length else values[0])
                    rows.append(row)
            except struct.error:
                raise cut from None
        yield name, properties, rows


def finite(values):
    return all(map(math.isfinite, values))


def sigmoid(x):
    return 1.0 / (1.0 + math.exp(-x)) if x >= 0 else math.exp(x) / (1.0 + math.exp(x))


def read_ply(data):
    asset, strips = Asset(), False
    for name, properties, rows in ply_rows(data):
        column = {p[0]: i for i, p in enumerate(properties) if not p[2]}
        code = {p[0]: p[1] for p in properties}

        def columns(*names):
            return [column[n] for n in names] if all(n in column for n in names) else None

        if name == "vertex":
            position = columns("x", "y", "z")
            if not position:
                raise ConvertError("the vertices have no position")
            scale = columns("scale_0", "scale_1", "scale_2")
            turn = columns("rot_0", "rot_1", "rot_2", "rot_3")
            if scale and turn and "opacity" in column:
                read_splats(asset, rows, position, scale, turn, column["opacity"],
                            columns("f_dc_0", "f_dc_1", "f_dc_2"))
                return asset
            normal = columns("nx", "ny", "nz")
            names = next((n for n in (("red", "green", "blue"), ("r", "g", "b"),
                                      ("diffuse_red", "diffuse_green", "diffuse_blue"))
                          if columns(*n)), None)
            color = columns(*names) if names else None
            full = FULL_SCALE.get(code[names[0]], 1.0) if names else 1.0
            uv = columns("s", "t") or columns("u", "v") or columns("texture_u", "texture_v")
            asset.points = [tuple(row[i] for i in position) for row in rows]
            if normal:
                asset.normals = [tuple(row[i] for i in normal) for row in rows]
            if color:
                asset.colors = [tuple(row[i] / full for i in color) for row in rows]
            if uv:
                asset.uvs = [tuple(row[i] for i in uv) for row in rows]
        elif name == "face":
            at = next((i for i, p in enumerate(properties)
                       if p[2] and p[0] in ("vertex_indices", "vertex_index")), None)
            if at is None:
                raise ConvertError("the faces have no vertex list")
            for row in rows:
                f = row[at]
                asset.faces.extend((f[0], f[k], f[k + 1]) for k in range(1, len(f) - 1))
        elif name == "tristrips" and rows:
            strips = True
    if strips and not asset.faces:
        raise ConvertError("PLY triangle strips are not supported")
    return asset


def read_splats(asset, rows, position, scale, turn, opacity, color):
    for row in rows:
        try:
            p = [row[i] for i in position]
            s = [math.exp(row[i]) for i in scale]
            q = [row[i] for i in turn]
            c = [min(max(0.5 + SH_C0 * row[i], 0.0), 1.0) for i in color] if color else [0.5] * 3
            length = math.sqrt(sum(x * x for x in q))
            values = p + s + [x / length for x in q] + [sigmoid(row[opacity])] + c
        except (OverflowError, ZeroDivisionError):
            asset.dropped += 1
            continue
        if finite(values):
            asset.splats.append(values)
        else:
            asset.dropped += 1


# ------------------------------------------------------------------------------- GLB

COMPONENTS = {5120: ("b", 127.0), 5121: ("B", 255.0), 5122: ("h", 32767.0),
              5123: ("H", 65535.0), 5125: ("I", 4294967295.0), 5126: ("f", 1.0)}
WIDTHS = {"SCALAR": 1, "VEC2": 2, "VEC3": 3, "VEC4": 4}
UNREADABLE = ("KHR_draco_mesh_compression", "EXT_meshopt_compression",
              "KHR_meshopt_compression")


class Glb:
    def __init__(self, data):
        if len(data) < 20 or data[:4] != b"glTF":
            raise ConvertError("not a GLB file")
        version, length = struct.unpack_from("<II", data, 4)
        if version != 2:
            raise ConvertError("GLB version %d is not supported" % version)
        if length > len(data):
            raise ConvertError("the GLB file is cut off")
        chunks, at = {}, 12
        while at + 8 <= length:
            size, kind = struct.unpack_from("<I4s", data, at)
            if at + 8 + size > length:
                raise ConvertError("the GLB file is cut off")
            chunks.setdefault(kind, data[at + 8:at + 8 + size])
            at += 8 + size
        try:
            self.json = json.loads(chunks[b"JSON"].decode("utf-8"))
        except (KeyError, ValueError):
            raise ConvertError("the GLB file has no readable JSON") from None
        for name in self.json.get("extensionsRequired", []):
            if name in UNREADABLE:
                raise ConvertError("%s is not supported: export without compression" % name)
        self.buffers = []
        for i, buffer in enumerate(self.json.get("buffers", [])):
            uri = buffer.get("uri")
            if uri is None and i == 0 and b"BIN\0" in chunks:
                self.buffers.append(chunks[b"BIN\0"])
            elif uri and uri.startswith("data:") and ";base64," in uri[:200]:
                self.buffers.append(base64.b64decode(uri.split(",", 1)[1]))
            else:
                raise ConvertError("the GLB file refers to data outside of it")

    def view(self, index):
        v = self.json["bufferViews"][index]
        start, size = v.get("byteOffset", 0), v["byteLength"]
        data = self.buffers[v["buffer"]]
        if start < 0 or size < 0 or start + size > len(data):
            raise ConvertError("a GLB buffer view is out of range")
        return data[start:start + size], v.get("byteStride")

    def elements(self, view, offset, kind, width, count):
        code, _ = COMPONENTS[kind]
        layout = struct.Struct("<%d%s" % (width, code))
        data, stride = self.view(view)
        stride = stride or layout.size
        if offset < 0 or stride < layout.size or (count and offset + stride * (count - 1) + layout.size > len(data)):
            raise ConvertError("a GLB accessor is out of range")
        return [layout.unpack_from(data, offset + stride * i) for i in range(count)]

    def accessor(self, index):
        a = self.json["accessors"][index]
        kind, width, count = a["componentType"], WIDTHS[a["type"]], a["count"]
        if "bufferView" in a:
            rows = self.elements(a["bufferView"], a.get("byteOffset", 0), kind, width, count)
        else:
            rows = [(0,) * width] * count
        if "sparse" in a:
            s = a["sparse"]
            where = self.elements(s["indices"]["bufferView"], s["indices"].get("byteOffset", 0),
                                  s["indices"]["componentType"], 1, s["count"])
            what = self.elements(s["values"]["bufferView"], s["values"].get("byteOffset", 0),
                                 kind, width, s["count"])
            for (i,), row in zip(where, what):
                rows[i] = row
        if a.get("normalized"):
            full = COMPONENTS[kind][1]
            rows = [tuple(max(x / full, -1.0) for x in row) for row in rows]
        return rows


def node_matrix(node):
    """Three rows of four."""
    if "matrix" in node:
        m = node["matrix"]
        return [[m[r + 4 * c] for c in range(4)] for r in range(3)]
    t, s = node.get("translation", (0, 0, 0)), node.get("scale", (1, 1, 1))
    x, y, z, w = node.get("rotation", (0, 0, 0, 1))
    r = ((1 - 2 * (y * y + z * z), 2 * (x * y - w * z), 2 * (x * z + w * y)),
         (2 * (x * y + w * z), 1 - 2 * (x * x + z * z), 2 * (y * z - w * x)),
         (2 * (x * z - w * y), 2 * (y * z + w * x), 1 - 2 * (x * x + y * y)))
    return [[r[i][k] * s[k] for k in range(3)] + [t[i]] for i in range(3)]


def multiply(a, b):
    return [[sum(a[i][k] * b[k][j] for k in range(3)) + (a[i][3] if j == 3 else 0)
             for j in range(4)] for i in range(3)]


def cofactors(m):
    """Moves normals, up to their length, also under mirroring."""
    return [[m[(i + 1) % 3][(j + 1) % 3] * m[(i + 2) % 3][(j + 2) % 3] -
             m[(i + 1) % 3][(j + 2) % 3] * m[(i + 2) % 3][(j + 1) % 3] for j in range(3)]
            for i in range(3)]


def triangles(mode, corners):
    if mode == 4:
        return [tuple(corners[i:i + 3]) for i in range(0, len(corners) - 2, 3)]
    if mode == 5:
        return [(corners[i], corners[i + 1 + i % 2], corners[i + 2 - i % 2])
                for i in range(len(corners) - 2)]
    return [(corners[0], corners[i], corners[i + 1]) for i in range(1, len(corners) - 1)]


def add_primitive(glb, asset, primitive, matrix):
    for name in UNREADABLE:
        if name in primitive.get("extensions", {}):
            raise ConvertError("%s is not supported: export without compression" % name)
    mode, attributes = primitive.get("mode", 4), primitive["attributes"]
    if mode not in (0, 4, 5, 6) or "POSITION" not in attributes:
        return
    first = len(asset.points)
    points = glb.accessor(attributes["POSITION"])
    for p in points:
        asset.points.append(tuple(sum(m[k] * p[k] for k in range(3)) + m[3] for m in matrix))

    def attribute(name, target, width, missing, move=None):
        """Lists stay empty until the first part that has the attribute."""
        if name in attributes:
            rows = glb.accessor(attributes[name])
            if len(rows) != len(points):
                raise ConvertError("GLB attributes of different lengths")
            target.extend([missing] * (first - len(target)))
            target.extend(move(r) if move else tuple(r[:width]) for r in rows)
        elif target:
            target.extend([missing] * len(points))

    c = cofactors(matrix)
    mirrored = sum(matrix[0][k] * c[0][k] for k in range(3)) < 0
    attribute("NORMAL", asset.normals, 3, (0.0, 0.0, 0.0),
              lambda n: tuple(sum(r[k] * n[k] for k in range(3)) * (-1 if mirrored else 1) for r in c))
    attribute("COLOR_0", asset.colors, 3, (1.0, 1.0, 1.0))
    attribute("TEXCOORD_0", asset.uvs, 2, (0.0, 0.0), lambda t: (t[0], 1.0 - t[1]))
    if mode == 0:
        return
    if "indices" in primitive:
        corners = [row[0] for row in glb.accessor(primitive["indices"])]
        if corners and max(corners) >= len(points):
            raise ConvertError("a GLB face refers to a vertex that does not exist")
    else:
        corners = list(range(len(points)))
    for a, b, d in triangles(mode, corners):
        asset.faces.append((first + a, first + (d if mirrored else b), first + (b if mirrored else d)))


def read_glb(data):
    asset, glb = Asset(), Glb(data)
    try:
        nodes = glb.json.get("nodes", [])
        scenes = glb.json.get("scenes", [])
        if scenes:
            roots = scenes[glb.json.get("scene", 0)].get("nodes", [])
        else:
            children = {c for n in nodes for c in n.get("children", [])}
            roots = [i for i in range(len(nodes)) if i not in children]
        unit = [[1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]]
        stack, visits = [(i, unit) for i in reversed(roots)], 0
        while stack:
            index, matrix = stack.pop()
            visits += 1
            if visits > len(nodes):
                raise ConvertError("the GLB nodes are not a tree")
            node = nodes[index]
            matrix = multiply(matrix, node_matrix(node))
            if "mesh" in node:
                for primitive in glb.json["meshes"][node["mesh"]]["primitives"]:
                    add_primitive(glb, asset, primitive, matrix)
            stack.extend((c, matrix) for c in reversed(node.get("children", [])))
        for image in glb.json.get("images", []):
            if "bufferView" in image:
                kind = {"image/png": "png", "image/jpeg": "jpg"}.get(image.get("mimeType"), "bin")
                asset.images.append((kind, glb.view(image["bufferView"])[0]))
    except (KeyError, IndexError, TypeError, struct.error) as error:
        raise ConvertError("broken GLB structure: %r" % error) from None
    return asset


# ---------------------------------------------------------------------------- output

def check(asset):
    if asset.splats:
        return
    if not asset.points:
        raise ConvertError("the file has no points")
    if asset.faces:
        if min(map(min, asset.faces)) < 0 or max(map(max, asset.faces)) >= len(asset.points):
            raise ConvertError("a face refers to a vertex that does not exist")
        if not all(map(finite, asset.points)):
            raise ConvertError("the mesh has vertices that are not finite")
        return
    keep = [i for i, p in enumerate(asset.points) if finite(p)]
    asset.dropped = len(asset.points) - len(keep)
    if not keep:
        raise ConvertError("the file has no finite points")
    if asset.dropped:
        for name in ("points", "normals", "colors", "uvs"):
            values = getattr(asset, name)
            if values:
                setattr(asset, name, [values[i] for i in keep])


def write_text(asset, out):
    number = "%.9g"
    if asset.splats:
        out.write("# splats\n# x y z sx sy sz qw qx qy qz opacity r g b\n")
        line = " ".join([number] * 14) + "\n"
        out.writelines(line % tuple(row) for row in asset.splats)
        return
    three = " ".join([number] * 3)
    if asset.colors:
        line = "v " + three + " " + three + "\n"
        out.writelines(line % (*p, *c) for p, c in zip(asset.points, asset.colors))
    else:
        out.writelines(("v " + three + "\n") % p for p in asset.points)
    if asset.faces:
        if asset.uvs:
            out.writelines("vt %.9g %.9g\n" % t for t in asset.uvs)
            out.writelines("f %d/%d %d/%d %d/%d\n" % (a + 1, a + 1, b + 1, b + 1, c + 1, c + 1)
                           for a, b, c in asset.faces)
        else:
            out.writelines("f %d %d %d\n" % (a + 1, b + 1, c + 1) for a, b, c in asset.faces)
    elif asset.normals:
        out.writelines(("vn " + three + "\n") % (n if finite(n) else (0, 0, 0)) for n in asset.normals)


def convert(data):
    asset = read_glb(data) if data[:4] == b"glTF" else read_ply(data)
    check(asset)
    return asset


def main(arguments):
    if len(arguments) != 2:
        print(__doc__.strip(), file=sys.stderr)
        return 2
    try:
        with open(arguments[0], "rb") as f:
            asset = convert(f.read())
        part = arguments[1] + ".part"
        with open(part, "w", encoding="ascii") as f:
            write_text(asset, f)
        os.replace(part, arguments[1])
        for i, (kind, data) in enumerate(asset.images):
            with open("%s_image%d.%s" % (os.path.splitext(arguments[1])[0], i, kind), "wb") as f:
                f.write(data)
    except (ConvertError, OSError) as error:
        print("error: %s" % error, file=sys.stderr)
        return 1
    if asset.splats:
        what = "%d splats" % len(asset.splats)
    elif asset.faces:
        what = "%d vertices, %d faces" % (len(asset.points), len(asset.faces))
    else:
        what = "%d points" % len(asset.points)
    print("%s%s%s" % (what, ", %d not finite and dropped" % asset.dropped if asset.dropped else "",
                      ", %d images" % len(asset.images) if asset.images else ""))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
