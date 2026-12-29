"""Run quad_sweep on edge-connected Fumane patches or whole STL parts."""
import argparse
import hashlib
from pathlib import Path
import re
import struct
import subprocess
import zipfile


def scan(data, limit):
    # Only the two header variants in the pinned archive are supported.
    header, sep, body = data.partition(b'end_header\n')
    match = re.fullmatch(
        rb'ply\nformat binary_little_endian 1\.0\n(?:comment [^\n]*\n)*'
        rb'element vertex (\d+)\nproperty float x\nproperty float y\nproperty float z\n'
        rb'element face (\d+)\nproperty list uchar int vertex_indices\n', header)
    if not sep or not match:
        raise ValueError("unexpected PLY header")
    nv, nf = map(int, match.groups())
    if not nf or len(body) != 12*nv + 13*nf:
        raise ValueError("unexpected PLY length")
    faces = memoryview(body)[12*nv:]

    def position(v):
        return struct.unpack_from('<fff', body, 12*v)

    if limit >= nf:
        def whole():
            for n, a, b, c in struct.iter_unpack('<BIII', faces):
                if n != 3 or max(a, b, c) >= nv:
                    raise ValueError("bad triangle")
                yield a, b, c
        return nf, off(whole(), position)

    incident = [[] for _ in range(nv)]
    for i, (n, a, b, c) in enumerate(struct.iter_unpack('<BIII', faces)):
        if n != 3 or max(a, b, c) >= nv:
            raise ValueError("bad triangle")
        for v in (a, b, c):
            incident[v].append(i)
    # Expand in face order across shared edges. Keep the original coordinates.
    queue = [nf // 2]
    seen = set(queue)
    triangles = []
    for i in queue:
        a, b, c = struct.unpack_from('<III', faces, 13*i + 1)
        triangles.append((a, b, c))
        if len(triangles) == limit:
            break
        for u, v in ((a, b), (b, c), (c, a)):
            for j in incident[u]:
                if j not in seen and j in incident[v]:
                    seen.add(j)
                    queue.append(j)
    return nf, off(triangles, position)


def stl(data):
    if len(data) >= 84 and len(data) == 84 + 50*struct.unpack_from('<I', data, 80)[0]:
        vertices = [row[i:i+3] for row in struct.iter_unpack('<12x9f2x', data[84:])
                    for i in (0, 3, 6)]
    else:
        vertices = [tuple(map(float, line.split()[1:])) for line in data.splitlines()
                    if line.strip().startswith(b'vertex ')]
    if not vertices or len(vertices) % 3 or any(len(v) != 3 for v in vertices):
        raise ValueError("invalid STL")
    return len(vertices)//3, off((vertices[i:i+3] for i in range(0, len(vertices), 3)), lambda v: v)


def off(triangles, position):
    # STL has no vertex indices. Weld exact coordinate matches.
    ids = {}
    rows = []
    for tri in triangles:
        rows.append("3 %d %d %d" % tuple(ids.setdefault(v, len(ids)) for v in tri))
    lines = ['OFF', f'{len(ids)} {len(rows)} 0']
    lines.extend("%.9g %.9g %.9g" % position(v) for v in ids)
    return ('\n'.join(lines + rows) + '\n').encode()


def cases(args):
    if args.source.is_dir():
        for i, path in enumerate(sorted(args.source.glob('*.stl'))):
            if i % args.parts == args.part:
                yield i, path.name, stl(path.read_bytes())
    else:
        digest = hashlib.md5(usedforsecurity=False)
        with args.source.open('rb') as f:
            for block in iter(lambda: f.read(2**20), b''):
                digest.update(block)
        if digest.hexdigest() != '10053e32ea53c613802da20484f53b5a':
            raise ValueError("expected the Fumane PLY archive from Zenodo record 6362150")
        with zipfile.ZipFile(args.source) as z:
            for i, item in enumerate(z.infolist()):
                if i % args.parts == args.part:
                    if args.whole_max:
                        with z.open(item) as f:
                            nf = int(re.search(rb'element face (\d+)', f.read(1024))[1])
                        if nf > args.whole_max:
                            continue
                    yield i, item.filename, scan(z.read(item), args.whole_max or args.faces)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('binary', type=Path)
    parser.add_argument('source', type=Path)
    size = parser.add_mutually_exclusive_group()
    size.add_argument('--faces', type=int, default=128)
    size.add_argument('--whole-max', type=int, help='only whole scans up to this triangle count')
    parser.add_argument('--part', type=int, default=0)
    parser.add_argument('--parts', type=int, default=1)
    parser.add_argument('--distance', action='store_true',
                        help='sample bidirectional surface and crease errors, report peak RSS on Linux')
    parser.add_argument('--timeout', type=int, default=60)
    args = parser.parse_args()
    if not 0 <= args.part < args.parts or min(args.faces, args.timeout) < 1 or (args.whole_max is not None and args.whole_max < 1):
        parser.error("invalid shard, patch size or timeout")
    command = [args.binary.resolve(), '--off-stdin']
    if args.distance:
        command.append('--distance')
    for i, name, (nf, payload) in cases(args):
        try:
            p = subprocess.run(command, input=payload,
                               stdout=subprocess.PIPE, timeout=args.timeout)
            result = p.stdout.decode().strip() if not p.returncode else f'ERROR {p.returncode}'
        except subprocess.TimeoutExpired:
            result = 'TIMEOUT'
        print(i, name, nf, result, sep='\t', flush=True)


if __name__ == '__main__':
    main()
