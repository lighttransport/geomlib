#!/usr/bin/env python3
"""Per-face angular comparison of a geomlib .rosy field against a reference.

The reference is LCQRemesh's processed field: an .npz with `direction_u`
(F x 3) or an .rosy file. Directions are unsigned cross-field axes, so the
error is measured modulo 90 degrees:

    err = angle between the two face planes' axes, folded into [0, pi/4]

    python3 compare_field.py reference.npz geomlib.rosy [--json]

Prints the mean / median / p90 / max error in degrees, the share of faces
under 10 degrees, and the count of faces with a zero geomlib direction.
"""
import argparse
import json
import sys

import numpy as np


def read_rosy(path):
    """QuadWild .rosy: count, symmetry, then one direction per face.

    The header may put count and symmetry on one line or on two; parse the
    whitespace-separated tokens instead of assuming the layout.
    """
    with open(path) as fh:
        values = np.array(fh.read().split(), dtype=np.float64)
    count = int(values[0])
    symmetry = int(values[1])
    if symmetry != 4:
        raise SystemExit(f"{path}: not a 4-RoSy field")
    d = values[2:].reshape(-1, 3)
    if d.shape[0] != count:
        raise SystemExit(f"{path}: expected {count} directions, found {d.shape[0]}")
    return d


def read_reference(path):
    if path.endswith(".npz"):
        with np.load(path) as data:
            return np.asarray(data["direction_u"], dtype=np.float64)
    return read_rosy(path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("reference")
    ap.add_argument("rosy")
    ap.add_argument("--json", action="store_true")
    args = ap.parse_args()

    ref = read_reference(args.reference)
    ours = read_rosy(args.rosy)
    if ref.shape[0] != ours.shape[0]:
        raise SystemExit(f"face count mismatch: reference {ref.shape[0]} vs rosy {ours.shape[0]}")
    dot = np.clip(np.abs(np.einsum("ij,ij->i", ref, ours)), 0.0, 1.0)
    # Fold into the 4-RoSy quotient: error in [0, pi/4].
    err = np.abs(np.arcsin(dot) - np.pi / 4)
    zero = int(np.sum(np.linalg.norm(ours, axis=1) < 1e-6))
    deg = np.degrees(err)
    stats = {
        "faces": int(deg.size),
        "mean_deg": float(deg.mean()),
        "median_deg": float(np.median(deg)),
        "p90_deg": float(np.percentile(deg, 90)),
        "max_deg": float(deg.max()),
        "under_10_deg_share": float(np.mean(deg < 10.0)),
        "zero_directions": zero,
    }
    if args.json:
        print(json.dumps(stats))
    else:
        print(f"faces {stats['faces']}  mean {stats['mean_deg']:.2f} deg  "
              f"median {stats['median_deg']:.2f}  p90 {stats['p90_deg']:.2f}  "
              f"max {stats['max_deg']:.2f}  <10deg {100 * stats['under_10_deg_share']:.1f}%  "
              f"zero-dir faces {zero}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
