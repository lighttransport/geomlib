"""Check complete quad_sweep --holdout shards and report nearest-rank timings."""

import argparse
from collections import Counter
from math import ceil, isfinite
from pathlib import Path


def read_rows(paths, count):
    rows = {}
    for path in paths:
        for line in path.read_text().splitlines():
            name, _, fields = line.split(maxsplit=2)
            family, number = name.split("-")
            seed = int(number)
            if seed in rows or not 0 <= seed < count:
                raise ValueError(f"{path}: duplicate or out-of-range seed {seed}")
            if family != ("torus", "disk", "one", "two")[seed % 4]:
                raise ValueError(f"{path}: unexpected family for {name}")
            metrics, sep, tail = fields.partition(" time=")
            if not sep or "hash=" not in metrics:
                raise ValueError(f"{path}: expected a timed holdout row for {name}")
            seconds, *flags = tail.split()
            seconds = float(seconds)
            if not isfinite(seconds) or seconds < 0:
                raise ValueError(f"{path}: invalid time for {name}")
            rows[seed] = (name, seconds, flags)
    if len(rows) != count:
        raise ValueError(f"expected {count} rows, got {len(rows)}")
    return list(rows.values())


def report(rows):
    # Same five quality checks as the 408-hole corpus, plus validity and topology.
    gates = {"FAILED", "MIXED", "OPEN", "TOPOLOGY", "LOOPS", "SIZE",
             "COVER", "GAP", "JACOBIAN", "DENT"}
    print("group cases pass median_s p95_s p99_s max_s flags")
    for family in ("all", "torus", "disk", "one", "two"):
        subset = [r for r in rows if family == "all" or r[0].startswith(family + "-")]
        if not subset:
            continue
        times = sorted(t for _, t, _ in subset)
        counts = Counter(f for _, _, flags in subset for f in flags)
        clean = sum(gates.isdisjoint(flags) for _, _, flags in subset)
        values = [times[ceil(len(times) * p / 100) - 1] for p in (50, 95, 99, 100)]
        print(family, len(times), clean, *values,
              *(f"{k}={v}" for k, v in sorted(counts.items())))
    for name, seconds, flags in sorted(rows, key=lambda r: (-r[1], r[0]))[:10]:
        print(name, seconds, *flags)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("count", type=int)
    parser.add_argument("shards", type=Path, nargs="+")
    args = parser.parse_args()
    report(read_rows(args.shards, args.count))
