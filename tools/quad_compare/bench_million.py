"""Time five complete native runs, then check fidelity in a separate process."""
import argparse
import hashlib
import math
import os
from pathlib import Path
import re
import statistics
import subprocess
import time


# Fumane member 12 after the deterministic OFF export in scan_sweep.py.
OFF_SHA256 = "89ac5c6933005835648f72164dd9b5a1098b36a6fbfd56d05116ce71830cc7e4"


def run(binary, source, divisor, levels, distance=False):
    env = {k: v for k, v in os.environ.items() if not k.startswith("FQ_")}
    env["FQ_PROFILE"] = "1"
    if divisor is not None:
        env.update(FQ_PROXY=str(divisor), FQ_PROXY_LEVELS=str(levels))
    cmd = ["/usr/bin/time", "-f", "peak %M", str(binary.resolve()), "--off-stdin"]
    if distance:
        cmd.append("--distance")
    with source.open("rb") as mesh:
        start = time.monotonic()
        proc = subprocess.run(cmd, stdin=mesh, env=env, capture_output=True, text=True)
        wall = time.monotonic() - start
    if proc.returncode:
        raise SystemExit(f"Remesher exited with {proc.returncode}.\n" + proc.stderr)
    expected = f"fq proxy: divisor={divisor or 8} levels={levels} rc=0 fallback=0"
    profiles = proc.stderr.splitlines()
    if divisor is None and not any(line.startswith("fq auto:") and line.endswith("solve=proxy")
                                   for line in profiles):
        raise SystemExit("Automatic selection did not choose the proxy.\n" + proc.stderr)
    orientation = [line for line in profiles if line.startswith("fq orient:")]
    if (expected not in profiles or len(orientation) != 1 or
            not orientation[0].endswith("packed=1 mg=0")):
        raise SystemExit("Selected proxy did not complete without fallback.\n" + proc.stderr)
    peak = int(re.search(r"^peak (\d+)$", proc.stderr, re.M)[1])
    row = dict(re.findall(r"(\w+)=([^\s]+)", proc.stdout))
    required = dict(rc="0", tri="1035026", want="392544", T="0", chi="2/2", bnd="0", irr="8")
    if ("FAILED" in proc.stdout or any(row.get(k) != v for k, v in required.items()) or
            abs(int(row["Q"]) - 392544) > 392544 * .005):
        raise SystemExit("Topology or density gate failed.\n" + proc.stdout)
    if distance:
        print(proc.stdout.strip())
        keys = ("corner", "min_scaled", "mean_scaled", "mean_dev",
                "in_max", "out_max", "crease_max", "in_mean", "out_mean", "crease_mean")
        metrics = {k: float(row.get(k, "nan")) for k in keys}
        if not (all(map(math.isfinite, metrics.values())) and metrics["corner"] >= .8 and
                metrics["min_scaled"] >= .47 and metrics["mean_scaled"] >= .82 and
                metrics["mean_dev"] <= .3 and metrics["in_max"] <= 1.10 and
                metrics["out_max"] <= .85 and metrics["crease_max"] <= 1):
            raise SystemExit("Shape or sampled surface gate failed.")
    else:
        print(f'{wall:.3f} s  {peak} KiB  hash={row["hash"]}', flush=True)
    return wall, peak, row["hash"]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("off", type=Path)
    parser.add_argument("--divisor", type=int, choices=(4, 8, 16),
                        help="force a reduction ratio instead of testing automatic selection")
    parser.add_argument("--levels", type=int, choices=(0, 1, 2), default=0)
    args = parser.parse_args()
    if args.levels and args.divisor is None:
        parser.error("--levels requires an explicit --divisor")
    checksum = hashlib.sha256()
    with args.off.open("rb") as mesh:
        for block in iter(lambda: mesh.read(1 << 20), b""):
            checksum.update(block)
    if checksum.hexdigest() != OFF_SHA256:
        parser.error("expected the complete Fumane member 12 OFF export described in README.md")
    runs = [run(args.binary, args.off, args.divisor, args.levels) for _ in range(5)]
    _, _, digest = run(args.binary, args.off, args.divisor, args.levels, True)
    if any(r[2] != digest for r in runs):
        raise SystemExit("Timed and distance runs disagree.")
    wall = statistics.median(r[0] for r in runs)
    peak = max(r[1] for r in runs)
    print(f"Median {wall:.3f} s, maximum {peak / 1024:.2f} MiB")
    for name, seconds, mib in [("Stretch", 35, 400), ("Research", 20, 256)]:
        print(name, "PASS" if wall < seconds and peak < mib * 1024 else "MISS")


if __name__ == "__main__":
    main()
