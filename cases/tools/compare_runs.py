#!/usr/bin/env python3
"""Compare two runs of the same case (legacy vs optimised solver): timing and results.

  python3 compare_runs.py degrez_case degrez_case_opt
  python3 compare_runs.py naca0012_case naca0012_case_opt

Run it from the case folder, or from anywhere: a folder name that does not
exist in the current folder is looked up in the case folders (cases/*/NAME).

Timing: the solver log of each run (newest *.out of the folder, i.e. the SLURM
output, or --logs A B). The time per step comes from the time-loop clock that
rank 0 prints at each step ("Total sim. time"), without the first --skip steps
(start-up, first implicit factorisation). The total wall time is also given.

Results: every restart file present in both folders is compared. The two
builds use the same algorithm, so the files should be bitwise identical or
differ at round-off level (a different summation order changes the last bits);
larger differences point to a bug.
"""
import argparse
import glob
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "naca0012"))
from compare_restart import flow_fields  # noqa: E402
from runlog import parse_log            # noqa: E402

NAMES = ["rho", "rho.u", "rho.v", "rho.w", "E"]


def find_run(d):
    """A run folder: as given (relative to the current folder), else looked up
    in the case folders, so that `compare_runs.py degrez_case degrez_case_opt`
    also works from cases/tools/."""
    if os.path.isdir(d):
        return d
    hits = sorted(glob.glob(os.path.join(HERE, "..", "*", d)))
    hits = [h for h in hits if os.path.isdir(h)]
    if len(hits) == 1:
        return os.path.relpath(hits[0])
    if hits:
        sys.exit(f"folder {d} found in several cases: " + ", ".join(map(os.path.relpath, hits)))
    sys.exit(f"folder {d} not found (here: {os.getcwd()}, nor in any case folder of {os.path.abspath(os.path.join(HERE, '..'))})")


def newest_log(d):
    logs = sorted(glob.glob(os.path.join(d, "*.out")), key=os.path.getmtime)
    if not logs:
        sys.exit(f"no *.out log in {d} (use --logs)")
    return logs[-1]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("ref", help="reference run (legacy)")
    ap.add_argument("new", help="run to compare (optimised)")
    ap.add_argument("--logs", nargs=2, metavar=("REF_LOG", "NEW_LOG"))
    ap.add_argument("--skip", type=int, default=3)
    a = ap.parse_args()
    a.ref, a.new = find_run(a.ref), find_run(a.new)

    logs = a.logs or [newest_log(a.ref), newest_log(a.new)]
    t = []
    print("Timing")
    w = max(len(a.ref), len(a.new))
    for d, lg in zip([a.ref, a.new], logs):
        ps, n, wall = parse_log(lg, a.skip)
        t.append((ps, wall))
        ps_s = f"{ps:.4f} s/step" if ps else "n/a"
        wall_s = f"{wall:.1f} s" if wall else "n/a (run not finished?)"
        print(f"  {d:{w}s} {ps_s:>16s}  ({max(n - 1 - a.skip, 0)} steps timed), "
              f"total wall {wall_s}   [{os.path.basename(lg)}]")
    if t[0][0] and t[1][0]:
        print(f"  speed-up per step: {t[0][0] / t[1][0]:.2f}x")
    if t[0][1] and t[1][1]:
        print(f"  speed-up total:    {t[0][1] / t[1][1]:.2f}x")

    print("\nResults")
    rst = sorted(set(os.path.basename(p) for p in glob.glob(os.path.join(a.ref, "rstfile.*")))
                 & set(os.path.basename(p) for p in glob.glob(os.path.join(a.new, "rstfile.*"))))
    if not rst:
        print("  no restart file common to both runs")
    for f in rst:
        pa, pb = os.path.join(a.ref, f), os.path.join(a.new, f)
        if open(pa, "rb").read() == open(pb, "rb").read():
            print(f"  {f}: bitwise identical")
            continue
        qa, qb = flow_fields(pa), flow_fields(pb)
        worst = []
        for ga, gb in zip(qa, qb):
            if ga.shape != gb.shape:
                sys.exit(f"  {f}: different grids {ga.shape} vs {gb.shape}")
            # momentum components are scaled by the largest of the three, so a
            # component that is ~0 everywhere is not judged against round-off
            mom = max(np.abs(ga[..., l]).max() for l in (1, 2, 3))
            for l, n in enumerate(NAMES):
                ref = mom if l in (1, 2, 3) else np.abs(ga[..., l]).max()
                if ref == 0:
                    continue
                worst.append((np.abs(ga[..., l] - gb[..., l]).max() / ref, n))
        bad = not np.all(np.isfinite([w for w, _ in worst]))
        print(f"  {f}: max|dq|/max|q| = " + ", ".join(f"{n} {w:.2e}" for w, n in worst)
              + ("   <-- NaN/Inf" if bad else ""))


if __name__ == "__main__":
    main()
