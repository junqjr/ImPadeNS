#!/usr/bin/env python3
"""Collect the timings of a scaling suite made by make_scaling_cases.py.

For every case directory (np*_px*_pz*_*) the solver log (log.txt) is read.
The cost per step comes from the cumulative time-loop clock that rank 0
prints before each step ("Total sim. time ="); the first --skip steps
(start-up, first implicit factorisation) are left out.

Writes <suite>/scaling.csv and prints a table with speed-up and parallel
efficiency relative to the smallest rank count:
  strong: speed-up = t1/tN,  efficiency = (t1 * n1) / (tN * nN)
  weak:   efficiency = t1 / tN   (ideal: constant time per step)

  python3 collect_scaling.py strong [--skip 3] [--mode strong|weak]
"""
import argparse
import csv
import glob
import json
import os
import re

NUM = r"([-+0-9.eEdD]+)"


def parse_log(path, skip):
    it, tot, wall = [], [], None
    cur = None
    with open(path, errors="replace") as f:
        for line in f:
            m = re.search(r"Iteration =\s*(\d+)", line)
            if m:
                cur = int(m.group(1))
                continue
            m = re.search(r"Total sim\. time =\s*" + NUM, line)
            if m and cur is not None:
                it.append(cur)
                tot.append(float(m.group(1).replace("D", "e").replace("d", "e")))
                continue
            m = re.search(r"Total wall time for this simulation was\s*" + NUM, line)
            if m:
                wall = float(m.group(1))
    if len(it) <= skip + 1:
        return None, len(it), wall
    # tot[k] is the clock before step it[k]: steps it[skip] .. it[-1]-1 lie between
    per_step = (tot[-1] - tot[skip]) / (it[-1] - it[skip])
    return per_step, len(it), wall


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("suite")
    ap.add_argument("--skip", type=int, default=3, help="start-up steps left out (default 3)")
    ap.add_argument("--mode", choices=["strong", "weak"], default=None,
                    help="default: guessed from the grid sizes")
    args = ap.parse_args()

    rows = []
    for d in sorted(glob.glob(os.path.join(args.suite, "np*_px*_pz*_*"))):
        cj = os.path.join(d, "case.json")
        lg = os.path.join(d, "log.txt")
        if not (os.path.isfile(cj) and os.path.isfile(lg)):
            continue
        c = json.load(open(cj))
        t, nsteps, wall = parse_log(lg, args.skip)
        if t is None:
            print(f"{os.path.basename(d)}: not enough steps in log.txt (failed run?)")
            continue
        npts = c["nx"] * c["ny"] * c["nz"]
        ranks = c["px"] * c.get("pz", 1)
        rows.append(dict(case=os.path.basename(d), ranks=ranks, px=c["px"], pz=c.get("pz", 1),
                         nx=c["nx"], ny=c["ny"], nz=c["nz"], points=npts,
                         points_per_rank=npts // ranks, steps_timed=nsteps - 1 - args.skip,
                         s_per_step=t, us_per_point_step=1e6 * t * ranks / npts,
                         total_wall_s=wall))
    if not rows:
        raise SystemExit("no finished case found")
    rows.sort(key=lambda r: r["ranks"])
    mode = args.mode or ("strong" if len({r["points"] for r in rows}) == 1 else "weak")
    r0 = rows[0]
    for r in rows:
        if mode == "strong":
            r["speedup"] = r0["s_per_step"] / r["s_per_step"]
            r["efficiency"] = r["speedup"] * r0["ranks"] / r["ranks"]
        else:
            r["speedup"] = r0["s_per_step"] * r["ranks"] / (r["s_per_step"] * r0["ranks"])
            r["efficiency"] = r0["s_per_step"] / r["s_per_step"]

    out = os.path.join(args.suite, "scaling.csv")
    with open(out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    print(f"{mode} scaling ({args.suite}), reference: {r0['ranks']} ranks")
    print(f"{'ranks':>6} {'px':>4} {'pz':>4} {'grid':>18} {'pts/rank':>9} "
          f"{'s/step':>10} {'speed-up':>9} {'eff.':>6} {'core-us/pt/step':>16}")
    for r in rows:
        g = f"{r['nx']}x{r['ny']}x{r['nz']}"
        print(f"{r['ranks']:6d} {r['px']:4d} {r['pz']:4d} {g:>18} {r['points_per_rank']:9d} "
              f"{r['s_per_step']:10.4f} {r['speedup']:9.2f} {r['efficiency']:6.2f} "
              f"{r['us_per_point_step']:16.3f}")
    print(f"written {out}")


if __name__ == "__main__":
    main()
