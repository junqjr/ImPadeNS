#!/usr/bin/env python3
"""Time per step of ImPadeNS runs, side by side.

Reads
  * solver logs (production *.out files, compare/*/run.out ...): the time per
    step is computed from the "Total sim. time" lines;
  * summaries printed by compare_turbine.sbatch (cmp_turbine.*.out): the
    numbers are taken from their "== time per step" table.

Usage (from IsoM2/run):
  python3 step_stats.py                    # newest production log + all cmp_turbine summaries
  python3 step_stats.py IntIso.1866583.out IntIso.1824248.out
  python3 step_stats.py --last 500         # only the last 500 steps of each log
  python3 step_stats.py --all              # every *.out log in the folder

Mean vs legacy = (mean of the legacy reference) / (mean of the row). The
reference is the first legacy row found (or --ref <name>).
"""
import argparse, glob, os, re, statistics

TSIM = re.compile(r"Total sim\. time =\s*([0-9.Ee+-]+)")
SUMMARY = re.compile(r"^\s+(\S+)\s+median\s+([0-9.]+)\s+(?:s/step\s+)?mean\s+([0-9.]+)"
                     r"(?:\s+p95\s+([0-9.]+))?.*?\((\d+) steps\)")


def log_stats(path, last, skip):
    txt = open(path, errors="replace").read()
    t = [float(x) for x in TSIM.findall(txt)]
    d = [b - a for a, b in zip(t, t[1:]) if b > a][skip:]
    if last:
        d = d[-last:]
    if len(d) < 5:
        return None
    q = statistics.quantiles(d, n=20)
    m = re.search(r"^solver:\s*(\S+)", txt, re.M)
    solver = "legacy" if m and "solver_legacy" in m.group(1) else ("optimised" if m else "?")
    return dict(med=statistics.median(d), mean=sum(d) / len(d), p5=q[0], p95=q[-1],
                n=len(d), solver=solver)


def summary_rows(path):
    job = re.sub(r"\D", "", os.path.basename(path)) or path
    rows = []
    inside = False
    for line in open(path, errors="replace"):
        if "time per step" in line:
            inside = True
            continue
        if inside:
            m = SUMMARY.match(line)
            if m:
                v, med, mean, p95, n = m.groups()
                rows.append(dict(name=f"{v} [cmp {job}]", variant=v, med=float(med),
                                 mean=float(mean), p5=None,
                                 p95=float(p95) if p95 else None, n=int(n)))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("logs", nargs="*", help="solver logs (default: newest production *.out)")
    ap.add_argument("--all", action="store_true", help="every production *.out log in the folder")
    ap.add_argument("--last", type=int, default=0, help="use only the last N steps of each log")
    ap.add_argument("--skip", type=int, default=3, help="first steps of each log to skip (default 3)")
    ap.add_argument("--no-compare", action="store_true", help="do not read cmp_turbine.*.out summaries")
    ap.add_argument("--ref", default=None, help="row name used as reference (default: first legacy row)")
    a = ap.parse_args()

    logs = a.logs
    if not logs:
        cand = [f for f in glob.glob("*.out") if not f.startswith("cmp_turbine")]
        cand.sort(key=os.path.getmtime)
        logs = cand if a.all else cand[-1:]

    rows = []
    for f in logs:
        s = log_stats(f, a.last, a.skip)
        if s is None:
            print(f"  {f}: fewer than 5 steps, skipped")
            continue
        rows.append(dict(name=f"{os.path.basename(os.path.dirname(f)) + '/' if f.endswith('run.out') else ''}{os.path.basename(f)} ({s['solver']})",
                         variant=s["solver"], **s))
    if not a.no_compare:
        for f in sorted(glob.glob("cmp_turbine.*.out"), key=os.path.getmtime):
            rows.extend(summary_rows(f))
    if not rows:
        print("nothing to show")
        return

    ref = None
    for r in rows:
        if (a.ref and a.ref in r["name"]) or (not a.ref and r["variant"] == "legacy"):
            ref = r
            break
    fmt = lambda x: f"{x:7.3f}" if x is not None else "      -"
    w = max(len(r["name"]) for r in rows)
    print(f"  {'run':{w}s}  median    mean      p5     p95   steps  mean vs ref")
    for r in rows:
        sp = f"{ref['mean'] / r['mean']:5.2f}x" if ref else "    -"
        print(f"  {r['name']:{w}s} {fmt(r['med'])} {fmt(r['mean'])} {fmt(r['p5'])} {fmt(r['p95'])} {r['n']:7d}   {sp}")
    if ref:
        print(f"\n  reference: {ref['name']}")


if __name__ == "__main__":
    main()
