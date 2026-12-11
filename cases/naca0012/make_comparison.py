#!/usr/bin/env python3
"""Set up the 3-D overset NACA0012 cases (supersonic and subsonic) twice:
legacy and optimised solver.

For each preset P (default: both) it writes
  naca0012_P_case/      solver_legacy, job "naca0012_P"
  naca0012_P_case_opt/  solver,        job "naca0012_P_opt"
each with run.sbatch, plus submit_all.sh, which queues all the runs one after
the other (legacy, optimised, next preset ...). Outputs of an earlier run are
moved to previous_<date>/. See ../tools/legacy_vs_opt.py.

Default (20-core workstation, ~12 GB per run): O-grid 480 x 128 x 64 (implicit)
+ H-grid 360 x 128 x 32 (RK3) = 5.4 M points, px = 5, pz = 4 (20 ranks),
200 steps, restart files after 100 and 200 steps.
  supersonic: Ma 2, gamma 1.31, aoa 5 deg, LAD-D2-0 shock capturing
  subsonic:   Ma 0.4, gamma 1.4, aoa 5 deg, no LAD

  python3 make_comparison.py                        # both presets
  python3 make_comparison.py --presets subsonic     # one of them
  ./submit_all.sh
  python3 ../tools/compare_runs.py naca0012_supersonic_case naca0012_supersonic_case_opt
  python3 ../tools/compare_runs.py naca0012_subsonic_case naca0012_subsonic_case_opt
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
import legacy_vs_opt as lvo  # noqa: E402

PRESETS = ["supersonic", "subsonic"]


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--presets", nargs="+", choices=PRESETS, default=PRESETS,
                    help="presets to set up (default: both)")
    ap.add_argument("--nxo", type=int, default=480)
    ap.add_argument("--nxh", type=int, default=360)
    ap.add_argument("--ny", type=int, default=128)
    ap.add_argument("--nzo", type=int, default=64, help="O-grid span points (H-grid: nzo/2)")
    ap.add_argument("--px", type=int, default=5)
    ap.add_argument("--pz", type=int, default=4)
    ap.add_argument("--steps", type=int, default=200)
    ap.add_argument("--nout", type=int, default=2, help="restart files written (default 2)")
    ap.add_argument("--out", default=HERE)
    lvo.add_common_args(ap)
    a = ap.parse_args()
    lvo.use_site(a)

    gen = os.path.join(HERE, "make_naca0012_overset.py")
    npts = a.nxo * a.ny * a.nzo + a.nxh * a.ny * (a.nzo // 2)
    names = []
    for preset in a.presets:
        cmd = lambda d, p=preset: [sys.executable, gen, "-o", d, "--preset", p,
                                   "--nxo", str(a.nxo), "--nxh", str(a.nxh), "--ny", str(a.ny),
                                   "--nzo", str(a.nzo), "--px", str(a.px), "--pz", str(a.pz),
                                   "--nsteps", str(a.steps), "--no-plot"]
        summary = (f"{preset} preset, O-grid {a.nxo}x{a.ny}x{a.nzo} + H-grid "
                   f"{a.nxh}x{a.ny}x{a.nzo // 2} = {npts / 1e6:.2f} M points, "
                   f"px={a.px} pz={a.pz}, {a.steps} steps")
        name = f"naca0012_{preset}"
        lvo.setup(name, f"NACA0012 overset, {preset}", cmd, a.px * a.pz, npts, a.out, a.time,
                  not a.no_exclusive, summary, restart_every=max(1, a.steps // max(1, a.nout)),
                  submit=False, xbatch=a.xbatch)
        names.append(name)
    sub = lvo.write_submit(a.out, names, "submit_all.sh")
    print(f"submit all {2 * len(names)} runs (one after the other) with: {os.path.relpath(sub)}")


if __name__ == "__main__":
    main()
