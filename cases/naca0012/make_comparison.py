#!/usr/bin/env python3
"""Set up the 3-D overset NACA0012 case twice: legacy and optimised solver.

Writes naca0012_case/ (solver_legacy, job "naca0012") and naca0012_case_opt/
(solver, job "naca0012_opt"), each with run.sbatch, plus submit_both.sh. Outputs
of an earlier run are moved to previous_<date>/. See ../tools/legacy_vs_opt.py.

Default (20-core workstation, ~12 GB): supersonic preset (Ma 2, LAD-D2-0, aoa 5),
O-grid 480 x 128 x 64 (implicit) + H-grid 360 x 128 x 32 (RK3) = 5.4 M points,
px = 5, pz = 4 (20 ranks), 200 steps, restart files after 100 and 200 steps.

  python3 make_comparison.py [--preset subsonic] [--nxo ... --px ... --pz ...]
  ./submit_both.sh
  python3 ../tools/compare_runs.py naca0012_case naca0012_case_opt
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
import legacy_vs_opt as lvo  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--preset", choices=["supersonic", "subsonic"], default="supersonic")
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

    gen = os.path.join(HERE, "make_naca0012_overset.py")
    cmd = lambda d: [sys.executable, gen, "-o", d, "--preset", a.preset, "--nxo", str(a.nxo),
                     "--nxh", str(a.nxh), "--ny", str(a.ny), "--nzo", str(a.nzo),
                     "--px", str(a.px), "--pz", str(a.pz), "--nsteps", str(a.steps), "--no-plot"]
    npts = a.nxo * a.ny * a.nzo + a.nxh * a.ny * (a.nzo // 2)
    summary = (f"{a.preset} preset, O-grid {a.nxo}x{a.ny}x{a.nzo} + H-grid {a.nxh}x{a.ny}x{a.nzo // 2}"
               f" = {npts / 1e6:.2f} M points, px={a.px} pz={a.pz}, {a.steps} steps")
    lvo.setup("naca0012", "NACA0012 overset", cmd, a.px * a.pz, npts, a.out, a.time,
              not a.no_exclusive, summary, restart_every=max(1, a.steps // max(1, a.nout)))


if __name__ == "__main__":
    main()
