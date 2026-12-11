#!/usr/bin/env python3
"""Set up the 3-D overset supersonic cylinder case twice: legacy and optimised solver.

Writes cylinder_case/ (solver_legacy, job "cylinder") and cylinder_case_opt/
(solver, job "cylinder_opt"), each with run.sbatch, plus submit_both.sh. Outputs
of an earlier run are moved to previous_<date>/. See ../tools/legacy_vs_opt.py.

Default (20-core workstation, ~12 GB): mach3 preset (Ma 3, LAD-D2-0),
O-grid 480 x 128 x 64 (implicit) + H-grid 360 x 128 x 32 (RK3) = 5.4 M points,
px = 5, pz = 4 (20 ranks), 20 steps, restart files after 10 and 20 steps.

The case still diverges during the bow-shock start-up (see README, legacy and
optimised alike), so the comparison uses a short run that stops before that:
it measures the cost per step and checks the results, not the physics.

  python3 make_comparison.py [--preset mach2] [--nxo ... --px ... --pz ...]
  ./submit_both.sh
  python3 ../tools/compare_runs.py cylinder_case cylinder_case_opt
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
    ap.add_argument("--preset", choices=["mach3", "mach2"], default="mach3")
    ap.add_argument("--nxo", type=int, default=480)
    ap.add_argument("--nxh", type=int, default=360)
    ap.add_argument("--ny", type=int, default=128)
    ap.add_argument("--nzo", type=int, default=64, help="O-grid span points (H-grid: nzo/2)")
    ap.add_argument("--px", type=int, default=5)
    ap.add_argument("--pz", type=int, default=4)
    ap.add_argument("--steps", type=int, default=20,
                    help="time steps (default 20: the start-up diverges after a few tens)")
    ap.add_argument("--nout", type=int, default=2, help="restart files written (default 2)")
    ap.add_argument("--out", default=HERE)
    lvo.add_common_args(ap)
    a = ap.parse_args()
    lvo.use_site(a)

    gen = os.path.join(HERE, "make_cylinder_overset.py")
    cmd = lambda d: [sys.executable, gen, "-o", d, "--preset", a.preset, "--nxo", str(a.nxo),
                     "--nxh", str(a.nxh), "--ny", str(a.ny), "--nzo", str(a.nzo),
                     "--px", str(a.px), "--pz", str(a.pz), "--nsteps", str(a.steps), "--no-plot"]
    npts = a.nxo * a.ny * a.nzo + a.nxh * a.ny * (a.nzo // 2)
    summary = (f"{a.preset} preset, O-grid {a.nxo}x{a.ny}x{a.nzo} + H-grid {a.nxh}x{a.ny}x{a.nzo // 2}"
               f" = {npts / 1e6:.2f} M points, px={a.px} pz={a.pz}, {a.steps} steps")
    lvo.setup("cylinder", "Cylinder overset", cmd, a.px * a.pz, npts, a.out, a.time,
              not a.no_exclusive, summary, xbatch=a.xbatch, restart_every=max(1, a.steps // max(1, a.nout)))


if __name__ == "__main__":
    main()
