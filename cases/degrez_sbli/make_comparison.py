#!/usr/bin/env python3
"""Set up the same 3-D Degrez case twice: legacy and optimised solver.

Writes degrez_case/ (solver_legacy, job "degrez") and degrez_case_opt/
(solver, job "degrez_opt"), each with run.sbatch, plus submit_both.sh that
queues the two jobs one after the other. Outputs of an earlier run are moved to
previous_<date>/. See ../tools/legacy_vs_opt.py.

Default case (fits a 20-core workstation, ~12 GB in total):
  640 x 128 x 64 = 5.2 M points, px = 5, pz = 4 (20 MPI ranks), 200 steps,
  restart files after 100 and 200 steps.

  python3 make_comparison.py                     # default case
  python3 make_comparison.py --nx 1280 --nz 64 --px 10 --pz 4
  ./submit_both.sh                               # then, when both are done:
  python3 ../tools/compare_runs.py degrez_case degrez_case_opt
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
    ap.add_argument("--nx", type=int, default=640)
    ap.add_argument("--ny", type=int, default=128)
    ap.add_argument("--nz", type=int, default=64)
    ap.add_argument("--lz", type=float, default=0.2, help="span (default 0.2: dz > min dx)")
    ap.add_argument("--px", type=int, default=5)
    ap.add_argument("--pz", type=int, default=4)
    ap.add_argument("--steps", type=int, default=200)
    ap.add_argument("--nout", type=int, default=2, help="restart files written (default 2)")
    ap.add_argument("--out", default=HERE)
    lvo.add_common_args(ap)
    a = ap.parse_args()
    lvo.use_site(a)

    gen = os.path.join(HERE, "make_degrez_case.py")
    cmd = lambda d: [sys.executable, gen, "-o", d, "--nx", str(a.nx), "--ny", str(a.ny),
                     "--nz", str(a.nz), "--lz", repr(a.lz), "--px", str(a.px), "--pz", str(a.pz),
                     "--steps", str(a.steps), "--nout", str(a.nout)]
    npts = a.nx * a.ny * a.nz
    summary = (f"{a.nx}x{a.ny}x{a.nz} = {npts / 1e6:.2f} M points, px={a.px} pz={a.pz}, "
               f"{a.steps} steps")
    lvo.setup("degrez", "Degrez SBLI", cmd, a.px * a.pz, npts, a.out, a.time,
              not a.no_exclusive, summary, xbatch=a.xbatch)


if __name__ == "__main__":
    main()
