#!/usr/bin/env python3
"""Set up the same 3-D Degrez case twice, for the legacy and the optimised solver.

Creates (inside --out, default: this folder)
  degrez_case/      codigo -> solver_legacy/rome/codigo, job name "degrez"
  degrez_case_opt/  codigo -> solver/rome/codigo,        job name "degrez_opt"
each with the case files and a run.sbatch, plus submit_both.sh that queues the
two jobs one after the other (so they never share the machine).

Outputs of an earlier run (rstfile.*, *.cgns, *.out, lis_file.txt, output/, 2D/)
are moved to <case>/previous_<date>/ instead of being deleted.

Default case (fits a 20-core workstation, ~12 GB in total):
  640 x 128 x 64 = 5.2 M points, px = 5, pz = 4 (20 MPI ranks), 200 steps,
  restart files after 100 and 200 steps.

  python3 make_comparison.py                     # default case
  python3 make_comparison.py --nx 1280 --nz 64 --px 10 --pz 4 --ntasks 40
  ./submit_both.sh                               # then, when both are done:
  python3 compare_runs.py degrez_case degrez_case_opt
"""
import argparse
import datetime
import glob
import json
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))

SBATCH = """#!/bin/bash
#SBATCH --job-name={job}
#SBATCH --output=%x_%j.out
#SBATCH --ntasks={ntasks}
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --time={time}
{exclusive}

# {what}: {nx} x {ny} x {nz} points, px = {px}, pz = {pz}, {steps} steps
echo "Running Degrez test case ({what})"
echo "Job ID: $SLURM_JOB_ID  User: $USER  Tasks: $SLURM_NTASKS  Host: $(hostname)"
echo "Binary: $(readlink -f ./codigo)"

module load intel-all/2025.2
module load hdf5/gcc/13.2.0/1.12.1
module list

export OMP_NUM_THREADS=1
export I_MPI_PIN=1                 # one rank per physical core
export I_MPI_PIN_DOMAIN=core

date
mpirun -np $SLURM_NTASKS ./codigo
echo "Done"
date
"""

SUBMIT = """#!/bin/bash
# Queue the legacy run, then the optimised run after it (afterany: even if the
# first one fails), so that the two timings are not taken side by side.
set -e
cd "$(dirname "$0")"
j1=$(cd degrez_case && sbatch --parsable run.sbatch)
j2=$(cd degrez_case_opt && sbatch --parsable --dependency=afterany:$j1 run.sbatch)
echo "legacy job $j1, optimised job $j2 (starts after $j1)"
echo "when both are done:  python3 {cmp} degrez_case degrez_case_opt"
"""

OLD = ["rstfile.*", "*.cgns", "*.out", "lis_file.txt", "output", "2D", "fort.*"]


def stash_old(d):
    found = [p for pat in OLD for p in glob.glob(os.path.join(d, pat))]
    if not found:
        return
    dst = os.path.join(d, "previous_" + datetime.datetime.now().strftime("%Y%m%d_%H%M%S"))
    os.makedirs(dst)
    for p in found:
        shutil.move(p, dst)
    print(f"  {len(found)} outputs of an earlier run moved to {os.path.relpath(dst)}")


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
    ap.add_argument("--time", default="04:00:00", help="SLURM time limit")
    ap.add_argument("--no-exclusive", action="store_true",
                    help="do not reserve the whole node (timings less reliable)")
    ap.add_argument("--out", default=HERE)
    a = ap.parse_args()

    ntasks = a.px * a.pz
    gen = os.path.join(HERE, "make_degrez_case.py")
    cases = [("degrez_case", "degrez", "solver_legacy", "legacy solver"),
             ("degrez_case_opt", "degrez_opt", "solver", "optimised solver")]
    for name, job, tree, what in cases:
        d = os.path.join(a.out, name)
        print(f"{name}: {what}")
        if os.path.isdir(d):
            stash_old(d)
        subprocess.run([sys.executable, gen, "-o", d, "--nx", str(a.nx), "--ny", str(a.ny),
                        "--nz", str(a.nz), "--lz", repr(a.lz), "--px", str(a.px), "--pz", str(a.pz),
                        "--steps", str(a.steps), "--nout", str(a.nout)], check=True,
                       stdout=subprocess.DEVNULL)
        os.makedirs(os.path.join(d, "output"), exist_ok=True)
        os.makedirs(os.path.join(d, "2D"), exist_ok=True)
        exe = os.path.join(ROOT, tree, "rome", "codigo")
        link = os.path.join(d, "codigo")
        if os.path.lexists(link):
            os.remove(link)
        os.symlink(os.path.relpath(exe, d), link)
        if not os.path.exists(exe):
            print(f"  note: {os.path.relpath(exe, a.out)} is not built yet (make in {tree}/rome)")
        with open(os.path.join(d, "run.sbatch"), "w") as f:
            f.write(SBATCH.format(job=job, ntasks=ntasks, time=a.time, what=what,
                                  exclusive="" if a.no_exclusive else "#SBATCH --exclusive",
                                  nx=a.nx, ny=a.ny, nz=a.nz, px=a.px, pz=a.pz, steps=a.steps))

    sub = os.path.join(a.out, "submit_both.sh")
    with open(sub, "w") as f:
        f.write(SUBMIT.format(cmp=os.path.relpath(os.path.join(HERE, "compare_runs.py"), a.out)))
    os.chmod(sub, 0o755)

    c = json.load(open(os.path.join(a.out, "degrez_case", "case.json")))
    npts = a.nx * a.ny * a.nz
    print(f"\n{a.nx} x {a.ny} x {a.nz} = {npts / 1e6:.2f} M points on {ntasks} ranks "
          f"({npts // ntasks} points/rank, ~{2.3e3 * npts / 1e9:.0f} GB in total); "
          f"{a.steps} steps, dt = {c['dt']:.3e}")
    print(f"submit both runs with: {os.path.relpath(sub)}")


if __name__ == "__main__":
    main()
