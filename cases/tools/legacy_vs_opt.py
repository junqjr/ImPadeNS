"""Shared set-up of a legacy-vs-optimised comparison (used by the make_comparison.py
script of each case).

For a case named NAME it writes, inside the output folder,
  NAME_case/      codigo -> solver_legacy/rome/codigo, job name NAME
  NAME_case_opt/  codigo -> solver/rome/codigo,        job name NAME_opt
each with the case files (written by the case generator) and run.sbatch, plus
submit_both.sh, which queues the optimised job after the legacy one so that
the two timings are never taken side by side. Outputs of an earlier run are
moved to <folder>/previous_<date>/, not deleted.
"""
import datetime
import glob
import os
import re
import shutil
import subprocess
import sys

TOOLS = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(TOOLS, "..", ".."))
BYTES_PER_POINT = 2.3e3      # measured resident memory of the solver per grid point

SBATCH = """#!/bin/bash
#SBATCH --job-name={job}
#SBATCH --output=%x_%j.out
#SBATCH --ntasks={ntasks}
#SBATCH --cpus-per-task=1
#SBATCH --hint=nomultithread
#SBATCH --time={time}
{exclusive}

# {title} -- {what}
# {summary}
echo "Running {title} ({what})"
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
j1=$(cd {name}_case && sbatch --parsable run.sbatch)
j2=$(cd {name}_case_opt && sbatch --parsable --dependency=afterany:$j1 run.sbatch)
echo "legacy job $j1, optimised job $j2 (starts after $j1)"
echo "when both are done:  python3 {cmp} {name}_case {name}_case_opt"
"""

OLD = ["rstfile.*", "*.cgns", "*.out", "lis_file.txt", "log.txt", "output", "2D", "fort.*"]


def stash_old(d):
    found = [p for pat in OLD for p in glob.glob(os.path.join(d, pat))]
    if not found:
        return
    dst = os.path.join(d, "previous_" + datetime.datetime.now().strftime("%Y%m%d_%H%M%S"))
    os.makedirs(dst)
    for p in found:
        shutil.move(p, dst)
    print(f"  {len(found)} outputs of an earlier run moved to {os.path.relpath(dst)}")


def set_frestart(d, every):
    """Write a restart file every `every` steps (parameters.inp line 'frestart')."""
    p = os.path.join(d, "parameters.inp")
    s = open(p).read()
    s, n = re.subn(r"(?m)^\s*\d+(\s+frestart)", lambda m: f"{every}{m.group(1)}", s)
    if n == 1:
        open(p, "w").write(s)


def add_common_args(ap, time="04:00:00"):
    ap.add_argument("--time", default=time, help=f"SLURM time limit (default {time})")
    ap.add_argument("--no-exclusive", action="store_true",
                    help="do not reserve the whole node (timings less reliable)")


def setup(name, title, gen_cmd, ntasks, npoints, out, time, exclusive, summary,
          restart_every=None):
    """gen_cmd(folder) -> list: the generator command writing the case into folder."""
    for suffix, job, tree, what in (("_case", name, "solver_legacy", "legacy solver"),
                                    ("_case_opt", name + "_opt", "solver", "optimised solver")):
        d = os.path.join(out, name + suffix)
        print(f"{name + suffix}: {what}")
        if os.path.isdir(d):
            stash_old(d)
        r = subprocess.run(gen_cmd(d), stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
        if r.returncode:
            sys.exit(r.stdout)
        if restart_every:
            set_frestart(d, restart_every)
        for sub in ("output", "2D"):
            os.makedirs(os.path.join(d, sub), exist_ok=True)
        exe = os.path.join(ROOT, tree, "rome", "codigo")
        link = os.path.join(d, "codigo")
        if os.path.lexists(link):
            os.remove(link)
        os.symlink(os.path.relpath(exe, d), link)
        if not os.path.exists(exe):
            print(f"  note: {tree}/rome/codigo is not built yet")
        with open(os.path.join(d, "run.sbatch"), "w") as f:
            f.write(SBATCH.format(job=job, ntasks=ntasks, time=time, what=what, title=title,
                                  summary=summary,
                                  exclusive="#SBATCH --exclusive" if exclusive else ""))
    last = r.stdout.strip().splitlines()
    sub = os.path.join(out, "submit_both.sh")
    with open(sub, "w") as f:
        f.write(SUBMIT.format(name=name,
                              cmp=os.path.relpath(os.path.join(TOOLS, "compare_runs.py"), out)))
    os.chmod(sub, 0o755)
    print("\n" + "\n".join(l for l in last if "written" not in l))
    print(f"{summary}; ~{BYTES_PER_POINT * npoints / 1e9:.0f} GB in total, "
          f"{npoints // ntasks} points per rank")
    print(f"submit both runs with: {os.path.relpath(sub)}")
