"""Shared set-up of a legacy-vs-optimised comparison (used by the make_comparison.py
script of each case).

For a case named NAME it writes, inside the output folder,
  NAME_case/      codigo -> solver_legacy/rome/codigo, job name NAME
  NAME_case_opt/  codigo -> solver/rome/codigo,        job name NAME_opt
each with the case files (written by the case generator) and run.sbatch, plus
submit_both.sh, which queues the optimised job after the legacy one so that
the two timings are never taken side by side (write_submit chains several
cases in one script). Outputs of an earlier run are
moved to <folder>/previous_<date>/, not deleted.
"""
import datetime
import glob
import os
import re
import shutil
import socket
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
{exclusive}{site_header}

# {title} -- {what}
# {summary}
echo "Running {title} ({what})"
echo "Job ID: $SLURM_JOB_ID  User: $USER  Tasks: $SLURM_NTASKS  Host: $(hostname)"
echo "Binary: $(readlink -f ./codigo)"

{site_setup}
{env}
date
{launch}
echo "Done"
date
"""

# Machine settings of the generated run.sbatch (--site). The site is guessed
# from the host name (or IMPADENS_SITE) when --site is not given.
SITES = {
    "calc08": dict(
        header="",
        setup="""module load intel-all/2025.2
module load hdf5/gcc/13.2.0/1.12.1
module list

export OMP_NUM_THREADS=1
export I_MPI_PIN=1                 # one rank per physical core
export I_MPI_PIN_DOMAIN=core""",
        launch="mpirun -n $SLURM_NTASKS ./codigo"),
    "jeanzay": dict(
        header="#SBATCH --account={account}\n{qos}{partition}",
        setup="""cd ${{SLURM_SUBMIT_DIR}}
module purge
module load {modules}
module list
ulimit -S -s unlimited

export OMP_NUM_THREADS=1""",
        launch="srun -n $SLURM_NTASKS --cpu-bind=cores ./codigo"),
}
SITE = {"name": "calc08", "account": "", "qos": "", "partition": "",
        "modules": "intel-oneapi-all/2025.1.2 hdf5/1.12.0"}


def default_site():
    s = os.environ.get("IMPADENS_SITE")
    if s:
        return s
    return "jeanzay" if socket.gethostname().startswith("jean-zay") else "calc08"


def use_site(a):
    """Take the site options of add_common_args (call after parse_args)."""
    SITE.update(name=a.site, account=a.account or "", qos=a.qos or "",
                partition=a.partition or "", modules=a.modules)
    if a.site == "jeanzay" and not SITE["account"]:
        proj = os.environ.get("IDRPROJ")
        if not proj:
            sys.exit("--site jeanzay needs --account (e.g. --account abc@cpu)")
        SITE["account"] = proj + "@cpu"


def site_parts():
    st = SITES[SITE["name"]]
    header = st["header"].format(
        account=SITE["account"],
        qos=f"#SBATCH --qos={SITE['qos']}\n" if SITE["qos"] else "",
        partition=f"#SBATCH --partition={SITE['partition']}\n" if SITE["partition"] else "")
    return ("\n" + header.rstrip("\n") if header else "",
            st["setup"].format(modules=SITE["modules"]), st["launch"])

SUBMIT_HEAD = """#!/bin/bash
# Queue the runs one after the other (afterany: even if one fails): for each
# case the legacy run, then the optimised run, so that no two timings are taken
# side by side.
set -e
cd "$(dirname "$0")"
prev=""
submit() {  # submit <folder>: queue run.sbatch of <folder> after the previous job
    local dep=""
    [ -n "$prev" ] && dep="--dependency=afterany:$prev"
    prev=$(cd "$1" && sbatch --parsable $dep run.sbatch)
    echo "$1: job $prev"
}
"""


def write_submit(out, names, fname="submit_both.sh"):
    """Script queuing NAME_case then NAME_case_opt for every name, in a chain."""
    cmp = os.path.relpath(os.path.join(TOOLS, "compare_runs.py"), out)
    path = os.path.join(out, fname)
    with open(path, "w") as f:
        f.write(SUBMIT_HEAD)
        for n in names:
            f.write(f"submit {n}_case\nsubmit {n}_case_opt\n")
        f.write('echo "when they are done:"\n')
        for n in names:
            f.write(f'echo "  python3 {cmp} {n}_case {n}_case_opt"\n')
    os.chmod(path, 0o755)
    return path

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


XBATCH_ENV = """
# x-direction batching of the optimised solver (no effect on the legacy one):
# IMPADENS_XBATCH_ELEMS=1 processes one k-plane per call, as the legacy code,
# keeping the cached LU factors; larger values (solver default 65536 elements)
# batch several k-planes per MPI call. Change it here to compare.
export IMPADENS_XBATCH_ELEMS={xbatch}
"""


def add_common_args(ap, time="04:00:00"):
    ap.add_argument("--time", default=time, help=f"SLURM time limit (default {time})")
    ap.add_argument("--xbatch", type=int, default=1, metavar="N",
                    help="IMPADENS_XBATCH_ELEMS for the optimised run (default 1: x batching off, "
                         "LU cache kept; 0: leave unset, solver default 65536)")
    ap.add_argument("--no-exclusive", action="store_true",
                    help="do not reserve the whole node (timings less reliable)")
    site = default_site()
    ap.add_argument("--site", choices=sorted(SITES), default=site,
                    help=f"machine of the generated job scripts (default here: {site})")
    ap.add_argument("--account", help="SLURM account (Jean Zay: e.g. abc@cpu; default $IDRPROJ@cpu)")
    ap.add_argument("--qos", help="SLURM QoS (Jean Zay: qos_cpu-dev for runs of at most 2 h)")
    ap.add_argument("--partition", help="SLURM partition (Jean Zay: default cpu_p1)")
    ap.add_argument("--modules", default=SITE["modules"],
                    help=f"modules loaded on Jean Zay (default {SITE['modules']})")


def setup(name, title, gen_cmd, ntasks, npoints, out, time, exclusive, summary,
          restart_every=None, submit=True, xbatch=1):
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
        site_header, site_setup, launch = site_parts()
        with open(os.path.join(d, "run.sbatch"), "w") as f:
            f.write(SBATCH.format(job=job, ntasks=ntasks, time=time, what=what, title=title,
                                  summary=summary,
                                  exclusive="#SBATCH --exclusive" if exclusive else "",
                                  site_header=site_header, site_setup=site_setup, launch=launch,
                                  env=XBATCH_ENV.format(xbatch=xbatch)
                                  if tree == "solver" and xbatch > 0 else ""))
    last = r.stdout.strip().splitlines()
    print("\n".join(l for l in last if "written" not in l))
    print(f"{summary}; ~{BYTES_PER_POINT * npoints / 1e9:.0f} GB in total, "
          f"{npoints // ntasks} points per rank\n")
    if submit:
        sub = write_submit(out, [name])
        print(f"submit both runs with: {os.path.relpath(sub)}")
