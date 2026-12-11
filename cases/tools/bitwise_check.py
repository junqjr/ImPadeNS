#!/usr/bin/env python3
"""Bitwise regression test: optimised solver vs legacy solver on small cases.

Every optimisation of solver/ is meant to give results bitwise identical to
solver_legacy/. This script runs a few short, small cases with both binaries
and compares their restart files byte by byte. The case set exercises a single
block (Degrez, 2-D and 3-D), overset blocks with holes and an x-periodic
O-grid (NACA0012 supersonic with LAD, cylinder), the implicit y/x/z sweeps and
the RK3 background grid.

  python3 bitwise_check.py                                # both binaries of this repository
  python3 bitwise_check.py --np 12 --pz 3                 # also split the span (3-D cases)
  python3 bitwise_check.py --mpirun "srun" --cases degrez3d naca
  python3 bitwise_check.py --opt-env IMPADENS_YCHUNK=4 --opt-env IMPADENS_XBATCH_ELEMS=65536

Exit status 0 if every restart file is bitwise identical, 1 otherwise.
Run it on the machine and with the compiler you use for production: bitwise
identity is checked for that build only.

With --tol, a build that is not meant to be bitwise identical (other compiler
flags, a different algorithm) passes when the largest difference of every
conserved variable, max|q_new - q_ref| / max|q_ref| (for the momentum
components: / the largest momentum component), is at most TOL; the
differences are printed for every case:

  python3 bitwise_check.py --opt /path/to/variant/codigo --tol 1e-8
"""
import argparse
import glob
import os
import shlex
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
import legacy_vs_opt as lvo  # noqa: E402
sys.path.insert(0, os.path.join(ROOT, "cases", "naca0012"))
NAMES = ["rho", "rho.u1", "rho.u2", "rho.u3", "E"]


def max_rel_diff(pa, pb):
    """Largest max|q_b - q_a| / scale over the grids, per conserved variable.

    The scale is max|q_a| of the variable itself for rho and E, and the largest
    of the three momentum components for each momentum component, so that a
    component that is nearly zero everywhere (rho.u3 of a spanwise-homogeneous
    flow) is not judged against its own round-off."""
    import numpy as np
    from compare_restart import flow_fields
    worst = [0.0] * 5
    for ga, gb in zip(flow_fields(pa), flow_fields(pb)):
        if ga.shape != gb.shape:
            return [float("inf")] * 5
        mom = max(np.abs(ga[..., l]).max() for l in (1, 2, 3))
        for l in range(5):
            ref = mom if l in (1, 2, 3) else np.abs(ga[..., l]).max()
            d = np.abs(ga[..., l] - gb[..., l]).max()
            r = d / ref if ref > 0 else d
            worst[l] = max(worst[l], float(r) if np.isfinite(r) else float("inf"))
    return worst

CASES = ["degrez2d", "degrez3d", "naca", "cylinder"]


def gen_cmd(case, d, px, pz, steps):
    py = sys.executable
    if case == "degrez2d":
        return [py, os.path.join(ROOT, "cases/degrez_sbli/make_degrez_case.py"), "-o", d,
                "--nx", str(40 * px), "--ny", "128", "--px", str(px),
                "--steps", str(steps), "--nout", "2"]
    if case == "degrez3d":
        return [py, os.path.join(ROOT, "cases/degrez_sbli/make_degrez_case.py"), "-o", d,
                "--nx", str(40 * px), "--ny", "128", "--nz", str(8 * pz if pz > 1 else 16),
                "--lz", "0.05", "--px", str(px), "--pz", str(pz), "--steps", str(steps), "--nout", "2"]
    gen = {"naca": "cases/naca0012/make_naca0012_overset.py",
           "cylinder": "cases/cylinder_overset/make_cylinder_overset.py"}[case]
    extra = ["--preset", "supersonic"] if case == "naca" else []
    return [py, os.path.join(ROOT, gen), "-o", d, *extra, "--nxo", str(32 * px), "--nxh", str(24 * px),
            "--ny", "64", "--nzo", str(10 * pz), "--px", str(px), "--pz", str(pz),
            "--nsteps", str(steps), "--no-plot"]


def run(d, exe, np_, mpirun, env):
    for sub in ("output", "2D"):
        os.makedirs(os.path.join(d, sub), exist_ok=True)
    e = dict(os.environ)
    e.update(env)
    t0 = time.time()
    with open(os.path.join(d, "log.txt"), "w") as log:
        # -n: accepted by mpirun (Intel MPI, Open MPI) and srun
        r = subprocess.run(shlex.split(mpirun) + ["-n", str(np_), exe], cwd=d, env=e,
                           stdout=log, stderr=subprocess.STDOUT)
    return r.returncode, time.time() - t0


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--legacy", default=os.path.join(ROOT, "solver_legacy/rome/codigo"))
    ap.add_argument("--opt", default=os.path.join(ROOT, "solver/rome/codigo"))
    ap.add_argument("--cases", nargs="+", choices=CASES, default=CASES)
    ap.add_argument("--np", type=int, default=4, help="MPI ranks (px = np/pz, px >= 4)")
    ap.add_argument("--pz", type=int, default=1, help="ranks in z for the 3-D cases (1 or >= 3)")
    ap.add_argument("--steps", type=int, default=6, help="time steps (restart files at steps/2 and steps)")
    ap.add_argument("--mpirun", default=os.environ.get("IMPADENS_LAUNCHER", "mpirun"),
                    help='launcher, e.g. "mpirun" or "srun" (default $IMPADENS_LAUNCHER, '
                         'set by the site settings of the job scripts, or mpirun)')
    ap.add_argument("--opt-env", action="append", default=[], metavar="KEY=VAL",
                    help="environment of the optimised run (repeatable)")
    ap.add_argument("--workdir", default=os.path.join(HERE, "bitwise_runs"))
    ap.add_argument("--keep", action="store_true", help="keep the run folders")
    ap.add_argument("--tol", type=float, default=0.0,
                    help="pass when max|dq|/max|q| <= TOL for every variable (default 0: bitwise)")
    a = ap.parse_args()

    if a.np % a.pz or a.np // a.pz < 4 or a.pz == 2:
        sys.exit("need px = np/pz >= 4 and pz = 1 or >= 3")
    px = a.np // a.pz
    for exe in (a.legacy, a.opt):
        if not os.access(exe, os.X_OK):
            sys.exit(f"{exe}: not found or not executable (build it first)")
    env_opt = dict(kv.split("=", 1) for kv in a.opt_env)
    os.makedirs(a.workdir, exist_ok=True)

    results = []
    for case in a.cases:
        pz = 1 if case == "degrez2d" else a.pz
        np_ = px * pz
        base = os.path.join(a.workdir, case)
        shutil.rmtree(base, ignore_errors=True)
        leg, opt = os.path.join(base, "legacy"), os.path.join(base, "opt")
        r = subprocess.run(gen_cmd(case, leg, px, pz, a.steps), stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, text=True)
        if r.returncode:
            print(r.stdout)
            sys.exit(f"{case}: case generation failed")
        if case in ("naca", "cylinder"):
            lvo.set_frestart(leg, max(1, a.steps // 2))
        shutil.copytree(leg, opt)
        print(f"{case:9s} ({np_} ranks) ...", end=" ", flush=True)
        rc1, t1 = run(leg, a.legacy, np_, a.mpirun, {})
        rc2, t2 = run(opt, a.opt, np_, a.mpirun, env_opt)
        rst = sorted(os.path.basename(p) for p in glob.glob(os.path.join(leg, "rstfile.*")))
        ok = rc1 == 0 and rc2 == 0 and len(rst) > 0
        detail = []
        for f in rst:
            pa, pb = os.path.join(leg, f), os.path.join(opt, f)
            same = os.path.exists(pb) and open(pa, "rb").read() == open(pb, "rb").read()
            if same:
                detail.append(f"{f} identical")
            elif a.tol > 0 and os.path.exists(pb):
                w = max_rel_diff(pa, pb)
                same = max(w) <= a.tol
                l = max(range(5), key=lambda i: w[i])
                detail.append(f"{f} max rel. diff {w[l]:.1e} ({NAMES[l]})")
            else:
                detail.append(f"{f} DIFFERENT")
            ok &= same
        if rc1 or rc2:
            detail.append(f"exit codes {rc1}/{rc2}, see {base}/*/log.txt")
        print(("PASS" if ok else "FAIL") + f"  legacy {t1:.0f} s, opt {t2:.0f} s  " + ", ".join(detail))
        results.append(ok)
        if ok and not a.keep:
            shutil.rmtree(base, ignore_errors=True)

    what = f"within {a.tol:g} of legacy" if a.tol > 0 else "bitwise identical"
    print(f"\n{sum(results)}/{len(results)} cases {what}")
    sys.exit(0 if all(results) else 1)


if __name__ == "__main__":
    main()
