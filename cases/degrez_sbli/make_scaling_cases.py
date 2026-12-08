#!/usr/bin/env python3
"""Build a strong- or weak-scaling suite of Degrez cases for ImPadeNS.

Each case is made with make_degrez_case.py and runs a fixed number of time
steps (--steps), so the timings measure cost per step, not physics.

Decomposition rules of the solver (checked here):
  * MPI ranks = px * pz; y is never split
  * px >= 4 and nx / px >= 8   (non-periodic implicit x solver)
  * pz = 1 or pz >= 3, nz / pz >= 8 (periodic implicit z solver; pz = 2 fails)

Strong scaling: one grid, several decompositions.
  python3 make_scaling_cases.py strong --grid 1024x128x64 \\
      --ranks 4x1 8x1 16x1 16x4 32x4 -o strong

Weak scaling: the same points per rank, the grid grows with the decomposition
(x is refined over the same plate length; the span grows as nz * dz).
  python3 make_scaling_cases.py weak --per-rank 64x128x16 \\
      --ranks 4x1 8x1 16x1 16x4 32x4 -o weak

Then run all cases (adapt the launcher, e.g. "srun" on a cluster):
  CODIGO=/path/to/codigo MPIRUN="mpirun" ./strong/run_all.sh
and collect the timings:
  python3 collect_scaling.py strong
"""
import argparse
import os
import stat
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def triple(s):
    v = [int(t) for t in s.lower().split("x")]
    if len(v) != 3:
        raise argparse.ArgumentTypeError("expected NXxNYxNZ, e.g. 1024x128x64")
    return v


def pair(s):
    v = [int(t) for t in s.lower().split("x")]
    if len(v) != 2:
        raise argparse.ArgumentTypeError("expected PXxPZ, e.g. 8x4")
    return v


def check(nx, nz, px, pz):
    if px < 4 or nx % px or nx // px < 8:
        return f"px={px}: needs px >= 4, nx divisible by px and nx/px >= 8 (nx={nx})"
    if pz == 2 or pz < 1:
        return "pz = 2 is not supported (use 1 or >= 3)"
    if pz > 1 and (nz % pz or nz // pz < 8):
        return f"pz={pz}: needs nz divisible by pz and nz/pz >= 8 (nz={nz})"
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["strong", "weak"])
    ap.add_argument("--grid", type=triple, default=[1024, 128, 64],
                    help="strong: global grid NXxNYxNZ (default 1024x128x64)")
    ap.add_argument("--per-rank", type=triple, default=[64, 128, 16],
                    help="weak: points per rank NXxNYxNZ; NY is the full height "
                         "since y is not split (default 64x128x16)")
    ap.add_argument("--ranks", type=pair, nargs="+",
                    default=[[4, 1], [8, 1], [16, 1], [16, 4], [32, 4]],
                    help="decompositions PXxPZ (default 4x1 8x1 16x1 16x4 32x4)")
    ap.add_argument("--steps", type=int, default=50, help="time steps per run (default 50)")
    ap.add_argument("--cfl", type=float, default=0.5)
    ap.add_argument("--lz", type=float, default=0.05, help="strong: span (default 0.05)")
    ap.add_argument("--dz", type=float, default=0.05 / 16,
                    help="weak: spanwise spacing, the span grows as nz*dz (default 0.05/16)")
    ap.add_argument("-o", "--out", default=None, help="suite directory (default: the mode)")
    ap.add_argument("--dry-run", action="store_true", help="only list the cases")
    args = ap.parse_args()
    out = args.out or args.mode

    cases = []
    for px, pz in args.ranks:
        if args.mode == "strong":
            nx, ny, nz = args.grid
        else:
            nx, ny, nz = args.per_rank[0] * px, args.per_rank[1], args.per_rank[2] * pz
        err = check(nx, nz, px, pz)
        if err:
            sys.exit(f"{px}x{pz}: {err}")
        cases.append((px, pz, nx, ny, nz, f"np{px * pz:05d}_px{px}_pz{pz}_{nx}x{ny}x{nz}"))

    print(f"{args.mode} scaling, {args.steps} steps per run:")
    for px, pz, nx, ny, nz, name in cases:
        print(f"  {name}: {px * pz:5d} ranks, {nx * ny * nz / 1e6:8.3f} M points, "
              f"{nx * ny * nz // (px * pz):9d} points/rank")
    if args.dry_run:
        return

    os.makedirs(out, exist_ok=True)
    gen = os.path.join(HERE, "make_degrez_case.py")
    for px, pz, nx, ny, nz, name in cases:
        lz = args.lz if args.mode == "strong" else nz * args.dz
        cmd = [sys.executable, gen, "-o", os.path.join(out, name), "--nx", str(nx), "--ny", str(ny),
               "--nz", str(nz), "--lz", repr(lz), "--px", str(px), "--pz", str(pz),
               "--steps", str(args.steps), "--cfl", str(args.cfl), "--nout", "1"]
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)

    run = os.path.join(out, "run_all.sh")
    with open(run, "w") as f:
        f.write("#!/bin/bash\n"
                "# Runs every case of the suite one after the other.\n"
                "#   CODIGO=/path/to/codigo MPIRUN=mpirun ./run_all.sh\n"
                "# On a SLURM cluster use MPIRUN=srun (and size the allocation to the largest case).\n"
                "set -u\n"
                'CODIGO=${CODIGO:?set CODIGO to the solver executable}\n'
                'MPIRUN=${MPIRUN:-mpirun}\n'
                'cd "$(dirname "$0")"\n')
        for px, pz, nx, ny, nz, name in cases:
            f.write(f'echo "== {name} ({px * pz} ranks)"\n'
                    f'(cd {name} && $MPIRUN -np {px * pz} "$CODIGO" > log.txt 2>&1) '
                    f'|| echo "   failed, see {name}/log.txt"\n')
    os.chmod(run, os.stat(run).st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    print(f"suite written to {out}/ ; run it with: CODIGO=/path/to/codigo {run}")


if __name__ == "__main__":
    main()
