# NACA0012 test case

This is a small single-block O-grid case for checking that two builds of ImPadeNS give the same results and for comparing their speed. The intended use is the legacy solver against the optimized x-direction Padé solvers (branch `perf/batched-x-pade`).

It is a test and benchmark case, not a validated simulation. The flow starts impulsively from a freestream at Ma = 0.4, Re_U = 5000 and 5° angle of attack, with no inflow turbulence.

## Files

| File | Purpose |
|---|---|
| `make_naca0012_case.py` | Writes every input the solver reads: `stagrid.dat`, `flags.dat`, `interp.dat`, `metrics.dat`, `steady_3D.dat`, `parameters.inp`, `spongedefs.inp`. |
| `compare_restart.py` | Compares two `rstfile.xxx` files: bitwise, then the maximum difference per variable. |
| `run_compare.sh` | Generates the case, runs both executables, compares the restart files and prints the speedup. |

## Grid and metrics

- **Airfoil.** NACA0012, cut where the half-thickness equals 0.01 chord and closed with a circular cap of that radius, so the trailing edge is resolved by about 17 points. Because of the cut, the airfoil ends at x ≈ 0.94.
- **Point distribution.** Surface points are clustered at the leading and trailing edges.
- **O-grid layout.** The O-grid is periodic in x (`xbc = -200`). The wall is the v-node `j = 1` (`ybc(1) = 0`, isothermal wall as hard-wired in `runmode_mod`). The far field is a circle of radius 10 chords with a sponge (`ybc(2) = 100`).
- **Mapping.** The mapping is analytic: a trigonometric series along the airfoil and closed form in the wall-normal direction. So `dydx`, `g^ij`, `g_ij`, `sqrt(g)` and the Christoffel symbols are exact at the rho-, u-, v- and corner nodes.
- **Conventions.** The generator follows the conventions it reads from the sources: ds = 1, u-node at i−1/2, v-node at j−1/2, location index 1 = rho, 2 = u, 3 = v, 4 = corner, and `dydx = (x_ξ, x_η, y_ξ, y_η)`.
- **Your own preprocessor.** If you have one, check its `metrics.dat` against this one on the same grid before relying on the case for physics.

## Usage

```bash
# 1. generate (defaults: 256 x 96 x 16 points, px = 4, pz = 1, 50 steps of dt = 2e-3)
python3 make_naca0012_case.py -o naca0012_case --px 4 --pz 1 --nsteps 50

# 2. run each executable in its own copy of the case folder, with px*pz MPI tasks
# 3. compare
python3 compare_restart.py legacy/rstfile.000 opt/rstfile.000
```

Or do all three steps at once inside a job allocation:

```bash
LEGACY=$HOME/impadens-legacy/solver/rome/codigo \
OPT=$HOME/impadens-opt/solver/rome/codigo \
MPIRUN=ccc_mprun ./run_compare.sh --nx 512 --ny 128 --nz 64 --px 16 --pz 4 --nsteps 50
```

The restart file `rstfile.000` is written at the last step (`frestart = nsteps`). It holds the full conserved field. The two runs should be bitwise identical. On different compilers or flags, expect at most round-off differences.

## Constraints of the legacy solver

These all come from the existing code, not from the optimization:

- **`px >= 3`.** With a periodic x direction and `px = 2`, the reduced periodic system in the implicit x-ADI sweep (`MPI_pentaPeriodicM` → `polydiagonal_periodic_serial`) goes out of bounds and the run crashes.
- **`pz = 1` or `pz >= 3`.** The same problem occurs in z with `pz = 2`.
- **Divisibility.** `nx` must be divisible by `px` and `nz` by `pz`.
- **CGNS output is skipped.** The CGNS writers are hard-wired for the 2-block turbine setup, so for this single-block case they print a warning and skip writing (guard added in `writeout_CGNS_full.f90` / `writeoutavg2D.f90`). Use the restart file for comparisons.
- **Timing ramp.** With `fact_CFL >= 0`, dt starts at 1e-7 and grows by 10 % per step. The case therefore uses a fixed dt (`fact_CFL = -1`), so both runs take exactly the same steps.

## What to look at for the speedup

The optimization cuts the number of MPI messages and collectives in the x direction. The gain shows up when communication latency matters:

- many ranks in x (large `px`), and x-communicators spanning nodes;
- several k-planes per rank (`nz/pz` well above 1).

A wall-time comparison on a single node with few ranks will show little difference. A run with tens to hundreds of ranks on Irene Rome is more representative. An MPI profile, for example Intel APS or `I_MPI_STATS=ipm`, shows the reduction in the number of calls directly.
