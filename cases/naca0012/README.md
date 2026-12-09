# NACA0012 test cases

There are two variants:

- **Single block** (`make_naca0012_case.py`): one O-grid out to 10 chords, implicit time integration.
- **Overset, two blocks** (`make_naca0012_overset.py`): the grid strategy of the turbine papers in `papers/`. A body-fitted O-grid with implicit time integration is embedded in a Cartesian H-grid advanced with RK3, and the two exchange data by Hermite interpolation. See [Overset case](#overset-case-two-grids) below.

The single-block case is a small O-grid case for checking that two builds of ImPadeNS give the same results and for comparing their speed. The intended use is the legacy solver against the optimized x-direction Padé solvers (branch `perf/batched-x-pade`).

It is a test and benchmark case, not a validated simulation. The flow starts impulsively from a freestream at Ma = 0.4, Re_U = 5000 and 5° angle of attack, with no inflow turbulence.

## Files

| File | Purpose |
|---|---|
| `make_naca0012_overset.py` | Same inputs for the two-block overset case, including `interp.dat` (donor cells and interpolation coordinates) and the hole/fringe labels; also draws `overset_grid.png`. Its `main()` takes a body hook, which `../cylinder_overset` uses. |
| `make_naca0012_case.py` | Writes every input the solver reads: `stagrid.dat`, `flags.dat`, `interp.dat`, `metrics.dat`, `steady_3D.dat`, `parameters.inp`, `spongedefs.inp`. |
| `compare_restart.py` | Compares two `rstfile.xxx` files: bitwise, then the maximum difference per variable. |
| `make_comparison.py` | Sets up the 3-D overset case for the legacy and the optimised solver, with `run.sbatch` files and `submit_both.sh` (see *Legacy vs optimised on a SLURM machine*). |
| `run_compare.sh` | Generates the case (single block by default, two blocks with `GEN=overset`), runs both executables, compares the restart files and prints the speedup. |

## Grid and metrics

- **Airfoil.** NACA0012, cut where the half-thickness equals 0.01 chord and closed with a circular cap of that radius, so the trailing edge is resolved by about 17 points. Because of the cut, the airfoil ends at x ≈ 0.94.
- **Point distribution.** Surface points are clustered at the leading and trailing edges.
- **O-grid layout.** The O-grid is periodic in x (`xbc = -200`). The wall is the v-node `j = 1` (`ybc(1) = 0`, isothermal wall, the default; an optional `wallbc.inp` containing `adiabatic` switches it). The far field is a circle of radius 10 chords with a sponge (`ybc(2) = 100`).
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

## Legacy vs optimised on a SLURM machine

`make_comparison.py` sets up both presets by default, each with the same overset grid run by the two solvers:

| Folder | Solver | Job name |
|---|---|---|
| `naca0012_supersonic_case/` | `solver_legacy` | `naca0012_supersonic` |
| `naca0012_supersonic_case_opt/` | `solver` | `naca0012_supersonic_opt` |
| `naca0012_subsonic_case/` | `solver_legacy` | `naca0012_subsonic` |
| `naca0012_subsonic_case_opt/` | `solver` | `naca0012_subsonic_opt` |

Each folder gets its own `run.sbatch`. The script also writes `submit_all.sh`, which queues the four runs one after the other so that no two timings are taken side by side. Outputs of an earlier run are moved to `previous_<date>/`, not deleted.

```bash
python3 make_comparison.py      # 480x128x64 O + 360x128x32 H = 5.4 M points, 5x4 ranks, 200 steps, both presets
./submit_all.sh
python3 ../tools/compare_runs.py naca0012_supersonic_case naca0012_supersonic_case_opt
python3 ../tools/compare_runs.py naca0012_subsonic_case naca0012_subsonic_case_opt
```

- **Presets:** supersonic is Mach 2, γ = 1.31, 5° angle of attack, LAD-D2-0 shock capturing. Subsonic is Mach 0.4, γ = 1.4, 5° angle of attack, no LAD.
- **One preset only:** use `--presets subsonic` (or `supersonic`).
- **Other options:** the grid sizes `--nxo --nxh --ny --nzo`, `--px --pz`, `--steps`, `--nout`, `--time` and `--no-exclusive`.
- **Shared code:** the machinery is in `../tools/legacy_vs_opt.py`.

## Constraints of the legacy solver

These all come from the existing code, not from the optimization:

- **`px >= 3`.** With a periodic x direction and `px = 2`, the reduced periodic system in the implicit x-ADI sweep (`MPI_pentaPeriodicM` → `polydiagonal_periodic_serial`) goes out of bounds and the run crashes.
- **`pz = 1` or `pz >= 3`.** The same problem occurs in z with `pz = 2`.
- **Divisibility.** `nx` must be divisible by `px` and `nz` by `pz`.
- **CGNS output is skipped for one block.** The CGNS writers are written for 2 blocks, so for the single-block case they print a warning and skip writing (guard added in `writeout_CGNS_full.f90` / `writeoutavg2D.f90`). The overset case writes CGNS normally. Use the restart file for comparisons in both cases.
- **Timing ramp.** With `fact_CFL >= 0`, dt starts at 1e-7 and grows by 10 % per step. The case therefore uses a fixed dt (`fact_CFL = -1`), so both runs take exactly the same steps.

## What to look at for the speedup

The optimization cuts the number of MPI messages and collectives in the x direction. The gain shows up when communication latency matters:

- many ranks in x (large `px`), and x-communicators spanning nodes;
- several k-planes per rank (`nz/pz` well above 1).

- **Batch size.** The batching has a cost: the work arrays of `MPI_pade_*` grow with the batch, and when they leave the cache the arithmetic slows down (up to about 2× on the x operators for very large batches). The default batch (`xbatch_max_elems = 65536` elements) is conservative. You can override it at run time with the environment variable `IMPADENS_XBATCH_ELEMS`. `IMPADENS_XBATCH_ELEMS=1` turns the batching off (one k-plane per call, as in the legacy code) while keeping the cached LU factors and system sizes. Scan a few values, e.g. 32768 to 1048576, with `solver/tests/xbench.F90` or with the full case on Irene to find the best trade-off for your `px` and node placement.

A wall-time comparison on a single node with few ranks will show little difference. A run with tens to hundreds of ranks on Irene Rome is more representative. An MPI profile, for example Intel APS or `I_MPI_STATS=ipm`, shows the reduction in the number of calls directly.

## Overset case (two grids)

This follows the two-block strategy described in Lui et al. (2022) and Hamada et al. (2024, 2026), applied to an isolated NACA0012:

| | Grid 1: O-grid | Grid 2: H-grid |
|---|---|---|
| Role | body-fitted, resolves the boundary layer | Cartesian background, boundary conditions |
| Default size | 256 × 96 × 16 | 192 × 96 × 8 (half the spanwise points, as in the papers) |
| Time integration | implicit Beam–Warming (`tscheme = 1`) | third-order Runge–Kutta (`tscheme = 0`) |
| ξ1 / x | periodic around the airfoil (`xbc = -200`) | inflow `xbc(1) = 200` (state fixed at i = 1) + sponge, outflow `xbc(2) = 400` (extrapolation) + sponge, x ∈ [−2.5, 3.5] |
| ξ2 / y | wall at v-node j = 1 (`ybc(1) = 0`); outer rows (default 4) interpolated from the H-grid | periodic (`ybc = -200`), pitch 3 chords, so effectively a widely spaced cascade |
| Overlap | — | hole where the O-grid is; a fringe of 3 points around the hole is interpolated from the O-grid |

- **Interpolation.** The solver's 4th-order Hermite scheme (`interface.f90`) needs, for every receiving rho-node, a donor cell `(ip, jp)` and the offset `(ξ, η)` from the centre of that cell, in [−0.5, 0.5]. The generator computes them by inverting the analytic O-grid mapping and the analytic H-grid stretching. It sizes the hole so that every donor cell is made only of active points (no hole and no receiver points). The donors and coordinates were checked by interpolating a smooth analytic field from one grid to the other: the error is about 5e−6.
- **Same Ny for both grids.** The solver assumes all blocks have the same number of points in ξ2; the papers also use 280 for both. Use `--ny` to set it.
- **Spanwise points.** The H-grid uses `nz/2` spanwise points (`interface.f90` supports Nz_H = Nz_O/2), so `pz` must divide `nz/2`.
- **Time step.** Both grids share one dt, set by the smaller of:
  - the acoustic CFL on the explicit H-grid (`--cfl`, default 0.6);
  - a CFL along the wall on the O-grid (`--cflo`, default 1.5). This second limit is empirical: on this grid the implicit O-grid diverged at the trailing edge with dt about 2.7 times larger. The default gives dt ≈ 2e−3; 150 steps ran without problems.
- **Flow conditions (default subsonic preset).** Ma = 0.4 with the solver's "supersonic" inflow condition, which fixes the full state at i = 1. That is acceptable for a code test thanks to the sponges, but it is not a characteristic subsonic inflow. Use the supersonic preset below for the papers' regime.

### Supersonic preset (shock capturing)

`--preset supersonic` sets up the case to stress the localized artificial diffusivity (LAD):

| Setting | Value | Source |
|---|---|---|
| Ma, γ, Pr, Sutherland constant | 2.0, 1.31, 0.747, 0.07182 | papers |
| Wall | isothermal, Tw/T∞ = 0.75 (cooled) | papers |
| LAD | D2-0: artificial bulk viscosity (Cβ = 1.75) + artificial conductivity (Cκ = 0.01), no artificial shear viscosity | papers (method); coefficients from Kawai et al. 2010 |
| Re_U | 10,000 | lowered from 200,000 so the coarse test grid resolves the wall |
| Grids | O 192 × 64 × 16, H 160 × 64 × 8 | small enough to run locally |

- **Variants and overrides.** `--lad full` adds the artificial shear viscosity (Cμ = 0.002). `--lad off` removes shock capturing. Every value in the preset can be overridden with its own option.
- **What the flow does.** A bow shock forms ahead of the blunt leading edge. It crosses the O-grid, the interpolation fringes and the H-grid, then wraps through the periodic y boundaries, and trailing-edge shocks and the startup vortex follow. So the LAD sensors, the 4th derivatives (`xder4coll`/`zder4coll`) and the Gaussian filters (`xgaussfilt`) all work on strong shocks in both grids. The run was stable for 600 steps (t ≈ 0.73).
- **z-planes per rank.** `zder4coll` (used by the LAD) exchanges 5 halo planes in z. Each rank therefore needs at least 5 z-planes of the H-grid (`nzo/2/pz >= 5`); the generator checks this. With fewer planes the legacy code reads past the end of the array.

```bash
python3 make_naca0012_overset.py --preset supersonic -o naca0012_m2 --nsteps 400
GEN=overset LEGACY=... OPT=... MPIRUN=ccc_mprun ./run_compare.sh --preset supersonic --nxo 384 --nxh 320 --ny 128 --nzo 40 --px 16 --pz 4 --nsteps 200
```


```bash
python3 make_naca0012_overset.py -o naca0012_overset --px 4 --pz 1 --nsteps 50
# or, inside a job:
GEN=overset LEGACY=... OPT=... MPIRUN=ccc_mprun ./run_compare.sh --nxo 512 --nxh 384 --ny 192 --nzo 48 --px 16 --pz 3
```

Solver fixes needed to run a 2-block case of a different size than the turbine (in `writeout_CGNS_full.f90`):

- the CGNS zone sizes were hard-coded to 1680/960 and now come from the grid sizes;
- an uninitialised index `kk` (`nzones_aux(kk-1)`) was replaced by `igrid`;
- the function-file array `q`/`qout` is allocated with `Nx_max+1`, because the periodic gap column `n1+1` is written into it.
