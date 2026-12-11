# Degrez laminar shock/boundary-layer interaction (single block, implicit)

The laminar oblique shock / boundary-layer interaction of Degrez, Boccadoro & Wendt (J. Fluid Mech. 177, 247–263, 1987), the configuration of the High-Order CFD Workshop case BL2:

- Free stream: M = 2.15, Re = ρU x_sh/μ = 10⁵, T∞ = 288.15 K, γ = 1.4, Pr = 0.72, Sutherland's law.
- Incident shock angle: 30.8°, which gives an overall pressure ratio of 1.55.
- Wall: adiabatic flat plate.
- The flow is steady and two-dimensional.

The case exercises the code path of a single implicit block that is *not* periodic in x: supersonic inflow (`xbc = 200`), PNS outflow (`xbc = 300`), wall at `j = 1`, LAD shock capturing. The turbine set-ups of the papers never use this path, because there the implicit grid is an O-grid.

Only the generator is in the repository. The case files (`*.dat`, about 3 MB for the default grid) are written by `make_degrez_case.py`.

## Files

| File | Purpose |
|---|---|
| `make_degrez_case.py` | Writes `stagrid.dat`, `flags.dat`, `interp.dat`, `metrics.dat`, `steady_3D.dat`, `parameters.inp`, `spongedefs.inp`, `wallbc.inp`, `case.json`. |
| `make_comparison.py` | Sets up the same 3-D case for the legacy and the optimised solver, with `run.sbatch` files and `submit_both.sh`. |
| `make_scaling_cases.py` | Builds strong- or weak-scaling suites (several grids/decompositions, fixed number of steps) and a `run_all.sh`. See *Scaling studies* below. |
| `collect_scaling.py` | Reads the logs of a suite and writes `scaling.csv` (time per step, speed-up, efficiency). |
| `degrez_postprocess.py` | Wall pressure, C_f, separation and reattachment from a restart file. Writes `wall.csv`, `degrez_wall.png` and `degrez_field.png`. With `--residual A B` it compares two restarts to check steadiness. |

## Usage

```bash
python3 make_degrez_case.py -o degrez_case            # 320 x 128, px = 4, CFL 0.5, t = 6 x_sh/U
python3 make_degrez_case.py -o degrez_case --cfl 1.0 --time 20 --nout 20   # what was run below
cd degrez_case && mpirun -np 4 /path/to/codigo
python3 ../degrez_postprocess.py .                   # newest rstfile.*
python3 ../degrez_postprocess.py . --exp degrez_exp.csv   # with your digitised p_w/p_inf
```

CGNS output: the case is one block (`Ngrid = 1`, first record of `stagrid.dat`) with one spanwise plane (`nz = 1`). The solver writes `grid.cgns`, `qoutNNNNNN.cgns` and `funcNNNNNN.cgns` (3-D zones with a single k-plane) and, because `nz = 1`, the proper 2-D files `2D/grid_2D.cgns` and `2D/qoutNNNNNN_2D.cgns` every `fresult2DOut`. Open the `2D/` files in ParaView/Tecplot.

`python3 make_degrez_case.py --help` lists all options: grid size and clustering, domain, wall condition, LAD on/off, sponges, CFL, simulated time and number of restart files.

## Set-up

- **Scaling.** Lengths are scaled by x_sh, so the inviscid shock reaches the wall at x = 1. The domain is x ∈ [0.2, 2.0], y ∈ [0, 0.8].
- **Grid.** x is clustered at x = 1 (min Δx = 3.5·10⁻³). y is exponential, with the first cell 2·10⁻⁴ (first rho-node at 10⁻⁴). The default is 320 × 128 × 1.
- **Inflow (x = 0.2).** The compressible similarity profile (Howarth–Dorodnitsyn, Sutherland's law, solved by `scipy.integrate.solve_bvp`) is imposed below the incident shock, and the Rankine–Hugoniot state above it. BL2 instead starts upstream of the leading edge with a symmetry plane.
- **Initial field.** The similarity profile under the inviscid flow, including the incident and regularly reflected shocks, smeared over about 3 cells.
- **Outflow (x = 2).** PNS outflow plus a 16-point sponge (`Asp` = 200) that damps towards the initial field. The sponge is needed: on its own, the PNS outflow is unstable where the boundary layer is subsonic, and the wall velocity at the last point reverses within ~100 steps.
- **Top boundary.** Generic boundary condition with a 12-point sponge.
- **Wall.** The adiabatic wall is read from `wallbc.inp`. The solver now reads this optional file; without it the wall stays isothermal as before.
- **Time step.** Fixed. `--cfl` is the (U+c) CFL on the finest Δx. CFL 0.5 and 1.0 have been run; earlier attempts at 1.0 diverged before the outflow sponge was added.
- **Partitioning.** px ≥ 4 is required: with px = 2 the non-periodic implicit x-ADI diverged at the first step. y is never split. In 3-D (`--nz > 1`, periodic span `--lz`) the span can be split with `--pz`: pz = 1 or pz ≥ 3, with nz/pz ≥ 8. pz = 2 corrupts memory in the periodic implicit z solver; the solver now stops with an error message instead.
- **3-D time step.** In 3-D the CFL also covers Δz = lz/nz. With Δz < Δx and a z acoustic CFL near 1, the extruded case diverged within ~5 steps. Very coarse wall-normal grids (ny = 64) also diverged in 3-D, so keep ny ≥ 128.

## Legacy vs optimised solver

`make_comparison.py` sets up the same 3-D case twice. `degrez_case/` runs `solver_legacy/rome/codigo` with job name `degrez`, and `degrez_case_opt/` runs `solver/rome/codigo` with job name `degrez_opt`. Each folder gets a `run.sbatch`, and the script also writes `submit_both.sh`, which queues the optimised run after the legacy one so that the two never share the machine. Outputs of an earlier run are moved to `previous_<date>/`, not deleted.

```bash
python3 make_comparison.py        # 640 x 128 x 64 = 5.2 M points, px = 5, pz = 4 (20 ranks), 200 steps
./submit_both.sh
python3 ../tools/compare_runs.py degrez_case degrez_case_opt    # time per step, speed-up, restart files
```

`../tools/compare_runs.py` reads the newest `*.out` of each folder for the timings, using the same method as `collect_scaling.py`. It then compares every restart file the two runs have in common. The two builds should give bitwise-identical restart files: a 3-D 4-rank test was identical. Any difference larger than round-off points to a bug. The default case needs about 12 GB in total. The jobs ask for `--exclusive` so that other jobs don't disturb the timings; use `--no-exclusive` to turn this off.

**x batching of the optimised solver.** Each optimised `run.sbatch` exports `IMPADENS_XBATCH_ELEMS` (default 1: one k-plane per x-direction call, as in the legacy code, with the cached LU factors kept). On calc-08 (ifx), the batched x operators were slower than the legacy ones. Use `--xbatch 65536` (the solver default) or another value to compare, or `--xbatch 0` to leave the variable unset.

**Chunked y-sweep.** The implicit y-sweep of the optimised solver processes the grid lines in chunks of `IMPADENS_YCHUNK` lines (default 32), so that the block matrix of a chunk stays in cache. The results are bitwise identical for any chunk size. On calc-08 (3-D case, 20 ranks, ifx, 50 steps) the sweep gave:

| `IMPADENS_YCHUNK` | legacy | 4 | 8 | 16 | 32 | 64 | 128 |
|---|---|---|---|---|---|---|---|
| s/step | 6.70 | 6.40 | 5.48 | 5.29 | 5.23 | 5.25 | 5.19 |
| speed-up vs legacy | 1 | 1.05 | 1.22 | 1.27 | 1.28 | 1.28 | 1.29 |

All restart files were bitwise identical to legacy. From 16 lines upwards the times are within about 1% of each other, so the default of 32 is the middle of that plateau and keeps the work arrays small (~1.5 KB × 32 × ny per rank). `ychunk_sweep.sbatch` times a range of chunk sizes against the legacy solver on the 3-D case (`CHUNKS="8 16 32" STEPS=40 sbatch ychunk_sweep.sbatch`).

**Other machines.** The test jobs of this folder run on calc-08 and on Jean Zay; see *Machines* in `../tools/README.md` (submit there with `sbatch -A <project>@cpu --ntasks=40 ...`).

**Compiler flags.** `flags_sweep.sbatch` builds the optimised solver with several sets of flags, each in its own copy of `solver/rome` (`make opt OPTFLAGS=... VECFLAGS=... LINKFLAGS=...`, see the makefile). It checks each build against legacy with `bitwise_check.py --tol` and times it on the 3-D case against `base`, the default build. See `../tools/README.md` for how to read the differences of builds that are not bitwise identical.

Variants:
- `base`: the default, `-O2 -fp-model precise`, AVX2;
- `o3`: `-O3`;
- `fast`: `-fp-model fast=1`;
- `o3fast`: both;
- `ipo`: `-O3 -fp-model fast=1 -ipo`;
- `avx512`: AVX-512 with `-qopt-zmm-usage=high`, the default until December 2026;
- `zmmlow`: AVX-512 instructions with 256-bit registers preferred.

```bash
sbatch flags_sweep.sbatch                          # base avx512 zmmlow fast ipo, 30 steps
VARIANTS="base o3 o3fast" REPEAT=2 sbatch flags_sweep.sbatch
```

`REPEAT=n` times each variant n times, interleaved, and the summary gives every time and the mean.

Results on calc-08 (20 ranks, ifx 2025.2, 30 steps, two interleaved runs each, which agreed within 0.5 %). The reference here is the former AVX-512 default:

| Build | s/step | vs AVX-512 | Difference to legacy |
|---|---|---|---|
| AVX-512, `-qopt-zmm-usage=high` (former default) | 4.820 | 1 | bitwise identical |
| AVX-512, `-qopt-zmm-usage=low` | 4.648 | 1.037 | bitwise identical |
| **AVX2 (new default)** | **4.491** | **1.073** | **bitwise identical** |
| AVX2, `-fp-model fast=1` | 4.444 | 1.085 | 3e-14 on the Degrez cases |
| AVX2, `-O3 -fp-model fast=1 -ipo` | 4.395 | 1.097 | 3e-14 |

An earlier single-run sweep with AVX-512 gave 1.01 for `-O3`, 1.03 for `-fp-model fast=1` and 1.03 for `-ipo`.

Why AVX2 is the default:
- On this Xeon it is faster than AVX-512. Part of the gap is the lower core clock under 512-bit registers, since `zmmlow` recovers half of it.
- With `-fp-model precise` the vector width does not change the results, so the build stays bitwise identical to legacy.
- AVX2 is also the instruction set of Irene's AMD Rome nodes.

The fast floating-point model and `-ipo` add only 2.2 % more and give up bitwise identity, so they remain an option (the command is in the makefile).

**Reuse of the implicit operator (`IMPADENS_LHS_REUSE`).** Each BDF2 step does 3 sub-iterations. By default each one rebuilds the implicit operator from the current state and factorizes it, as in legacy. With `IMPADENS_LHS_REUSE=1`, sub-iterations 2 and 3 reuse what the first one built from the state at the start of the step: the eigenvector transforms, the x and z sweeps, and the assembled and factorized block-pentadiagonal y matrices. The right-hand side and the wall and inflow boundary residuals are still recomputed from the current state. See `solver/rome/lhsreuse.f90`.

- **Results:** different from the default solver. With a fixed number of sub-iterations the iterates differ, so this option is off by default.
- **Memory:** about 1 KB more per grid point (the factorized y matrices, 125 numbers per point, plus the operator state).
- **Test mode `IMPADENS_LHS_REUSE=2`:** uses the same storage and the split factorization and solve (`penta1bc_split.f90`, generated from `penta1bc.f90` by `split_penta.py`), but rebuilds every sub-iteration. It must be bitwise identical to legacy.
- **Sub-iteration log:** `IMPADENS_SUBITER_LOG=1` makes rank 0 write `subiter_<grid>.log` with max|Δq| per conserved variable for every sub-iteration. Use it to compare how the sub-iterations converge with different options.

Local test with gfortran on 4 ranks (3-D case 320 × 128 × 32, 10 steps):
- speed: 1.09× faster per step;
- sub-iteration corrections: the same as the default solver's to 3–4 digits (ρu: 1.6·10⁻⁴ → 9·10⁻⁶ → 3·10⁻⁶ in both);
- difference to the default solver after 10 steps: 4·10⁻⁶. That's below the size of the last correction, which the default solver also leaves unconverged.

**Validating a variant.** `validate_variant.sbatch` compares a variant that is not bitwise identical (`NEW_ENV`, `NEW_EXE`) with the reference build. It does three things:
1. checks the variant against legacy on the small cases;
2. runs the 2-D case of *Results* (320 × 128, CFL 1, t = 20) to steady state with both, side by side on 10 cores each, and compares wall pressure, C_f, separation, reattachment and the sub-iteration logs;
3. times the 3-D case, with peak memory.

```bash
sbatch validate_variant.sbatch                                            # IMPADENS_LHS_REUSE=1 vs default
NEW_EXE=$PWD/flags_sweep/ipo/codigo NEW_ENV= sbatch validate_variant.sbatch   # a compiler-flag variant
```

**Profiling.** `profile_vtune.sbatch` runs VTune hotspots on rank 0 for both solvers on the same 3-D case, and writes `hotspots_*.csv` and `summary_*.txt`. VTune needs `kernel.yama.ptrace_scope = 0` while it runs (`sudo sysctl -w kernel.yama.ptrace_scope=0`, set it back to 1 afterwards). Keep `kernel.perf_event_paranoid` at its Ubuntu default of 4 so that VTune uses software sampling. With 1, VTune 2025.2 tried hardware sampling on this CPU and failed with a `pmu-type` error. For a call tree: `vtune -report top-down -r prof_legacy/vt_legacy.* -format csv > topdown_legacy.csv`.

## Scaling studies

The grid size is set with `--nx --ny --nz` (and the domain with `--x0 --x1 --ytop --lz`). The decomposition is set with `--px --pz` (MPI ranks = px·pz). `--steps N` runs exactly N time steps, which is what a benchmark needs.

```bash
# one bigger case
python3 make_degrez_case.py -o big --nx 1280 --ny 256 --nz 64 --lz 0.1 --px 32 --pz 4 --steps 100 --nout 1

# strong scaling: one grid, several decompositions
python3 make_scaling_cases.py strong --grid 1024x128x64 --ranks 4x1 8x1 16x1 16x4 32x4 64x4 -o strong
# weak scaling: same points per rank, the grid grows (x refined, span = nz*dz)
python3 make_scaling_cases.py weak --per-rank 64x128x16 --ranks 4x1 8x1 16x1 16x4 32x4 64x4 -o weak
# add --dry-run to list the cases and their points per rank first

CODIGO=/path/to/codigo MPIRUN=mpirun ./strong/run_all.sh     # MPIRUN=srun on SLURM
python3 collect_scaling.py strong                              # -> strong/scaling.csv
```

`collect_scaling.py` takes the time per step from the time-loop clock that rank 0 prints at each step (`Total sim. time`), leaving out the first 3 steps. So initialisation and the grid/restart output are excluded. Strong efficiency is (t₁·n₁)/(t_N·n_N); weak efficiency is t₁/t_N.

Notes:
- y is not decomposed. In weak scaling only nx and nz grow, so the per-rank cost of the y solves stays the same while the distributed x and z reduced systems grow with px and pz. That is part of what the test measures.
- Refining x shortens the time step. The step count is fixed, so the cost per step is still comparable.
- Rank 0 gathers the whole field for CGNS output and restarts. For very large grids, keep `--nout 1`, and check the memory of the first node.
- Pin the ranks (e.g. `mpirun --bind-to core`, `srun --cpu-bind=cores`), and repeat each run 2–3 times.

## Solver fixes this case needed (in `solver/rome`, both branches)

1. **Periodic x filter in the implicit step.** `imp_341` filtered x with `xfilt`, which is the periodic z filter applied along x. With inflow/outflow x boundaries it mixed the outflow state into the inflow points: on a plain flat plate, density at i = 2 drifted 15–25 % within ~20 steps. Non-periodic x now uses the label-aware `xfilt_everywhere`. Periodic grids are unchanged.
2. **2-D vorticity never computed.** In `fluxevaluate` with `n3 == 1`, the `else` branch of the n3 test also enclosed the ω_z computation. As a result, the vorticity used by the Ducros sensor of the LAD was uninitialised stack memory, and runs diverged at random (typically right after a restart write). 3-D runs are unchanged.
3. **Wall condition at run time.** `wallBC` was a compile-time parameter; it is now read from `wallbc.inp`.

## Results (320 × 128, CFL 1.0, t = 20 x_sh/U, 68 min on 2 cores)

`degrez_postprocess.py` prints these numbers and draws `degrez_wall.png` (wall pressure, C_f) and `degrez_field.png` (pressure, u, and the separation streamline u = 0).

- **Expected features.** The wall pressure shows the upstream-influence rise, the plateau over the bubble and the second rise at reattachment. The wall pressure recovers to p/p∞ ≈ 1.51 at x = 1.7 (inviscid value 1.54).
- **Slow convergence.** The bubble is still growing slowly at t = 20. From t = 8 to t = 16 it grew by 0.017, 0.012, 0.009 and 0.007 per 2 x_sh/U, and by 0.002 per x_sh/U at the end.
- **Steadiness check.** `--residual rstfile.018 rstfile.019` gives max|Δq|/max|q| ≈ 10⁻³ per x_sh/U (10⁻² for ρv).

| | x_S | x_R | L_bubble |
|---|---|---|---|
| t = 20 | 0.776 | 1.243 | 0.467 |
| extrapolated (geometric), t → ∞ | ≈ 0.77 | ≈ 1.25 | ≈ 0.48 |
| Degrez et al. (approx., read from plots) | ≈ 0.78 | ≈ 1.29 | ≈ 0.51 |

The legacy and optimized executables give bitwise-identical restart files on this case (169 steps, CFL 1, LAD on).

Two caveats on the comparison. First, the reference separation and reattachment points are approximate values read from published figures, not tabulated data. Second, this grid is coarse for BL2. Before drawing conclusions, digitise the wall pressure of the paper (`--exp`), run longer, and refine the grid (`--nx 480 --ny 192`).
