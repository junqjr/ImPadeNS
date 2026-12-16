# Shared case tools

| File | Purpose |
|---|---|
| `legacy_vs_opt.py` | Used by each case's `make_comparison.py`. It writes `<case>_case/` (legacy solver, job `<case>`) and `<case>_case_opt/` (optimised solver, job `<case>_opt`), each with a `run.sbatch`, plus `submit_both.sh`, which chains the two jobs. `write_submit` chains several cases in one script, as `naca0012/make_comparison.py` does with `submit_all.sh`. |
| `compare_runs.py` | Compares two runs: time per step, total wall time, speed-up, and the differences between their common restart files. |
| `cgns_slices.py` | Draws 2-D cuts of the CGNS output as PNG images, and optionally MP4 movies: Mach number, p, T, ρ, u, numerical schlieren or \|∇ρ\|. It cuts every block of an overset case and masks the hole. It needs only h5py and matplotlib, no ParaView. |
| `bitwise_check.py` | Regression test: runs short, small cases (Degrez 2-D and 3-D, NACA overset, cylinder) with both solvers and checks that the restart files are bitwise identical. Run it after every change to `solver/`, on the production machine and compiler. |
| `runlog.py` | Reads the time per step from a solver log. Also used by `degrez_sbli/collect_scaling.py`. |

The `run.sbatch` template loads the calc-08 modules (`intel-all/2025.2`, `hdf5/gcc/13.2.0/1.12.1`); edit `legacy_vs_opt.py` for another machine.

## Cut planes and movies (`cgns_slices.py`)

```bash
python3 cgns_slices.py naca0012_case_opt --var mach schlieren p T      # every qout file, mid-span plane
python3 cgns_slices.py degrez_case_opt/qout000002.cgns --var schlieren --window 0.3,1.9,0,0.4
python3 cgns_slices.py cylinder_case_opt --var mach --movie --clim mach=0,3.5
python3 cgns_slices.py degrez_case_opt --2d --var p                    # span-averaged 2D/ files
python3 cgns_slices.py naca0012_case_opt --cut j=1 --var p             # wall map (arc length x span)
```

- **Cuts:** `z` (mid-span, the default), `z=VALUE`, `k=N`, `j=N` or `i=N`, where `N` is an index or `mid`.
- **Variables:** Mach number, p/p∞, T/T∞, ρ/ρ∞ and u/U∞ come from the solver scaling (ρ∞ = 1, c∞ = 1, p∞ = 1/γ). γ is read from `parameters.inp`.
- **Schlieren:** `schlieren` is exp(−K|∇ρ|/G), where G is the 99th percentile of |∇ρ| over all frames. The wall layers saturate, and shocks show as dark lines. Tune it with `--schlieren-k` and `--schlieren-ref`.
- **Colour scales:** within one call, each variable uses the same colour range in every file, so movie frames can be compared. Set a range by hand with `--clim mach=0,3`.
- **Overset hole:** the hole points come from `flags.dat` in the run folder, because the CGNS `Iblank` field does not mark them.
- **Output:** images go to `<run folder>/png/` (change it with `--outdir`). `--movie` also needs `ffmpeg`.
- **File format:** the files must be HDF5 CGNS, which is the CGNS default. Convert ADF files with `adf2hdf`.

## Bitwise regression test (`bitwise_check.py`)

```bash
python3 bitwise_check.py                       # both binaries of this repository, 4 ranks, all cases
python3 bitwise_check.py --np 12 --pz 3        # also split the span in the 3-D cases
python3 bitwise_check.py --opt-env IMPADENS_YCHUNK=5 --opt-env IMPADENS_XBATCH_ELEMS=65536
```

It prints PASS or FAIL per case, and its exit status is 0 only if every restart file is identical. A few minutes on calc-08. Failed cases are kept in `bitwise_runs/` for inspection.

**Builds that are not meant to be bitwise identical** (other compiler flags, a changed algorithm): with `--tol`, a case passes when the largest difference of every conserved variable is at most the tolerance. Differences are measured as `max|q - q_legacy| / max|q_legacy|`; the three momentum components are scaled by the largest of them, so that ρu3 of a spanwise-homogeneous flow, which is close to zero everywhere, is not compared with its own round-off.

```bash
python3 bitwise_check.py --opt /path/to/variant/codigo --tol 1e-8
```

The cases react very differently to round-off. In a local test with gfortran, a build at `-O3 -march=native` (no fast-math) differed from legacy after 6 steps by:
- about 1e-14 on both Degrez cases;
- 3e-4 on the supersonic NACA case. Its impulsive start with shock capturing amplifies any round-off change, most likely through the threshold switches of the shock and LAD sensors;
- 4e-6 on the cylinder.

So use the Degrez cases as a strict test (they must stay at round-off level). For NACA and the cylinder, compare against the level that a pure round-off change produces, such as the `o3` variant of `flags_sweep.sbatch`, and validate a new build on physical quantities from longer runs.

## Machines: calc-08 and Jean Zay (`site.sh`)

The test jobs (`bitwise_check.sbatch` here, and `flags_sweep.sbatch`, `ychunk_sweep.sbatch` and `validate_variant.sbatch` in `../degrez_sbli/`) take their machine settings from `site.sh`. The site is `IMPADENS_SITE` (`calc08` or `jeanzay`) when that variable is set; otherwise it is guessed from the host the job was submitted from.

The settings of each site are in `sites/<site>.sh`: the modules, the MPI launcher (`mpirun` on calc-08, `srun` on Jean Zay) and the extra `make` arguments. The 3-D test case uses all the ranks of the job, with pz = 4 and px = ranks/4: 5 × 4 on 20 cores, 10 × 4 on a 40-core Jean Zay node.

The comparison generators (`make_comparison.py` of each case) take `--site jeanzay --account <project>@cpu [--qos qos_cpu-dev] [--partition cpu_p1]`. On Jean Zay they write `#SBATCH --account`, load the modules after `module purge` and run `srun`. Without `--account`, they use `$IDRPROJ@cpu`.

Production runs of the turbine case on Jean Zay (1680 ranks), the run-time settings chosen for them and their timings are in `../turbine_jeanzay/README.md`.

### First time on Jean Zay

The default modules (`sites/jeanzay.sh`) are `python intel-oneapi-all/2025.1.2 hdf5/1.12.0`. They are loaded in that order so that the compiler and Intel MPI come before Python's own libraries. oneAPI 2025.1 is the version closest to calc-08's 2025.2, and its Intel MPI (2021.15) has `mpiifx`. To use other modules, export `JZ_MODULES` before `sbatch`.

The IDRIS module `cgns/4.1.2-mpi-int64` is not used. The solvers `use cgns`, which needs a `cgns.mod` written by the same Fortran compiler, and that module is the MPI-parallel build. CGNS is built once instead:

1. **CGNS**, into `libs/cgns-intel`, against serial HDF5:
   ```bash
   module purge; module load intel-oneapi-all/2025.1.2 hdf5/1.12.0 cmake
   bash solver/build_cgns.sh
   ```
   The script finds HDF5 from the module (`HDF5_ROOT` or the location of `h5dump`); otherwise set `HDF5_DIR=`. If GitHub cannot be reached, download the CGNS source elsewhere and pass it with `CGNS_SRC=`.
2. **Both solvers**, in the same shell (`HDF5_DIR` is printed by `build_cgns.sh`). On Jean Zay's Cascade Lake nodes, AVX-512 is faster than the AVX2 default (see below), so the optimised solver is built with it:
   ```bash
   make -C solver/rome        HDF5_DIR=<hdf5 prefix> VECFLAGS="-xCORE-AVX512 -qopt-zmm-usage=high"
   make -C solver_legacy/rome HDF5_DIR=<hdf5 prefix>
   ```
3. **Tests.** On one 40-core node:
   ```bash
   cd cases/tools
   sbatch -A <project>@cpu --qos=qos_cpu-dev bitwise_check.sbatch          # bitwise identity, this compiler
   cd ../degrez_sbli
   CHUNKS=32 sbatch -A <project>@cpu --ntasks=40 --qos=qos_cpu-dev ychunk_sweep.sbatch   # legacy vs optimised
   REPEAT=2 sbatch -A <project>@cpu --ntasks=40 flags_sweep.sbatch                       # compiler flags
   ```
   Runs of at most 2 h can use `--qos=qos_cpu-dev`, which usually starts sooner. The jobs load the modules themselves, and `flags_sweep.sbatch` finds HDF5 the same way as `build_cgns.sh`.

### Flag sweep on Jean Zay

One 40-core node (2 × Xeon Gold 6248), ifx 2025.1, 3-D Degrez case 10 × 4, 30 steps, two interleaved runs each:

| Build | s/step | vs AVX2 default | Difference to legacy |
|---|---|---|---|
| AVX2 (default) | 3.091 | 1 | bitwise identical |
| **AVX-512, `-qopt-zmm-usage=high`** | **3.008** | **1.028** | **bitwise identical** |
| AVX-512, `-qopt-zmm-usage=low` | 3.036 | 1.018 | bitwise identical |
| AVX2, `-fp-model fast=1` | 3.084 | 1.002 | 3e-14 |
| AVX2, `-O3 -fp-model fast=1 -ipo` | 3.073 | 1.006 | 3e-14 |

On calc-08 AVX2 was the fastest by 7 %; on Jean Zay AVX-512 is, by 3 %. In both places the fast floating-point model and `-ipo` gain too little to give up bitwise identity.

