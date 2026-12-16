# Turbine case (IsoM2) on Jean Zay: production settings and timings

Production runs of the turbine LES (case IsoM2) on Jean Zay (IDRIS), with the optimised solver, and how its run-time settings were chosen. The case files are not in the repository; the scripts expect them in a run folder two levels below the repository root (e.g. `IsoM2/run`).

## Case and decomposition

| | Grid 1 | Grid 2 |
|---|---|---|
| Points (nx × ny × nz) | 1680 × 280 × 240 | 1120 × 279 × 120 |
| Points per rank (x × y × z) | 12 × 280 × 20 | 8 × 279 × 10 |

Two overset grids (`flags.dat`, `interp.dat`), px × pz = 140 × 12 = 1680 MPI ranks on 42 nodes of 40 cores, about 90 000 points per rank. Each rank holds only 8–12 points in x, so the distributed compact solves in x (an `MPI_Alltoall` over the 140 ranks of each x-communicator for every interpolation and derivative) weigh much more than in the small test cases of this repository. The process grid has x varying fastest, so each x-communicator is 140 consecutive ranks, about 3.5 nodes.

## Files

| File | Purpose |
|---|---|
| `script-jeanzay.sh` | Production job: 42 nodes, 20 h, restart from the last `rstfile` in `output/`, `RESTART` file 10 min before the end of the job, the settings below. |
| `compare_turbine.sbatch` | Runs several solvers/settings one after the other in one job (same nodes, same restart file), each for a fixed time of time stepping, and prints the time per step of each. |
| `step_stats.py` | Time per step (median, mean, p5, p95) of production logs, next to the tables of all `cmp_turbine.*.out` files. |

## Production settings

```bash
unset IMPADENS_XBATCH_ELEMS          # x batching on (solver default, 65536 elements)
export IMPADENS_YCHUNK=32            # solver default
export IMPADENS_LHS_REUSE=1          # implicit operator reused in sub-iterations 2-3
export I_MPI_ADJUST_ALLTOALL=3       # Intel MPI pairwise-exchange alltoall
```

- **x batching on.** Several k-planes go into each `MPI_Alltoall`: fewer, larger messages. With 8–12 points per rank in x this pays off at 1680 ranks, unlike in the small Degrez and NACA runs, where the test jobs turn it off (`IMPADENS_XBATCH_ELEMS=1`). Bitwise identical either way.
- **LHS reuse.** Validated on the test cases (differences at round-off level, the steady Degrez solution unchanged), not bitwise identical; `IMPADENS_LHS_REUSE=0` gives the legacy behaviour.
- **`I_MPI_ADJUST_ALLTOALL=3`.** Moves data only, so the results do not change. **Use it only with x batching on.** Without batching (legacy solver, or `IMPADENS_XBATCH_ELEMS=1`) the alltoall messages are small, and the pairwise exchange (139 send/receive rounds per call) makes the run about 1.8× *slower*.

The `func*.cgns` files (LAD sensors, written with every restart file) are not needed for restarting or for the flow solution. With the optimised solver, a last line `0` in `parameters.inp` (after `total_simulation_time`) turns them off; the legacy solver ignores that line.

The optimised solver is built with AVX-512 on Jean Zay (`VECFLAGS="-xCORE-AVX512 -qopt-zmm-usage=high"`, see `../tools/README.md`).

## Results

Production runs, whole logs (`python3 step_stats.py --no-compare IntIso.1824248.out IntIso.1947323.out`):

| Production job | Steps | Median (s/step) | Mean | p5 – p95 | Mean vs legacy |
|---|---|---|---|---|---|
| legacy (1824248) | 8607 | 5.644 | 5.833 | 5.54 – 6.14 | 1.00× |
| optimised, settings above (1947323) | 3494 | 4.159 | 4.415 | 4.11 – 4.60 | **1.32×** |

In a 20 h job this is about 16 300 time steps instead of 12 300.

Comparison jobs (`compare_turbine.sbatch`, 420 s of time stepping per variant, mean s/step). All variants run with LHS reuse except legacy, `opt`, `opt_noychunk` and `opt_xbatch`:

| Variant | x batching | y chunk | Alltoall | Job 1857043 | Job 1860363 | Job 1868430 | Job 1871458 | Job 1887982 |
|---|---|---|---|---|---|---|---|---|
| legacy | — | — | default | 5.833 | 5.720 | 6.406 | 5.737 | |
| legacy_a3 | — | — | 3 | | | | | 10.430 |
| opt (no reuse) | off | 32 | default | 5.482 | | 5.904 | | |
| opt_noychunk (no reuse) | off | off | default | 5.391 | | 5.716 | | |
| opt_xbatch (no reuse) | on | 32 | default | 5.163 | | 5.423 | | |
| xb_noy (no reuse) | on | off | default | | 4.793 | | | |
| opt_reuse | off | 32 | default | 5.073 | | 5.367 | 5.052, 5.048 | |
| opt_reuse_a3 | off | 32 | 3 | | | | | 9.211 |
| xb_reuse | on | 32 | default | | 4.482 | | 4.902, 4.720 | |
| xb_noy_reuse | on | off | default | | 4.537 | | | |
| xb256k / xb1m_noy_reuse | 262144 / 1048576 | off | default | | 4.531 / 4.625 | | | |
| xb_reuse_a2 | on | 32 | 2 | | | | 4.619 | |
| **xb_reuse_a3** | on | 32 | 3 | | | | **4.252** | **4.619** |

What these runs showed:

- **Run-to-run variation from the network is large.** The same legacy run took 5.72 to 6.41 s/step depending on the time of day; job 1868430 ran in a busy afternoon, alongside the production job. Compare settings only within one job, or alternate them (`name.1 other.1 name.2 other.2`).
- **x batching** gains 3–7 % over no batching with LHS reuse, 6–8 % without; larger batches than the default do not help.
- **y chunks** (`IMPADENS_YCHUNK=32`) are worth little here (10–20 k-planes per rank): slightly slower than unchunked without reuse, slightly faster with reuse.
- **Pairwise alltoall** (`I_MPI_ADJUST_ALLTOALL=3`) adds about 10 % on top of batching and makes the time per step much steadier: in production 90 % of the steps take 4.1–4.6 s (legacy: 5.5–6.1 s).
- **Speed-up of the code alone.** With the default MPI settings, batching + reuse is 1.17–1.28× faster than legacy (same job), and the bitwise-identical `xb_noy` 1.19×; the remaining gain comes from the alltoall algorithm, which only helps because batching makes the messages large.
- **Node placement.** Jean Zay does not expose its network topology to Slurm (`scontrol show topology` is empty), so `--switches` has no effect; the fast and the slow jobs had similarly scattered nodes.

## Usage

Production (from the run folder):

```bash
sbatch script-jeanzay.sh
jid=$(sbatch --parsable script-jeanzay.sh)                                 # chained jobs
jid=$(sbatch --parsable --dependency=afterok:$jid script-jeanzay.sh)
```

Comparison of settings, in `qos_cpu-dev` (at most 2 h; about 9 min per variant: start-up, 420 s of time stepping, final restart). It can run while a production job runs: it only reads the restart file and works in `compare/<variant>/`.

```bash
rm -rf compare
sbatch --export=ALL,VARIANTS="xb_reuse_a3.1 opt_reuse.1 xb_reuse_a3.2 opt_reuse.2 legacy" compare_turbine.sbatch
```

Pass `VARIANTS` with `--export=ALL,...`: a `VARIANTS=... sbatch` prefix did not reach the job once. The variants are listed at the top of the script; `name.N` repeats a variant and `name_aK` adds `I_MPI_ADJUST_ALLTOALL=K`. Each variant stops by itself: the script sets `total_simulation_time` (last line of its copy of `parameters.inp`, or the line before an optional `writeFunc` line) to `RUN_SECONDS`. Do not stop `srun` with `timeout --signal=KILL`: the job step stays alive on the nodes for minutes and the next `srun` waits with *Requested nodes are busy*.

Time per step:

```bash
python3 step_stats.py                       # newest production log + all comparison tables
python3 step_stats.py --last 500            # last 500 steps of the log only
python3 step_stats.py --no-compare IntIso.1824248.out IntIso.<jobid>.out
```

Compare on the mean: it sets the total run time and includes output steps and network slowdowns.
