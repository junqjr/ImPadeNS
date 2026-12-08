# Shared case tools

| File | Purpose |
|---|---|
| `legacy_vs_opt.py` | Used by each case's `make_comparison.py`. It writes `<case>_case/` (legacy solver, job `<case>`) and `<case>_case_opt/` (optimised solver, job `<case>_opt`), each with a `run.sbatch`, plus `submit_both.sh`, which chains the two jobs. |
| `compare_runs.py` | Compares two runs: time per step, total wall time, speed-up, and the differences between their common restart files. |
| `runlog.py` | Reads the time per step from a solver log. Also used by `degrez_sbli/collect_scaling.py`. |

The `run.sbatch` template loads the calc-08 modules (`intel-all/2025.2`, `hdf5/gcc/13.2.0/1.12.1`); edit `legacy_vs_opt.py` for another machine.
