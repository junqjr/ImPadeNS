# solver_legacy — reference (non-optimized) version of ImPadeNS

`solver_legacy/rome` holds the solver **before** the optimization of the x-direction compact solvers. That optimization (LU caching and batching of the k-planes, `pade_cache.f90`) is in `solver/rome`. Use this copy to compare results or performance against the optimized solver.

The legacy copy contains all the bug fixes and the Doxygen comments of `solver/rome`. Only the optimization is missing, so these four files differ:

| File | Legacy | Optimized (`solver/rome`) |
|---|---|---|
| `xops.mpi.f90` | one distributed solve per k-plane | k-planes batched into one solve |
| `pade_ops.mpi.f90` | LU factors recomputed at every call | cached LU factors (`padecache_mod`) |
| `timestep.f90` | five `xfilt_everywhere` calls | one batched `xfilt_everywhere_nv` call |
| `makefile` | — | adds `pade_cache.f90` |
| `pade_cache.f90` | absent | new |

**Same results.** Legacy and optimized executables give bitwise-identical restart files. This was checked on the supersonic overset NACA0012 case (LAD on, 60 steps) and on the Degrez SBLI case.

**Compare the two.** With `cases/naca0012/run_compare.sh`, build one executable from each folder and pass both to the script.

**Build.** Same as `solver/rome`: `make` with the Intel oneAPI makefile, or the GNU flags listed in the documentation ("Building and running" section of `docs`).

**Maintenance.** This is a frozen reference. Bug fixes should go to `solver/rome` first. Port them here only if you keep using the legacy version for comparisons.

The untouched original code, before the bug fixes, is commit `26503f8` in the history.
