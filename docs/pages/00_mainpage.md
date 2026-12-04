@mainpage ImPadeNS — high-order compact Navier–Stokes solver

**ImPadeNS** is a parallel Fortran/MPI solver of the compressible Navier–Stokes equations for large-eddy and direct numerical simulation. It is used for supersonic turbine cascades with shock / boundary-layer interactions; see the papers in `papers/`.

Its main features:

| Ingredient | Method | Page |
|---|---|---|
| Equations | strong conservation form in general curvilinear coordinates, contravariant velocity components, Christoffel source terms | @ref formulation "Equations" |
| Grid | staggered (rho-, u-, v-, w-, corner nodes), multiple blocks, hole and segment labels | @ref grid "Grids" |
| Space | 6th-order compact (Padé) interpolation and differentiation, compact low-pass filters | @ref spatial "Spatial schemes" |
| Shocks | localized artificial diffusivity (LAD-D2-0: bulk viscosity + conductivity, Ducros sensor) | @ref form_lad "LAD" |
| Time, near walls | implicit BDF2 with Newton sub-iterations; Beam–Warming approximate factorization, diagonalized in x/z, block-pentadiagonal with thin-layer viscous Jacobian in y | @ref timeint "Time integration" |
| Time, elsewhere | low-storage 3rd-order Runge–Kutta | @ref time_rk3 "RK3" |
| Multi-block | overset O-grid / H-grid, 4th-order Hermite interpolation of the physical variables | @ref overset "Overset grids" |
| Parallelism | 2-D decomposition in x and z (y never split), distributed compact line solvers | @ref grid_decomp "Decomposition", @ref disc_solvers "line solvers" |

# Where to start {#main_start}

1. **@ref navigation** — call tree, file map, data structures, and a "where do I find…" table.
2. **@ref formulation "Governing equations"** — the equations exactly as `fluxevaluate` implements them.
3. **@ref grid "Grids and input files"** — what an index `(i, j, k)` means for each variable, labels, and input files.
4. The numerical method, with the coefficients used in the code:
   - **@ref spatial "Spatial schemes"**
   - **@ref timeint "Time integration"**
   - **@ref overset "Overset grids"**
5. Setting up and running a case:
   - **@ref bcs "Boundary conditions"** — boundary conditions and sponges
   - **@ref io "Running a case"** — `parameters.inp`, outputs, building
6. **@ref references**.

In the generated HTML, *Files* and *Functions/Subroutines* list every routine with its call graph and source code.

# Repository layout {#main_layout}

```
solver/rome/     Fortran sources (makefile for Intel oneAPI on Irene / Jean-Zay)
solver_legacy/   reference copy without the optimized x-direction solvers (bitwise-identical results)
solver/tests/    unit test and micro-benchmark of the x-direction operators (optimized branch)
cases/           test-case generators (Python): naca0012, degrez_sbli, cylinder_overset
papers/          publications that used the solver
docs/            this documentation (Doxyfile, pages/, images/)
```

# Building this documentation {#main_build_docs}

```bash
cd docs
doxygen Doxyfile                    # HTML in docs/html/index.html (formulas rendered by MathJax)
make -C latex                       # optional: PDF manual docs/latex/refman.pdf (needs pdflatex)
```

Doxygen ≥ 1.9 is required; Graphviz (`dot`) is used for the call graphs. The generated `html/` and `latex/` directories are not version controlled.

# Optimized and legacy solvers {#main_branches}

| Folder | Content |
|---|---|
| `solver/rome` | current solver: bug fixes, test-case support, documentation comments, optimized x-direction compact solvers (`pade_cache.f90`: LU caching and batching of k-planes) |
| `solver_legacy/rome` | the same solver without the x-direction optimization, kept as a reference; results are bitwise identical |

The original code before any change is commit `26503f8` in the history.
