@page navigation Navigating the code

@tableofcontents

# Call tree {#nav_calltree}

```
main                                   main.f90
|- initialize_main
|   |- mpiinit                         mpi_setup.f90     px × pz process grid, communicators
|   |- parallelio_init                 parallelio.f90
|   |- padecoeffs_init                 pade_ops.f90      all compact-scheme coefficients
|   |- InterpStencil_init              interpStencil.f90 Hermite stencil
|   |- gaussfilt_init                  gaussianFilter.f90
|   |- initialize                      initialize.f90    read inputs, distribute, allocate, initial field
|   |- timestep_init                   timestep.f90      RK coefficients
|   `- restart_init                    rwrestart.f90
`- simulate                            simulate.f90      time loop
    |- eval_timestep                   update_timestep.f90 (CFL-based dt)
    |- timestep                        timestep.f90
    |   |- rk3          (tscheme 0)    timestep.f90
    |   |   |- fluxevaluate            rhs.f90           F(q): fluxes, viscous terms, LAD, SGS
    |   |   |   |- eval_primvars, velint, velders, mubyre      rhs_aux.f90
    |   |   |   |- x/y/zint, x/y/zder, x/y/zder4coll           xops.mpi.f90, yops.f90, zops.mpi.f90
    |   |   |   |- evalFlowQuantity, tensor_magnitude          miscFlowQuantities.f90
    |   |   |   |- sgs_coeffs, test_filter                     sgsmodel.f90, testfilter.f90
    |   |   |   `- x/y/zgaussfilt                              (LAD smoothing)
    |   |   |- Isponge, Jsponge        sponge.f90
    |   |   |- supersonicInflowBCx, supersonicOutflowBCx       inout.f90
    |   |   `- x/y/zfilt_everywhere, zfilt                     filters
    |   |- imp_341      (tscheme 1)    timestep.f90      BDF2 + 3 sub-iterations
    |   |   |- fluxevaluate, body_force, sponges
    |   |   |- implicitsolve           lhs.f90           approximate factorization
    |   |   |   |- Tzinv_transform, zADIsweep, Ninv_transform
    |   |   |   |- xADIsweep, Tx_transform                     → MPI_pentaDiagonalM / MPI_pentaPeriodicM
    |   |   |   `- yADIsweep                                   → penta1bc (block pentadiagonal)
    |   |   `- xfilt/xfilt_everywhere, zfilt, yfilt
    |   `- Interface                   interface.f90     overset exchange
    |       |- interface_init (first call)
    |       |- vec_cont_to_cart / vec_cart_to_cont         transform.f90
    |       `- HermiteInterpolate → Hermite_u4_coeff
    |- writeout, writeoutavg2D         writeout_CGNS_full.f90, writeoutavg2D.f90
    `- write_restart                   rwrestart.f90
```

The HTML version of this documentation also has generated call and caller graphs for every routine (Graphviz), under *Files* and *Data Types / Functions*.

# Files by topic {#nav_files}

| Topic | Files |
|---|---|
| Global data (modules) | data.f90: `constants_mod`, `models_mod`, `runmode_mod`, `refsandpar_mod`, `control_mod`, `RKpars_mod`, `griddefs_mod` (type `grid`), `conservedvars_mod` (type `flow`), `artificialProps_mod` (type `shocks`), `bcs_mod` (type `boundary`), `interp_mod`, coefficient modules; mpi_setup.f90: `mpicomms_mod` |
| Set-up | main.f90, initialize.f90, mpi_setup.f90, parallelio.f90 |
| Right-hand side | rhs.f90 (`fluxevaluate`), rhs_aux.f90, miscFlowQuantities.f90, transform.f90, sgsmodel.f90, testfilter.f90, body_force.f90, suctionBlowing.f90 |
| Compact operators | pade_ops.f90 (serial line operators and coefficients), pade_ops.mpi.f90 (distributed), xops.mpi.f90, yops.f90, zops.mpi.f90, misc_filters.f90, gaussianFilter.f90 |
| Linear solvers | tridiagonal.f90, pentadiagonal.f90, penta1bc.f90, polydiagonal.f90 |
| Time integration | timestep.f90, lhs.f90 (implicit operator), update_timestep.f90, nantest.f90 |
| Boundaries | inout.f90, sponge.f90, wallBC.f90, gendist.f90, orgDist.f90 |
| Overset | interface.f90, interpStencil.f90 |
| I/O | rwrestart.f90, writeout_CGNS_full.f90, writeoutavg2D.f90, probe.f90, mean.f90 |
| Optimized branch only | pade_cache.f90 (LU cache, batching parameters) |

# Main data structures {#nav_data}

Every per-block quantity lives in an array of derived types indexed by the block number `ig`:

| Variable | Type (module) | Main components |
|---|---|---|
| `grids(ig)` | `grid` (`griddefs_mod`) | `nx, ny, nz`, `Ifirst/Ilast/Kfirst/Klast`, coordinates `xr, xu, yr, yv, zr, zw`, metrics `dydx, g11…, g_11…, Jac, c111…`, labels, `tscheme`, `tfac` |
| `flowvars(ig)` | `flow` (`conservedvars_mod`) | `qvec(n1,n2,n3,5)` solution, `dqnm1` BDF2 history, `qref` sponge reference, `musgs`, `ccipr` |
| `shockvars(ig)` | `shocks` (`artificialProps_mod`) | `muArt_s, muArt_b, kArt, ducros, shear_sensor`, `delta` (grid steps for LAD), `deltaZ` |
| `inoutbdry(ig)` | `boundary` (`bcs_mod`) | `xbc, ybc`, boundary states `u_x0, u_xN, u_y0, u_yN`, sponge extents |
| `interpinfo(ig)` | `interp` (`interp_mod`) | `donor(nx,ny,3)`, `interpCoords(nx,ny,2)`, send/receive counts, work arrays |

Inside the computational routines, the arrays are passed explicitly with their local sizes `n1 = Nxp(ig)`, `n2 = Nyp(ig)`, `n3 = Nzp(ig)`. That is why the argument lists are long.

# Where do I find…? {#nav_where}

| I want to… | Look at |
|---|---|
| change a physical model (viscosity law, Prandtl) | `fluxevaluate` (`mustore`), `implicitsolve` (same law for the LHS), `eval_timestep` |
| understand a flux term | rhs.f90; every term carries a comment with its tensor expression |
| change LAD constants or sensors | rhs.f90, blocks `useArtVis_mu`, `useArtVis_b`, `useArtCond` |
| change the filter strength or where it acts | end of `rk3` and `imp_341` (timestep.f90), `yfilt` (misc_filters.f90) |
| add a boundary condition | explicit: inout.f90 and the calls after each RK stage; implicit: `xADIsweep` `select case(bcflag(1))` and the wall block of `yADIsweep` |
| change the implicit operator | lhs.f90: `xADIsweep`/`zADIsweep` (scalar pentadiagonal), `yADIsweep` (5×5 blocks) |
| see how a grid line is split around holes | labels in `flags.dat`, `select case(node_labels)` in pade_ops.f90 |
| follow the overset data | interface.f90 (`Interface` → `HermiteInterpolate`) |
| add a parameter | data.f90 (module variable), `initialize` (read on rank 0 + `MPI_BCAST`), `parameters.inp` writers in `cases/` |
| check parallel performance | pade_ops.mpi.f90 and tridiagonal.f90 (communication of the line solvers); on the optimized branch also pade_cache.f90 |

# Coding conventions {#nav_conventions}

- `real` is double precision through compiler flags (`-r8`, or `-fdefault-real-8` with gfortran). The literals use `d0`.
- Binary files are big-endian (`-convert big_endian` / `-fconvert=big-endian`).
- Array index order is `(i, j, k, variable)`. The derivative routines reshape internally to `(line, point)`.
- `myrank == 0` reads the input files and broadcasts. Every rank holds `Nxp × Ny × Nzp` points of every block.
- Comments in Portuguese appear in some routines (from UNICAMP users); the variable names are English.

# Known issues and caveats {#nav_issues}

These were found while building the test cases in `cases/` (2026).

| Status | Item |
|---|---|
| fixed | The implicit step used the periodic x filter (`xfilt`) on all grids. It now uses `xfilt_everywhere` when x is not periodic (timestep.f90). |
| fixed | In 2-D (`n3 = 1`) the vorticity used by the LAD Ducros sensor was never computed: uninitialised memory (rhs.f90). |
| fixed | Wall thermal condition now read at run time (`wallbc.inp`). |
| fixed | Single-block runs and gfortran builds; CGNS output for any number of grid blocks (x-periodic blocks get the closing column nx+1; 2-D runs also write span-averaged `2D/` files); LAD arrays initialised to zero. |
| open | `rk3` filters \f$ \rho u^3 \f$ in z with `filter_coeff − 0.50` (all other variables use `− 0.05`). For `filter_coeff = 0.45` this is \f$ \alpha_f = -0.05 \f$, a much stronger filter on the spanwise momentum. Probably a typo; check before changing, as published results used it. |
| open | The `Interface` round trip u-node → rho-node → u-node rewrites all momenta every step and acts as a mild filter (@ref ov_algorithm). |
| open | Non-periodic implicit x (`xbc = 200/300` with `tscheme = 1`) needs \f$ p_x \ge 4 \f$ and an outflow sponge. |
| open | The implicit LHS has no implicit dissipation. Strong normal shocks inside an implicit block (supersonic cylinder) diverge at start-up. |
| open | The approximation of the \f$ g^{12} \f$ dilatation term in \f$ \tau^{12} \f$ is flagged in rhs.f90. |
| open | The distributed periodic tridiagonal LU solve (`MPI_triLUPeriodicSolveM`) indexes `blu` out of bounds; this is harmless as written but trips bounds checking. |

# Test cases {#nav_cases}

| Directory | What it tests |
|---|---|
| `cases/naca0012` | single-block O-grid and two-block overset NACA0012 (subsonic and supersonic, LAD); `run_compare.sh` compares two executables bit for bit |
| `cases/degrez_sbli` | laminar shock / boundary-layer interaction (Degrez et al. 1987), single implicit block with inflow / outflow / wall |
| `cases/cylinder_overset` | supersonic cylinder, two blocks, bow-shock stand-off vs. Billig (currently diverges at start-up) |

Every case is generated by a Python script, and only the scripts are kept in the repository.
