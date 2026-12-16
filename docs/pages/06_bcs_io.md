@page bcs Boundary conditions and sponges

@tableofcontents

# Walls {#bc_wall}

Walls exist only at \f$ j = \tfrac12 \f$ (`ybc(1) = 0`) of an **implicit** block: the RK3 path has no wall condition. They are imposed in two places:

- **In the implicit y-sweep** (`yADIsweep`, @ref time_wall "Wall rows"): no-slip for the three momentum components, and an isothermal or adiabatic energy row.
- **In the flux evaluation.** \f$ \rho u^2 \f$ is zero at the wall v-node. The one-sided boundary closures of the operators use the wall-side labels (1, 2, 3).

The thermal condition is chosen at run time:

- file `wallbc.inp` absent or containing `isothermal`: \f$ T_w \f$ is taken from the `Twall` value in `steady_3D.dat`, in units of \f$ c_\infty^2/c_p \f$ (so \f$ T_w/T_\infty = (\gamma-1)\,T_w \f$);
- `adiabatic`: zero wall-normal temperature gradient.

Before 2026, `wallBC` was a compile-time parameter in `runmode_mod`.

# Inflow and outflow in x {#bc_x}

| Code | Explicit blocks (RK3) | Implicit blocks |
|---|---|---|
| 200 supersonic inflow | `supersonicInflowBCx`: \f$ \rho, u^1, u^2, u^3, p \f$ imposed at the first rho-node from `u_x0`, the initial first column. The u-node outside the domain gets \f$ \rho u^1 \f$ by zeroth-order extrapolation | Dirichlet row in `xADIsweep` (@ref time_diag "Diagonalized sweeps") |
| 300 PNS outflow | — | streamwise viscous terms dropped at the last point (rhs.f90, "PNS outflow BC"); pressure gradient of Poinsot & Lele type in the \f$ \xi^1 \f$-momentum; one-sided row in `xADIsweep`. **Needs a sponge** if the boundary layer is subsonic at the outflow |
| 400 supersonic outflow | `supersonicOutflowBCx`: \f$ \mathbf{q}_N = \mathbf{q}_{N-1} \f$ | — |
| 100 | generic: no condition imposed; one-sided closures plus sponge. Characteristic versions (`RiemannBCx`, `RiemannBCy`, `GilesInBCx`, `GilesOutBCx`) are in inout.f90 but commented out in `rk3` | Riemann-invariant row in `xADIsweep` |

`u_x0`, `u_xN`, `u_y0` and `u_yN` are the boundary states saved at initialization and stored in the restart files. Inflow disturbances can be superposed on `u_x0` through `gendist` (gendist.f90), but that call is commented out in the current time loop.

# Sponges {#bc_sponge}

A sponge adds

\f[
\mathbf{F} \leftarrow \mathbf{F} - \sigma(\mathbf{x})\,\big(\mathbf{q} - \mathbf{q}_{\rm ref}\big)
\f]

to the right-hand side near a boundary. \f$ \mathbf{q}_{\rm ref} \f$ is the initial field (`flowvars%qref`, kept in the restart files).

| Sponge | Profile | Strength |
|---|---|---|
| `Isponge` (i-direction) | \f$ \sigma = A_{sp}\left(\frac{|i - i_{\rm beg}|}{N_{\rm sp}}\right)^{n_{sp}} \f$ | \f$ A_{sp} \f$, \f$ n_{sp} \f$ from `parameters.inp` (line `Asp, Nsp`) |
| `Jsponge` (j-direction) | same form | hard-wired \f$ A_{sp} = 20 \f$, \f$ n_{sp} = 4 \f$ in sponge.f90 |

The ρu-type momentum at the shifted node uses the profile evaluated half a cell away.

Sponge extents come from `spongedefs.inp`, with 4 lines per block:

```
i0sponge iNsponge      (0/1: sponge at the i = 1 / i = Nx end)
i0width  iNwidth       (sponge over i = 1..i0width and i = Nx-iNwidth+1..Nx)
j0sponge jNsponge      (0/1: sponge at the j = 1 / j = Ny end)
j0width  jNwidth
```

Sponges are applied in both RK3 and the implicit scheme. In the implicit scheme they act explicitly inside the right-hand side, so \f$ \sigma\Delta t \f$ must stay well below 1.

@page io Running a case: parameters.inp and outputs

@tableofcontents

# parameters.inp {#io_params}

The file is read line by line (first value(s) of each line; the rest of the line is a comment):

| Line | Variable(s) | Meaning |
|---|---|---|
| 1 | `px pz` | MPI ranks in x and z; `mpirun -np` must equal px·pz |
| 2 | `irst` | < 0: fresh start from `steady_3D.dat`; ≥ 0: restart from `rstfile.irst` (0 also resets time and output counters) |
| 3 | `sim_time_input` | end time (acoustic units \f$ L/c_\infty \f$) |
| 4 | `fact_CFL dt` | `fact_CFL` < 0: fixed `dt`; otherwise CFL-based time step with this factor |
| 5 | `fresultOut` | interval between 3-D CGNS outputs (time) |
| 6 | `fresult2DOut` | interval between span-averaged 2-D outputs |
| 7 | `frestart` | restart file every `frestart` iterations |
| 8 | `Ma` | free-stream Mach number |
| 9 | `Re` | acoustic Reynolds number \f$ Re_U/M \f$ |
| 10 | `Pr` | Prandtl number |
| 11 | `mu_const` | Sutherland constant \f$ S^\ast/T^\ast_\infty \f$ |
| 12 | `gamma` | ratio of specific heats |
| 13 | `filter_coeff` | compact filter \f$ \alpha_f \f$ (0.45 in the papers) |
| 14 | `nFiltImp` | number of outer y-points filtered in implicit blocks |
| 15 | `useArtVis_mu Cmu_art` | LAD shear viscosity switch and constant |
| 16 | `useArtVis_b Cb_art` | LAD bulk viscosity switch and constant (1.75) |
| 17 | `useArtCond Ck_art` | LAD conductivity switch and constant (0.01) |
| 18 | `useSGSModel` | dynamic SGS model (3-D only) |
| 19 | `usebodyforce` | tripping body force |
| 20 | `Asp Nsp` | i-sponge amplitude and exponent |
| 21 | `tfac(1:ngrid)` | sub-steps per global step for each block |
| 22 | `useSlurm` | write a restart and stop when the wall-clock budget is reached |
| 23 | `total_simulation_time` | wall-clock budget (s) used with `useSlurm` |
| 24 | `writeFunc` | optional (optimised solver only; the legacy solver ignores it): 1 = write the `func*.cgns` files (default when the line is absent), 0 = do not |

# Outputs {#io_out}

| File | Written by | Content |
|---|---|---|
| `qoutNNNNNN.cgns` (run directory) | `writeout(..., 0, ...)` | 3-D conserved / primitive fields, every `fresultOut` |
| `funcNNNNNN.cgns` | `writeout(..., 10, ...)` | LAD sensors and coefficients (Ducros, shear sensor, \f$ \mu^\ast, \beta^\ast, \kappa^\ast \f$); with every restart file and at the final stop; not written when `writeFunc` = 0 |
| grid file; `2D/` (span-averaged) | `writeout(..., 20, ...)`, `writeoutavg2D` | grid; span-averaged fields |
| `rstfile.NNN` | `write_restart` | restart (q, dqnm1, qref, boundary states) |
| `qout.dat` | on NaN | last valid solution |

@note The CGNS writers have the 2-block zone layout of the turbine runs hard-wired. With another number of blocks they print a warning and skip the output; the restart files are always written. The cases in `cases/` therefore post-process the restart files (see `compare_restart.py` and the case post-processors).

# Building and running {#io_build}

The production makefile (`solver/rome/makefile`) targets Intel oneAPI on Irene/Jean-Zay: `mpiifx`, `-r8 -convert big_endian`, MKL and CGNS. For a GNU build, the equivalent flags are:

```
-fdefault-real-8 -fdefault-double-8 -fconvert=big-endian -ffree-line-length-none -fallow-argument-mismatch
```

Run with `ulimit -s unlimited`; the code uses large automatic arrays.

```bash
cd case_dir                       # contains the input files above
mpirun -np $((px*pz)) /path/to/codigo
```
