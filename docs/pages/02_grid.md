@page grid Grids, staggering, labels and input files

@tableofcontents

# Staggered grid {#grid_stagger}

ImPadeNS uses the staggered arrangement of Nagarajan, Lele & Ferziger (2003). Density and energy are stored at cell centres, and each momentum component sits on the face normal to its direction. In computational index space, with integer rho-nodes \f$ (i, j, k) \f$:

| Node (location index) | Position in index space | Variables stored there |
|---|---|---|
| rho-node (1) | \f$ (i,\ j,\ k) \f$ | \f$ \sqrt{g}\rho \f$, \f$ \sqrt{g}E \f$, \f$ p, T \f$, diagonal \f$ \tau^{ii} \f$ |
| u-node (2) | \f$ (i-\tfrac12,\ j,\ k) \f$ | \f$ \sqrt{g}\rho u^1 \f$ |
| v-node (3) | \f$ (i,\ j-\tfrac12,\ k) \f$ | \f$ \sqrt{g}\rho u^2 \f$ |
| corner node (4) | \f$ (i-\tfrac12,\ j-\tfrac12,\ k) \f$ | \f$ \tau^{12}, \tau^{21} \f$ |
| w-node | \f$ (i,\ j,\ k-\tfrac12) \f$ | \f$ \sqrt{g}\rho u^3 \f$ |

Array index `(i,j,k)` therefore means a different physical point for each variable: `q(i,j,k,2)` is half a cell to the left of `q(i,j,k,1)`.

The metric arrays carry a last index 1–4 for the node type in the (i, j) plane. The spanwise direction is uniform, so no metric is needed at the w-node.

@image html staggered_grid.svg "Staggered arrangement in the (xi, eta) plane"
@image latex staggered_grid.pdf "Staggered arrangement in the (xi, eta) plane" width=0.6\textwidth

Two consequences recur throughout the code:

- **Interpolations between nodes are needed everywhere.** For example, the convective flux \f$ \rho u^1 u^1 \f$ of the x-momentum equation is formed at the rho-node, from \f$ \rho u^1 \f$ and \f$ u^1 \f$ interpolated there, and differentiated back to the u-node. Every such move is a compact interpolation (`xint`, `yint`, `zint`, flag `R` or `L`, see @ref disc_ops).
- **A wall is a v-node.** On a wall at \f$ j = 1/2 \f$, the normal momentum \f$ \rho u^2 \f$ sits exactly on the wall, and the first rho-node is half a cell above it. Imposing \f$ \rho u^2 = 0 \f$ there is natural; the tangential velocity and the temperature are imposed through boundary interpolation formulas.

# Domain decomposition {#grid_decomp}

The process grid is two-dimensional: \f$ p_x \times p_z \f$ ranks (`px`, `pz` on the first line of `parameters.inp`). Every rank holds all \f$ N_y \f$ points of every grid block in the \f$ \xi^2 \f$ (wall-normal) direction. Its share of the other directions is

\f[
N_{xp} = N_x / p_x, \qquad N_{zp} = N_z / p_z ,
\f]

in `Nxp(ig)` and `Nzp(ig)`. The global indices of the local slab are `grids(ig)%Ifirst:Ilast` and `Kfirst:Klast`.

**All grid blocks are split over the same x ranks** (\f$ p_x \f$ of them). A rank therefore owns a slab of every block, and with an O-grid and an H-grid it works on both. Three constraints follow:

- \f$ N_x \f$ of every block must be divisible by \f$ p_x \f$, and \f$ N_z \f$ by \f$ p_z \f$.
- All blocks are allocated with the same \f$ N_y \f$ (`Ny_max`). Blocks must have the same number of points in \f$ \xi^2 \f$.
- The spanwise resolution of one block may be half that of the other (\f$ N_{z,H} = N_{z,O}/2 \f$). The interface interpolates in \f$ z \f$ in that case (see @ref overset "Overset grids").

Communicators (mpi_setup.f90): `MPI_XZ_COMM` (Cartesian, periodic in both directions), `MPI_X_COMM` (ranks sharing a z-slab, used by every x-operator) and `MPI_Z_COMM` (ranks sharing an x-slab).

# Node labels and holes {#grid_labels}

Every operator along a grid line needs to know where the line starts and ends: physical boundaries, overset holes, or neither (periodic). This information is given per point by **labels** (file `flags.dat`), separately for the \f$ \xi^1 \f$ lines (component 1) and the \f$ \xi^2 \f$ lines (component 2):

| Label | Meaning | Operator used |
|---|---|---|
| `1`, `2`, `3` | 1st, 2nd, 3rd point of an active segment | one-sided / reduced-stencil boundary closures |
| `10` | interior point | interior compact scheme |
| `-3`, `-2`, `-1` | 3rd-to-last, 2nd-to-last, last point of a segment | mirrored boundary closures |
| `0` | hole point (inside a body, or covered by another grid) | excluded: equation replaced by \f$ \delta = \epsilon \f$ |

A line may contain several active segments separated by holes. Each segment must have at least 7 points.

Two label sets exist for each block:

- `grid_labels`: label of the geometry, without holes. Used with the operator flag `G`.
- `flow_labels`: label of the flow solution, with the holes cut by the other grid. Used with the operator flag `F`, which is what the flux evaluation uses.

`grid_pnflags` / `flow_pnflags` (`p` or `n`) state whether \f$ \xi^1 \f$ and \f$ \xi^2 \f$ are periodic for each block. `haveHolePoints` selects the slower label-aware code path.

For example, the H-grid of the turbine and NACA0012 cases has a hole where the O-grid is. Its x-lines that cross the hole are split into two segments, each ending with labels `-3, -2, -1` at the hole edge and restarting with `1, 2, 3` on the other side.

# Boundary condition codes {#grid_bc}

The last record of each block in `stagrid.dat` holds `tscheme, xbc(1), xbc(2), ybc(1), ybc(2)`:

| `tscheme` | Time integration |
|---|---|
| 0 | explicit low-storage RK3 (`rk3`) |
| 1 | implicit BDF2 / Beam-Warming ADI (`imp_341`) |

| BC code | Meaning | Where it is applied |
|---|---|---|
| `-200` | periodic | operators (periodic flag p), ADI sweeps (periodic solvers) |
| `0` | no-slip wall (isothermal or adiabatic, see `wallbc.inp`) | y-direction only, implicit blocks (`yADIsweep`) |
| `100` | generic boundary: one-sided closures, the state is free (normally combined with a sponge); characteristic (Riemann/Giles) versions exist in inout.f90 but are commented out in the time loop | — |
| `200` | supersonic inflow: all variables imposed from the initial column `u_x0` | `supersonicInflowBCx` (RK), first row of `xADIsweep` (implicit) |
| `300` | PNS outflow: streamwise viscous terms dropped at the last point (rhs.f90); one-sided characteristic row in `xADIsweep` | implicit blocks |
| `400` | supersonic outflow: zeroth-order extrapolation of q at the last point | `supersonicOutflowBCx` (RK only) |

Details are in @ref bcs "Boundary conditions".

# Input files {#grid_files}

All binary files are Fortran sequential unformatted, **big-endian**, with 8-byte reals and 4-byte integers. Arrays are in Fortran (column-major) order. The case generators in `cases/` write them with a small `FortranFile` helper (`cases/naca0012/make_naca0012_case.py`), which also documents the layout.

| File | Records (for each grid block `ig` where indicated) |
|---|---|
| `stagrid.dat` | `ngrid`; `(nx, ny, nz)` for all blocks; per block: `(xu, xr)` pairs over (i, j); `(yv, yr)` pairs; `iblank(nx,ny)`; `(zw, zr)` pairs over k; `ds(1:3)`; `tscheme, xbc(1:2), ybc(1:2)` |
| `flags.dat` | `grid_pnflags(1:2)` for all blocks (characters); per block: `grid_labels(nx,ny,2)`, `flow_labels(nx,ny,2)` |
| `interp.dat` | per block: `donor(nx,ny,3)` (donor block, donor `ip`, donor `jp`; 0 if the point is not a receiver), `interpCoords(nx,ny,2)` |
| `metrics.dat` | per block: `dydx(nx,ny,4)`; `g^{ij}(nx,ny,4,3)` = (g11, g12, g22); `g33`; `g_{ij}(nx,ny,4,3)`; `g_33`; `Jac(nx,ny,4)`; `Gamma(nx,ny,4,6)` = (c111, c112, c122, c211, c212, c222) |
| `steady_3D.dat` | `ngrid`; dimensions; per block: `(Ma, aoa, Re, -, Twall)`, `q(nx,ny,nz,5)` (fresh start, `irst < 0`) |
| `rstfile.NNN` | restart (rwrestart.f90): time, dt, counters, then per block q, \f$ q^n - q^{n-1} \f$ (`dqnm1`), `qref`, boundary arrays |
| `parameters.inp` | text, one item per line, see @ref io "Running a case" |
| `spongedefs.inp` | text, per block: i-sponge flags and widths, j-sponge flags and widths |
| `wallbc.inp` | optional text: `isothermal` (default) or `adiabatic` |
