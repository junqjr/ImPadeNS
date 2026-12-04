@page overset Overset grids and Hermite interpolation

@tableofcontents

# Strategy {#ov_strategy}

The turbine simulations of the application papers (references [1]–[6] in @ref ref_apps "References") use two blocks:

- **O-grid (block 1):** a body-fitted grid around the blade, periodic around it (`xbc = -200`), with the wall at \f$ j = \tfrac12 \f$. It resolves the boundary layer and is advanced with the implicit scheme (@ref time_implicit).
- **H-grid (block 2):** a Cartesian background grid that carries the inflow, outflow and pitchwise periodicity. It is advanced with RK3 (@ref time_rk3).

The blocks overlap. The H-grid has a **hole** where the O-grid is, surrounded by a **fringe** of receiver points that are filled from the O-grid. The outermost rows of the O-grid are receivers filled from the H-grid. All other points are computed by their own block.

@image html overset_naca0012.png "Overset NACA0012 case (cases/naca0012): O-grid (black) in the H-grid (grey); H-grid fringe (red) and O-grid receiver rows (blue)"
@image latex overset_naca0012.png "Overset NACA0012 case: O-grid, H-grid, hole and fringes" width=\textwidth

The solver does not cut holes or search for donors. A preprocessor does this and writes:

- `flags.dat`: the labels, with hole points = 0 and segment ends around holes (@ref grid_labels "Node labels");
- `interp.dat`: for every receiver point \f$ (i, j) \f$ of block `ig`, the donor block, the donor cell \f$ (i_p, j_p) \f$ (lower-left rho-node of the donor cell) and the position of the receiver inside that cell, \f$ (\xi, \eta) \in [-\tfrac12, \tfrac12]^2 \f$, measured from the cell centre in donor index space.

A valid set-up needs every donor cell to be made of four **active** donor points. Active means neither a hole nor itself a receiver, so the interpolation is explicit and never chains. The generator `cases/naca0012/make_naca0012_overset.py` shows one way to do this: it inverts the O-grid mapping by Newton iterations, grows the hole as far as possible and checks the donor conditions.

# Exchange algorithm {#ov_algorithm}

`Interface` (interface.f90) runs at the end of every global time step (@ref time_step). The first call builds the send/receive lists (`interface_init`).

1. **Physical variables at rho-nodes.** For each block, the momenta are moved to the rho-node (`xint`/`yint`/`zint R`) and converted from contravariant to Cartesian components (`vec_cont_to_cart`). Everything is then divided by \f$ \sqrt{g} \f$:
   \f[
   \mathbf{f} = \left(\rho,\ \rho u_x,\ \rho u_y,\ \rho u_z,\ E\right) \quad \text{at the rho-nodes.}
   \f]
   These are grid-independent quantities, which is what makes interpolation between differently oriented grids meaningful.
2. **Span resolution.** If a block has half the spanwise points of the other (\f$ N_z = N_{z,\max}/2 \f$), its data are interpolated to the fine spanwise grid with `zint`. Any other ratio stops the run.
3. **Index-space gradients.** \f$ \partial\mathbf{f}/\partial\xi \f$ and \f$ \partial\mathbf{f}/\partial\eta \f$ at the rho-nodes come from the compact staggered derivative followed by the compact interpolation back (`xder L` then `xint R`, same in y), with \f$ \Delta\xi = \Delta\eta = 1 \f$.
4. **Halo exchange.** One column of halo values is received from the right neighbour in x, so that donor cells straddling a rank boundary are complete.
5. **Hermite interpolation** (`HermiteInterpolate`), described below. The rank that owns the donor cell evaluates the interpolant for all \f$ N_z \f$ planes and five variables. It sends the values with `MPI_Isend` / `MPI_Irecv` on `MPI_X_COMM` to the rank that owns the receiver point.
6. **Back to conserved variables.** Each block converts the Cartesian momenta back to contravariant components (`vec_cart_to_cont`) and multiplies by \f$ \sqrt{g} \f$. A coarse-span block keeps every other plane. The momenta are moved back to their staggered nodes (`L` interpolation).

@note Step 6 rewrites the momentum of **every** point of every block, not only the receivers: \f$ \rho u^1 \f$ goes u-node → rho-node → u-node. The round trip of the compact midpoint interpolation is not the identity. It acts as a mild low-pass filter once per step, with transfer function
\f[
T_{\rm int}^2(\omega) = \left[\frac{2p\cos(\omega/2) + 2q\cos(3\omega/2)}{1 + 2\alpha\cos\omega}\right]^2, \quad (\alpha,p,q) = (3/10, 3/4, 1/20).
\f]
It is close to 1 for well-resolved scales and vanishes at \f$ \omega = \pi \f$. This adds to the explicit filters of @ref disc_filter "Compact filter".

# Fourth-order Hermite interpolation {#ov_hermite}

Inside a donor cell with corners \f$ c = (L, K) \in \{0,1\}^2 \f$ at \f$ (i_p + L,\ j_p + K) \f$, let \f$ s = (-1)^L \f$ and \f$ t = (-1)^K \f$, and let \f$ (\xi, \eta) \f$ be the receiver position relative to the cell centre. The interpolant uses the values **and the index-space gradients** at the four corners (Delfs, 2001, formula 16):

\f[
f(\xi,\eta) = \sum_{c} \Big[ w_c\, f_c + w^{\xi}_c \left(\frac{\partial f}{\partial \xi}\right)_c + w^{\eta}_c \left(\frac{\partial f}{\partial \eta}\right)_c \Big],
\f]

with

\f[
w_c = \left(\tfrac12 - s\xi\right)\left(\tfrac12 - t\eta\right)\Big[1 - 2\Big(s\xi\big(\tfrac12 + s\xi\big) + t\eta\big(\tfrac12 + t\eta\big)\Big)\Big],
\f]
\f[
w^{\xi}_c = s\left(\tfrac14 - \xi^2\right)\left(\tfrac12 - s\xi\right)\left(\tfrac12 - t\eta\right),
\qquad
w^{\eta}_c = t\left(\tfrac14 - \eta^2\right)\left(\tfrac12 - t\eta\right)\left(\tfrac12 - s\xi\right).
\f]

`Hermite_u4_coeff` returns the 12 weights. With `q = 0` in that routine the formula reduces to bilinear interpolation. The corner ordering is \f$ M = 2K + L + 1 \f$, and the stencil offsets are in `istenc(:,2)`, `jstenc(:,2)` (interpStencil.f90).

@image html hermite_cell.svg "Donor cell, receiver point and the 12 Hermite data (values and xi/eta derivatives at the 4 corners)"
@image latex hermite_cell.pdf "Donor cell and Hermite data" width=0.5\textwidth

**Properties.**

- The interpolation is fourth-order accurate for smooth data. It is exact at the corners: \f$ w_c = 1 \f$ and \f$ w^\xi = w^\eta = 0 \f$ there.
- Because the gradients come from the sixth-order compact derivative, the interpolant keeps much of the spectral resolution of the scheme. Delfs designed it for aeroacoustic overset computations.
- The interpolation is done in the 2-D index space of the donor block, plane by plane in \f$ z \f$. There is no interpolation across \f$ z \f$ apart from step 2.
- **Shocks.** At a shock the corner derivatives are large and the cubic interpolant can overshoot. The LAD regularises the shock over a few cells, which keeps the overshoot bounded. A strong normal shock sitting exactly on a fringe remains a demanding case (see `cases/cylinder_overset`).

# Practical rules {#ov_rules}

- **Grid sizes.** Both blocks need the same \f$ N_y \f$, and \f$ N_x \f$ divisible by \f$ p_x \f$ (@ref grid_decomp).
- **Spacing in the overlap.** The overlap should have comparable cell sizes in both blocks (a ratio close to 1). Otherwise the high wavenumbers of the fine grid alias on the coarse one.
- **Fringe width.** At least 3 points on the H-grid. The O-grid uses `orecv` = 4 receiver rows in the generators. The donor cells of each block must lie outside the receivers of the other block.
- **Operators near holes.** They use the boundary closures of @ref spatial "Spatial schemes" at the hole edges (labels 1, 2, 3 / −3, −2, −1). Each active segment needs at least 7 points.
- **Single-block runs** (`ngrid = 1`). `Interface` returns immediately. The CGNS writers in this repository only handle 2 blocks and skip output otherwise.
