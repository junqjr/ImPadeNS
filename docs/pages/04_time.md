@page timeint Time integration: RK3 and the implicit Beam–Warming scheme

@tableofcontents

Each grid block is advanced by its own scheme (`tscheme` in `stagrid.dat`):

- the explicit **low-storage RK3** for blocks without walls (background H-grid);
- the implicit **BDF2 / approximate-factorization (Beam–Warming) scheme** for blocks with walls, where the wall-normal spacing is tiny and an explicit CFL limit would be prohibitive.

Both evaluate the same right-hand side \f$ \mathbf{F}(\mathbf{q}) \f$ (`fluxevaluate`, see @ref formulation "Governing equations").

# One global time step {#time_step}

`simulate` (simulate.f90) loops over iterations and calls `timestep` (timestep.f90). The time step size is either fixed or computed from a CFL number:

- **Fixed:** `fact_CFL < 0` in `parameters.inp`.
- **CFL-based:** `eval_timestep` (update_timestep.f90) computes the convective limit and the diffusive limits for \f$ \mu \f$, \f$ \beta^\ast \f$ and \f$ \kappa^\ast \f$, and applies a factor 0.2 to the diffusive ones.

`timestep` then does, in this order:

1. **All explicit blocks** (`tscheme = 0`): `tfac` sub-steps of `rk3` with \f$ \Delta t/\text{tfac} \f$. Inflow disturbance increments are interpolated linearly over the sub-steps.
2. **All implicit blocks** (`tscheme = 1`): `tfac` sub-steps of `imp_341`.
3. `time = time + dt`.
4. **`Interface`**: the overset exchange (@ref overset "Overset grids"). It fills the receiver points of each block (H-grid fringe, O-grid outer rows) from the donors at the new time level.

The two block types therefore exchange information **once per global step**. Each block integrates with boundary values from the previous exchange, so they are coupled explicitly (loosely).

```
simulate
 `- loop over iterations
     |- eval_timestep            (if fact_CFL >= 0)
     |- timestep
     |   |- rk3       (every explicit block, tfac times)
     |   |- imp_341   (every implicit block, tfac times)
     |   `- Interface (overset exchange)
     |- writeout / writeoutavg2D (CGNS, at output times)
     `- write_restart            (every frestart iterations)
```

# Explicit RK3 {#time_rk3}

`rk3` uses the three-stage, low-storage, third-order Runge–Kutta scheme of Spalart, Moser & Rogers (1991), as used by Akselvoll & Moin (1996), whose thesis the code comments cite. For stages \f$ k = 1,2,3 \f$, starting from \f$ \mathbf{q}^{(0)} = \mathbf{q}^n \f$:

\f[
\mathbf{q}^{(k)} = \mathbf{q}^{(k-1)} + \Delta t\left[\gamma_k\,\mathbf{F}\big(\mathbf{q}^{(k-1)}\big) + \zeta_k\,\mathbf{F}\big(\mathbf{q}^{(k-2)}\big)\right],
\qquad \mathbf{q}^{n+1} = \mathbf{q}^{(3)},
\f]
\f[
\gamma = \left(\tfrac{8}{15},\ \tfrac{5}{12},\ \tfrac{3}{4}\right), \qquad
\zeta = \left(0,\ -\tfrac{17}{60},\ -\tfrac{5}{12}\right),
\f]

with intermediate times \f$ t + (0, \tfrac{8}{15}, \tfrac{2}{3})\Delta t \f$. These are `RKCNgamma`, `RKCNzeta` and `dtfac` in `timestep_init`.

At each stage:

- **Sponges.** `Isponge` / `Jsponge` add \f$ -\sigma(\mathbf{x})(\mathbf{q} - \mathbf{q}_{\rm ref}) \f$ to \f$ \mathbf{F} \f$.
- **Boundary values.** `supersonicInflowBCx` and `supersonicOutflowBCx` overwrite the boundary columns.
- **Frozen coefficients.** The LAD and SGS coefficients are computed at stage 1 only.

After the third stage, the solution is filtered in x, y and z (@ref disc_filter "Compact filter") and checked for NaNs (`nanDetect`).

# Implicit scheme {#time_implicit}

## BDF2 with Newton sub-iterations {#time_bdf2}

`imp_341` discretizes \f$ \partial\mathbf{q}/\partial t = \mathbf{F}(\mathbf{q}) \f$ with the second-order backward difference formula:

\f[
\frac{3\mathbf{q}^{n+1} - 4\mathbf{q}^{n} + \mathbf{q}^{n-1}}{2\Delta t} = \mathbf{F}(\mathbf{q}^{n+1})
\quad\Longleftrightarrow\quad
\mathbf{q}^{n+1} = \mathbf{q}^n + \tfrac13\left(\mathbf{q}^n - \mathbf{q}^{n-1}\right) + \beta\,\Delta t\,\mathbf{F}(\mathbf{q}^{n+1}),
\qquad \beta = \tfrac23 .
\f]

The very first step of a run uses implicit Euler (\f$ \beta = 1 \f$, no history term). The history term \f$ \mathbf{q}^n - \mathbf{q}^{n-1} \f$ is stored in `flowvars(ig)%dqnm1` and written to the restart file.

The nonlinear equation is solved with `nimp = 3` Newton-like sub-iterations. Starting from \f$ \mathbf{q}^{(0)} = \mathbf{q}^n \f$:

\f[
\Big[\mathbf{I} - \beta\Delta t\,\frac{\partial \mathbf{F}}{\partial \mathbf{q}}\Big]\,\Delta\mathbf{q}
= \underbrace{\mathbf{q}^n + \tfrac13\big(\mathbf{q}^n - \mathbf{q}^{n-1}\big) + \beta\Delta t\,\mathbf{F}\big(\mathbf{q}^{(m)}\big) - \mathbf{q}^{(m)}}_{\texttt{dq}\ \text{(right-hand side)}},
\qquad
\mathbf{q}^{(m+1)} = \mathbf{q}^{(m)} + \Delta\mathbf{q} .
\f]

The right-hand side contains the full high-order \f$ \mathbf{F} \f$, so the converged solution has the accuracy of the spatial scheme. The left-hand side is only an approximation of the Jacobian: it affects the convergence of the sub-iterations and the stability, not the result. The LAD coefficients are computed at the first sub-iteration and frozen.

Before the solve, \f$ \Delta(\sqrt{g}\rho u^i) \f$ is moved from the u-, v- and w-nodes to the rho-node (`xint`/`yint`/`zint R`): the implicit operator works with collocated variables. After the solve it is moved back (`L`).

## Approximate factorization {#time_af}

`implicitsolve` (lhs.f90) factorizes the implicit operator direction by direction, in the order z, x, y:

\f[
\Big[\mathbf{I} + \beta\Delta t\,\delta_\zeta \mathbf{C}\Big]
\Big[\mathbf{I} + \beta\Delta t\,\delta_\xi \mathbf{A}\Big]
\Big[\mathbf{I} + \beta\Delta t\,\big(\delta_\eta \mathbf{B} - \delta_\eta \mathbf{V}\delta_\eta + \mathbf{S}\big)\Big]\,\Delta\mathbf{q} = \texttt{dq},
\f]

where:

- \f$ \mathbf{A}, \mathbf{B}, \mathbf{C} \f$ are the Jacobians of the inviscid contravariant fluxes \f$ \sqrt{g}(\rho u^i u^j + g^{ij}p, \dots) \f$ along \f$ \xi, \eta, \zeta \f$;
- \f$ \mathbf{V} \f$ is the wall-normal (thin-layer) viscous Jacobian;
- \f$ \mathbf{S} \f$ is the Jacobian of the Christoffel source terms.

Viscous terms are treated implicitly **only in the wall-normal direction** \f$ \eta \f$: that is the direction with the tiny wall spacing.

## Diagonalized sweeps in x and z {#time_diag}

In \f$ \xi \f$ and \f$ \zeta \f$ the inviscid Jacobians are diagonalized (Pulliam & Chaussee, 1981):

\f[
\mathbf{A} = \mathbf{T}_\xi \boldsymbol{\Lambda}_\xi \mathbf{T}_\xi^{-1},
\qquad
\boldsymbol{\Lambda}_\xi = \mathrm{diag}\left(U^1,\ U^1,\ U^1,\ U^1 + \sqrt{g^{11}}\,c,\ U^1 - \sqrt{g^{11}}\,c\right),
\f]

so that

\f[
\mathbf{I} + \beta\Delta t\,\delta_\xi\mathbf{A} \;\approx\; \mathbf{T}_\xi\left[\mathbf{I} + \beta\Delta t\,\delta_\xi\boldsymbol{\Lambda}_\xi\right]\mathbf{T}_\xi^{-1} .
\f]

Each characteristic variable then needs a **scalar** banded solve. The transforms are `Txinv_transform` / `Tx_transform` and `Tzinv_transform` / `Tz_transform`; `Ninv_transform` applies \f$ \mathbf{N}^{-1} = \mathbf{T}_\xi^{-1}\mathbf{T}_\zeta \f$ between the z and x sweeps. The eigenvector matrices use \f$ \alpha = \rho/(\sqrt{2}\,c) \f$; the switch `eswitch` = (0, 0, 0, +1, −1) selects the eigenvalue of each characteristic.

The derivative \f$ \delta_\xi \f$ in the left-hand side is a **compact** operator: the collocated sixth-order scheme with \f$ \alpha = 1/3,\ a = 14/9,\ b = 1/9 \f$. Multiplying through by the compact left-hand side gives, for each characteristic \f$ l \f$ with eigenvalue \f$ \lambda \f$ and \f$ \sigma = \beta\Delta t/\Delta\xi \f$ (`fac`):

\f[
\tfrac13 \Delta w_{i-1} + \Delta w_i + \tfrac13 \Delta w_{i+1}
+ \sigma\left[\tfrac{7}{9}\left(\lambda\Delta w\right)_{i+1} - \tfrac{7}{9}\left(\lambda\Delta w\right)_{i-1}
+ \tfrac{1}{36}\left(\lambda\Delta w\right)_{i+2} - \tfrac{1}{36}\left(\lambda\Delta w\right)_{i-2}\right]
= \tfrac13 r_{i-1} + r_i + \tfrac13 r_{i+1},
\f]

where \f$ \Delta w = \mathbf{T}^{-1}\Delta\mathbf{q} \f$ and \f$ r \f$ is the transformed right-hand side. The coefficients are `lhsalfa`, `lhsp` = 28/36 and `lhsq` = 1/36 in `xADIsweep`. The result is a pentadiagonal system per line. It is solved across the \f$ p_x \f$ ranks with `MPI_pentaPeriodicM` (periodic O-grid) or `MPI_pentaDiagonalM`, using two halo values exchanged with each neighbour.

### x boundary rows (non-periodic implicit blocks)

| `xbc` | First / last row |
|---|---|
| 200 (inflow) | \f$ \Delta w_1 = \mathbf{T}^{-1}(\mathbf{q}_{\rm in} - \mathbf{q}_1) \f$: Dirichlet on all characteristics, from the stored inflow state `u_x0` |
| 300 (PNS outflow) | one-sided row \f$ \Delta w_N + 1.5\,\sigma\,\lambda\,(\dots) \f$ (second-order one-sided difference of \f$ \lambda\Delta w \f$) |

The second row uses the fourth-order compact stencil \f$ (\alpha, a/2, b/4) = (1/4, 3/4, 0) \f$. The third row uses \f$ (37/112, 87/112, 3/112) \f$. The interior rows use \f$ (1/3, 7/9, 1/36) \f$.

@warning The non-periodic x-ADI was marked "not tested" by its author (lhs.f90). It needs \f$ p_x \ge 4 \f$, the outflow needs a sponge, and the x filter must be the non-periodic one (fixed in 2026, see @ref nav_issues "Known issues"). The Degrez case in `cases/degrez_sbli` exercises this path.

## Block-pentadiagonal sweep in y {#time_ysweep}

The \f$ \eta \f$ factor is **not** diagonalized. It keeps the full 5×5 blocks so that the viscous Jacobian, the source Jacobian and the wall conditions can be included. `yADIsweep` assembles:

- \f$ \mathbf{B} \f$: Jacobian of \f$ (\rho u^2,\ \rho u^1u^2,\ \rho u^2u^2 + g^{22}p,\ \rho u^3u^2,\ (E+p)u^2) \f$ with respect to \f$ (\rho, \rho u^1, \rho u^2, \rho u^3, E) \f$ (array `Jac_y`). It is written with the contravariant velocity `vcont`, the covariant velocity `vcov` and \f$ q^2 = g_{ij}u^iu^j \f$.
- \f$ \mathbf{V} = (\mu g^{22}/Re)\,\mathbf{R} \f$: thin-layer viscous Jacobian. \f$ \mathbf{R} \f$ maps \f$ \Delta\mathbf{q} \f$ to the increments of \f$ (u^1, \tfrac43 u^2, u^3, \text{energy}) \f$. The \f$ \eta \f$-derivative of the coefficient adds \f$ (\mu g^{22})_{,\eta}\mathbf{R} \f$ to \f$ \mathbf{B} \f$ (`viscoeff1`, `viscoeff2`).
- The artificial bulk viscosity \f$ \beta^\ast \f$ adds to the \f$ u^2 \f$ and energy rows in the same way (`viscoeff1_b`, `viscoeff2_b`).
- \f$ \mathbf{S} \f$: the Christoffel source terms \f$ \Gamma^i_{jk}(\dots) \f$ linearized with the x-Jacobian (`Jac_x`) and \f$ \mathbf{B} \f$, added to the diagonal blocks.

The discrete operators are:

- **Interior:** compact first derivative (\f$ \alpha = 1/3 \f$, same coefficients as in x) and fourth-order compact second derivative with the same left-hand side:
\f[
\tfrac13 f''_{j-1} + f''_j + \tfrac13 f''_{j+1}
= \tfrac{8}{9}\,(f_{j+1} - 2f_j + f_{j-1}) + \tfrac{7}{36}\,(f_{j+2} - 2f_j + f_{j-2}).
\f]
- **Near the ends:** explicit one-sided 4th/3rd-order formulas on the first two and last two points.

The resulting block-pentadiagonal system (`pmat`, five 5×5 blocks per row) is solved by `penta1bc` (penta1bc.f90). The y direction is never split across ranks, so this solve is local.

### Wall rows (`ybc(1) = 0`) {#time_wall}

The first rho-node is half a cell above the wall. The wall conditions replace the first row of the system by boundary-interpolation formulas. These are the extrapolation coefficients of the interpolation operator, `azeroL…ezeroL`: the increment extrapolated to the wall must cancel the current wall value.

- **No slip:** \f$ \sum_m a_m\,\Delta(\rho u^i)_m = -(\rho u^i)_{\rm wall} \f$ for \f$ i = 1,2,3 \f$, so the wall velocity is zero after the step. In Euler mode only \f$ \rho u^2 = 0 \f$ is imposed.
- **Energy row:**
  - isothermal: the temperature interpolated to the wall is driven to \f$ T_w \f$ (read in `steady_3D.dat`);
  - adiabatic: the wall-normal temperature derivative (`yder L`) is driven to zero.
  - The choice is made at run time by `wallbc.inp`; the default is isothermal.
- **Top row:** the top boundary of an O-grid is a receiver row; its increments are overwritten by the next `Interface` call.

## After the sub-iterations {#time_afterimp}

- **Filtering.** \f$ \mathbf{q} \f$ is filtered in x, in z, and near the outer boundary in y (@ref disc_filter "Compact filter").
- **History.** `dqnm1` is updated to \f$ \mathbf{q}^{n+1} - \mathbf{q}^n \f$.
- **NaN check.** A NaN in any rank stops the run (`foundNaN`, all-reduced).

## Stability notes {#time_stability}

- **Implicit grids.** Typical runs use an acoustic CFL of 1–1.5, based on the wall-parallel spacing of the O-grid. The wall-normal CFL is much larger.
- **What is approximate.** The left-hand side neglects the viscous terms in \f$ \xi \f$ and \f$ \zeta \f$, the cross-derivative terms, and the LAD shear viscosity and conductivity.
- **No implicit dissipation.** The LHS has no implicit artificial dissipation. Strong shocks normal to a grid line inside an implicit block are therefore a weak point: the supersonic cylinder case in `cases/cylinder_overset` documents divergence at bow-shock formation.
