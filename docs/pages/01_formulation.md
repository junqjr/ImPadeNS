@page formulation Governing equations in curvilinear coordinates

@tableofcontents

ImPadeNS solves the compressible Navier–Stokes equations in **strong conservation form written in tensor (contravariant) notation** on a body-fitted curvilinear grid. This page states the equations exactly as `fluxevaluate` (rhs.f90) assembles them, so each term can be traced to the code.

# Coordinates and metric tensor {#form_metrics}

Let \f$ \mathbf{x} = (x, y, z) \f$ be the Cartesian position and \f$ \xi^i \f$, \f$ i = 1,2,3 \f$, the computational coordinates. In the code, \f$ \xi^1 \f$ is the grid index \f$ i \f$ and \f$ \xi^2 \f$ is the grid index \f$ j \f$, with unit spacing (`ds = (1,1,1)`). \f$ \xi^3 \f$ is the spanwise index \f$ k \f$; the span is a straight, uniform, periodic direction, \f$ z = \Delta z\,\xi^3 \f$.

The covariant base vectors and the metric tensor are

\f[
\mathbf{a}_i = \frac{\partial \mathbf{x}}{\partial \xi^i}, \qquad
g_{ij} = \mathbf{a}_i\cdot\mathbf{a}_j, \qquad
g^{ij} = \left(g_{ij}\right)^{-1}, \qquad
\mathbf{a}^i = g^{ij}\mathbf{a}_j .
\f]

Because the grid is extruded in \f$ z \f$, \f$ g_{13} = g_{23} = 0 \f$ and \f$ g_{33} = \Delta z^2 \f$ is a constant. In the plane:

\f[
\sqrt{g} = J = x_{\xi} y_{\eta} - x_{\eta} y_{\xi}, \qquad
g_{11} = x_\xi^2 + y_\xi^2, \quad g_{12} = x_\xi x_\eta + y_\xi y_\eta, \quad g_{22} = x_\eta^2 + y_\eta^2,
\f]
\f[
g^{11} = \frac{g_{22}}{J^2}, \qquad g^{12} = -\frac{g_{12}}{J^2}, \qquad g^{22} = \frac{g_{11}}{J^2}, \qquad g^{33} = \frac{1}{g_{33}} .
\f]

The constant factor \f$ \sqrt{g_{33}} \f$ is left out of \f$ J \f$: it multiplies every equation and cancels.

The Christoffel symbols of the second kind are

\f[
\Gamma^i_{jk} = \mathbf{a}^i \cdot \frac{\partial^2 \mathbf{x}}{\partial \xi^j \partial \xi^k},
\f]

and only the in-plane ones are non-zero.

| Code array | Quantity |
|---|---|
| `dydx(:,:,1:4)` | \f$ (x_\xi,\; x_\eta,\; y_\xi,\; y_\eta) \f$ at the rho-node |
| `g11, g12, g22` (and `g33`, scalar) | \f$ g^{11}, g^{12}, g^{22} \f$ (contravariant), at the 4 node types |
| `g_11, g_12, g_22` (and `g_33`) | \f$ g_{11}, g_{12}, g_{22} \f$ (covariant), at the 4 node types |
| `Jac` | \f$ \sqrt{g} = J \f$ at the 4 node types |
| `c111, c112, c122, c211, c212, c222` | \f$ \Gamma^1_{11}, \Gamma^1_{12}, \Gamma^1_{22}, \Gamma^2_{11}, \Gamma^2_{12}, \Gamma^2_{22} \f$ |

The last index of the 2-D arrays is the node type: 1 = rho, 2 = u, 3 = v, 4 = corner (see @ref grid "Grids and input files"). The solver does **not** compute any of these quantities. They are read from `metrics.dat`, written by the grid preprocessor; the generators in `cases/` compute them analytically.

# Conserved variables {#form_vars}

The velocity is stored through its contravariant components \f$ u^i \f$, with \f$ \mathbf{u} = u^i \mathbf{a}_i \f$, so that \f$ u^1 \f$ is the velocity component along the \f$ \xi^1 \f$ direction, in index units per unit time. The solution vector is

\f[
\mathbf{q} = \sqrt{g}\,\begin{pmatrix} \rho \\ \rho u^1 \\ \rho u^2 \\ \rho u^3 \\ E \end{pmatrix},
\qquad E = \frac{p}{\gamma-1} + \frac{1}{2}\rho\, g_{ij} u^i u^j ,
\f]

which is the array `flowvars(ig)%qvec(:,:,:,1:5)`. On the staggered grid each component lives at its own node (see @ref grid_stagger):

- \f$ \sqrt{g}\rho \f$ and \f$ \sqrt{g}E \f$ at the rho-node;
- \f$ \sqrt{g}\rho u^1 \f$ at the u-node;
- \f$ \sqrt{g}\rho u^2 \f$ at the v-node;
- \f$ \sqrt{g}\rho u^3 \f$ at the w-node.

# Non-dimensional variables {#form_nondim}

Variables are scaled by free-stream density \f$ \rho_\infty \f$, free-stream speed of sound \f$ c_\infty \f$ and a reference length \f$ L \f$. Temperature is scaled by \f$ c_\infty^2/c_p \f$. Then

\f[
\rho_\infty = 1, \quad c_\infty = 1, \quad p_\infty = \frac{1}{\gamma}, \quad T_\infty = \frac{1}{\gamma-1}, \quad |\mathbf{u}_\infty| = M_\infty ,
\f]

and the equation of state reads

\f[
p = \frac{\gamma-1}{\gamma}\,\rho T .
\f]

`eval_primvars` (rhs_aux.f90) returns \f$ \sqrt{g}\,p \f$ and \f$ T = \gamma p / ((\gamma-1)\rho) \f$.

The Reynolds number read from `parameters.inp` is the **acoustic** Reynolds number:

\f[
Re = \frac{\rho_\infty c_\infty L}{\mu_\infty} = \frac{Re_U}{M_\infty},
\f]

where \f$ Re_U \f$ is based on the free-stream velocity.

Viscosity follows Sutherland's law with \f$ S = S^\ast/T^\ast_\infty \f$ (`mu_const`):

\f[
\frac{\mu}{Re} = \frac{1}{Re}\,\big[(\gamma-1)T\big]^{3/2}\,\frac{1+S}{(\gamma-1)T + S},
\f]

where \f$ (\gamma-1)T = T/T_\infty \f$. This is `mustore` in rhs.f90 and `tmp1` in lhs.f90. The thermal diffusivity coefficient is \f$ \mu/(Re\,Pr) \f$, because \f$ T \f$ is scaled with \f$ c_\infty^2/c_p \f$.

# Conservation equations {#form_eqs}

With covariant differentiation of a vector \f$ u^i_{|j} = \partial u^i/\partial \xi^j + \Gamma^i_{jk} u^k \f$, the equations integrated by the solver are:

**Mass**
\f[
\frac{\partial (\sqrt{g}\rho)}{\partial t} + \frac{\partial}{\partial \xi^j}\left(\sqrt{g}\,\rho u^j\right) = 0
\f]

**Momentum** (\f$ i = 1,2,3 \f$)
\f[
\frac{\partial (\sqrt{g}\rho u^i)}{\partial t}
+ \frac{\partial}{\partial \xi^j}\Big[\sqrt{g}\left(\rho u^i u^j + g^{ij} p - \tau^{ij}\right)\Big]
+ \Gamma^i_{jk}\,\sqrt{g}\left(\rho u^j u^k + g^{jk} p - \tau^{jk}\right) = 0
\f]

**Total energy**
\f[
\frac{\partial (\sqrt{g}E)}{\partial t}
+ \frac{\partial}{\partial \xi^j}\Big[\sqrt{g}\Big((E+p)u^j - \tau^{jk} g_{kl}u^l - \kappa_{\rm eff}\, g^{jk}\frac{\partial T}{\partial \xi^k}\Big)\Big] = 0
\f]

The source term with the Christoffel symbols in the momentum equation is what remains of the conservation law once it is written for contravariant components. In the code it is accumulated in the array `Source(:,:,:,1:4)`, holding \f$ -\rho u^j u^k - g^{jk}p + \tau^{jk} \f$ for \f$ (j,k) = (1,1), (2,1), (1,2), (2,2) \f$. It is then contracted with `c111 … c222` (rhs.f90, after the y-momentum fluxes). Since \f$ \Gamma^i_{3k} = 0 \f$, the z-momentum equation has no source term.

The right-hand side returned by `fluxevaluate` is

\f[
\mathbf{F}(\mathbf{q}) = -\frac{\partial \mathbf{f}^j}{\partial \xi^j} - \mathbf{s},
\f]

so that \f$ \partial \mathbf{q}/\partial t = \mathbf{F}(\mathbf{q}) \f$. This array is called `qflux` or `fluxvec` in the time integrators.

# Viscous stress and heat flux {#form_visc}

The stress tensor (contravariant components) includes the molecular, sub-grid and artificial (LAD) contributions:

\f[
\tau^{ij} = \mu_s\left(g^{ik}u^j_{|k} + g^{jk}u^i_{|k}\right)
- \frac{2}{3}\mu_s\, g^{ij}\,u^k_{|k}
+ \beta^\ast\, g^{ij}\,u^k_{|k},
\qquad \mu_s = \frac{\mu}{Re} + \mu_{\rm sgs} + \mu^\ast ,
\f]

\f[
\kappa_{\rm eff} = \frac{\mu}{Re\,Pr} + \kappa_{\rm sgs} + \kappa^\ast .
\f]

Here \f$ \mu^\ast \f$, \f$ \beta^\ast \f$ and \f$ \kappa^\ast \f$ are the artificial shear viscosity, bulk viscosity and conductivity of the LAD scheme (next section).

In rhs.f90, `Sij` holds \f$ g^{ik}u^j_{|k} + g^{jk}u^i_{|k} \f$ and `tau` holds \f$ \sqrt{g}\,\tau^{ij} \f$:
- diagonal components at the rho-node;
- \f$ \tau^{12}, \tau^{21} \f$ at the corner node;
- \f$ \tau^{13}, \tau^{31} \f$ at the u–w edge;
- \f$ \tau^{23}, \tau^{32} \f$ at the v–w edge.

For the energy equation the stress is evaluated again **without** the sub-grid viscosity. The viscous work \f$ \tau^{jk} g_{kl} u^l \f$ uses the covariant velocity \f$ u_k = g_{kl}u^l \f$, built in the "viscous dissipation" block of rhs.f90.

@note The comment block in rhs.f90 warns that the \f$ g^{12} \f$ part of the dilatation term in \f$ \tau^{12} \f$ is only approximate on non-orthogonal grids.

# Localized artificial diffusivity (LAD) {#form_lad}

Shocks are captured by adding artificial transport coefficients that are large only where the solution is under-resolved. This is the LAD approach of Cook (2007) and Kawai, Shankar & Lele (2010). The turbine papers use the **LAD-D2-0** variant: artificial bulk viscosity and conductivity, no artificial shear viscosity (`useArtVis_mu = F`).

For each coefficient \f$ \phi \f$, the code computes:

- a collocated fourth derivative \f$ \partial^4 \phi/\partial (\xi^l)^4 \f$ in each direction (`xder4coll`, `yder4coll`, `zder4coll`);
- the grid spacing projected on the direction of the relevant gradient,
  \f[
  \Delta_{l,n}^2 = \left(\Delta x_l\, n_x + \Delta y_l\, n_y\right)^2, \qquad \mathbf{n} = \frac{\nabla\rho}{|\nabla\rho|}\ \text{or}\ \frac{\nabla T}{|\nabla T|},
  \f]
  where \f$ (\Delta x_l, \Delta y_l) \f$ is the grid step along \f$ \xi^l \f$ (array `shockvars%delta`) and \f$ \Delta_3 = \Delta z \f$ (`deltaZ`).

The coefficients are then

\f[
\beta^\ast = C_\beta\,\rho\,f_{\rm D}\,\Big|\sum_{l=1}^{3} \frac{\partial^4 \theta}{\partial (\xi^l)^4}\,\Delta_{l,n}^2\Big|,
\qquad \theta = u^k_{|k}\ \text{(dilatation)},
\f]

\f[
\kappa^\ast = \frac{C_\kappa}{\gamma}\,\frac{\rho c}{T}\,\Big|\sum_{l=1}^{3} \frac{\partial^4 T}{\partial (\xi^l)^4}\,\big|\Delta_{l,n}\big|\Big|,
\f]

\f[
\mu^\ast = C_\mu\,\rho\,f_{\rm sh}\,\Big|\sum_{l=1}^{3} \frac{\partial^4 |S|}{\partial (\xi^l)^4}\,\left(\Delta x_l^2 + \Delta y_l^2\right)\Big| \quad \text{(only if useArtVis\_mu)},
\f]
\f[
f_{\rm sh} = H(Q - 10^4)\,H\!\left(\tfrac{p_\infty}{4} - p\right)\frac{|\boldsymbol{\omega}|^2}{|\boldsymbol{\omega}|^2 + \theta^2 + \epsilon},
\f]
with \f$ |S| \f$ the strain-rate magnitude and \f$ Q \f$ the second invariant of the velocity gradient (array `q_criterion`). The thresholds are hard-wired in rhs.f90.

The Ducros-type sensor restricts \f$ \beta^\ast \f$ to compressions and removes it in vortical regions:

\f[
f_{\rm D} = H(-\theta)\,\frac{\theta^2}{\theta^2 + |\boldsymbol{\omega}|^2 + \epsilon},
\qquad H = \text{Heaviside} .
\f]

Each coefficient is finally smoothed by an 8th-order Gaussian filter in the three directions (`xgaussfilt`, `ygaussfilt`, `zgaussfilt`; coefficients in gaussianFilter.f90).

The constants \f$ (C_\mu, C_\beta, C_\kappa) \f$ are read from `parameters.inp` (`Cmu_art`, `Cb_art`, `Ck_art`). The test cases use \f$ C_\beta = 1.75 \f$ and \f$ C_\kappa = 0.01 \f$, the values recommended by Kawai et al. (2010).

The coefficients are recomputed only once per time step: `artvisflag` is true at the first RK stage or the first Newton sub-iteration, and the values are frozen for the following ones.

# Sub-grid scale model {#form_sgs}

When `useSGSModel = T` (and only in 3-D), a dynamic model provides \f$ \mu_{\rm sgs} \f$ and the sub-grid conductivity. It is evaluated in sgsmodel.f90 (`sgs_coeffs`) using the test filter of testfilter.f90. It is evaluated once per time step, at the first stage (`sgsflag`). The turbine LES of the papers is run without it, as an implicit LES: the compact filter (see @ref disc_filter "Compact filter") provides the sub-grid dissipation.

# Body force {#form_bodyforce}

With `usebodyforce = T`, body_force.f90 adds an unsteady body force to the momentum equations near the wall, to trip the boundary layer. The force is modelled as the force of a plasma actuator: an electric field between two plates with a breakdown field strength, a charge density and a discharge time. Its spanwise phase is random. This follows Sansica (2015), and the turbine papers use it to obtain bypass transition. The actuator location and amplitude are set in body_force.f90 itself.
