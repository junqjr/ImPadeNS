@page spatial Spatial discretization: compact schemes and filters

@tableofcontents

Every spatial operation in ImPadeNS is a **compact (Padé) finite-difference** operation along one grid line:
- an interpolation between the staggered nodes;
- a first derivative;
- a collocated fourth derivative (used for LAD);
- a low-pass filter.

Each of these requires the solution of a tridiagonal system per line. All operators assume unit spacing in index space (\f$ h = \Delta\xi = 1 \f$); the physical metrics enter through the equations (@ref formulation "Governing equations").

# Operator interface {#disc_ops}

| Direction | Interpolation | Derivative | 4th derivative | Filter | Gaussian (LAD) |
|---|---|---|---|---|---|
| \f$ \xi^1 \f$ (x) | `xint` | `xder` | `xder4coll` | `xfilt_everywhere`, `xfilt` (periodic) | `xgaussfilt` |
| \f$ \xi^2 \f$ (y) | `yint` | `yder` | `yder4coll` | `yfilt_everywhere`, `yfilt` | `ygaussfilt` |
| \f$ \xi^3 \f$ (z) | `zint` | `zder` | `zder4coll` | `zfilt` | `zgaussfilt` |

Calling convention, for example:

```fortran
call xder(n1, n2, n3, f, df, 'R', 'F', ig, ds, MPI_X_COMM)
```

The character arguments are:

- `L` / `R` gives the direction of the half-cell shift. `R` maps the shifted nodes (u, v, w, corner) **to** the rho-node; `L` maps rho-node values **to** the shifted node at \f$ i-\tfrac12 \f$.
- `F` / `G` selects the flow labels (holes cut) or the grid labels (see @ref grid_labels "Node labels"). In y, `P` / `N` force a periodic or non-periodic line without holes.
- `ig` is the grid block, which selects the labels; `ds` is the index spacing (1).

Files:
- **xops.mpi.f90, zops.mpi.f90** — wrappers that reorganise the data into lines (`lot` lines of length `n`). The line solves call the distributed versions in pade_ops.mpi.f90 (`MPI_pade_int`, `MPI_pade_der`, …), because x and z are split across ranks.
- **yops.f90** — y wrappers; y is never split, so they call the serial versions in pade_ops.f90 (`pade_int`, `pade_der`, `pade_der4coll`, `pade_filt_everywhere`).

All scheme coefficients are set once in `padecoeffs_init` (pade_ops.f90), stored in `intcoeffs_mod` and `dercoeffs_mod`.

# Midpoint interpolation {#disc_int}

For a value \f$ \hat f_m \f$ at node \f$ m \f$, from data \f$ f \f$ on the nodes shifted by half a cell:

\f[
\alpha\,\hat f_{m-1} + \hat f_m + \alpha\,\hat f_{m+1}
= p\left(f_{m+\frac12} + f_{m-\frac12}\right) + q\left(f_{m+\frac32} + f_{m-\frac32}\right),
\f]

Near the end of a segment, two situations arise, depending on the side and on the `L`/`R` direction:

- **"Outside" end.** The target node lies *outside* the outermost source node, half a cell beyond it. Example: the first u-node \f$ i = \tfrac12 \f$ when interpolating rho-node data with `L`. A one-sided extrapolation is used.
- **"Inside" end.** The target node lies between the last two source nodes, but the stencil is truncated. A one-sided interpolation is used.

| Point | \f$ \alpha \f$ | Right-hand side (source nodes ordered from the boundary inwards, offsets \f$ \tfrac12, \tfrac32, \dots \f$ from the target) | Order |
|---|---|---|---|
| interior | 3/10 | \f$ p = (9+10\alpha)/16 = 3/4,\ q = (6\alpha-1)/16 = 1/20 \f$ | 6 |
| outside end | 0 | \f$ \tfrac{1}{16}\left(35 f_{\frac12} - 35 f_{\frac32} + 21 f_{\frac52} - 5 f_{\frac72}\right) \f$ | 4 |
| next to outside end | 1/6 | \f$ p = (9+10\alpha)/16,\ q = 0 \f$ | 4 |
| inside end | 0 | \f$ \tfrac{1}{16}\left(5 f_{\frac12} + 15 f_{-\frac12} - 5 f_{-\frac32} + f_{-\frac52}\right) \f$ (offsets measured into the domain) | 4 |
| next to inside end | 1/4 | \f$ p = (9+10\alpha)/16,\ q = (6\alpha-1)/16 \f$ | 4 |

In the code these are `alfa_int, p_int, q_int` (interior), `alfazeroL, azeroL…` and `alfaoneL, poneL` (outside end), and `alfahalfR, ahalfR…` and `alfa3halfR…` (inside end). The `select case` on the node label in `pade_int` picks the row.

# First derivative on the staggered grid {#disc_der}

\f[
\alpha\,f'_{m-1} + f'_m + \alpha\,f'_{m+1}
= p\,\frac{f_{m+\frac12} - f_{m-\frac12}}{h} + q\,\frac{f_{m+\frac32} - f_{m-\frac32}}{h} .
\f]

The interior scheme is the sixth-order staggered scheme of Lele (1992):

\f[
\alpha = \frac{9}{62}, \qquad p = \frac{3(3-2\alpha)}{8} = \frac{63}{62}, \qquad q = \frac{22\alpha-1}{24} = \frac{17}{186} .
\f]

Its modified wavenumber is \f$ \omega' (\omega) = \big[2p\sin(\omega/2) + 2q\sin(3\omega/2)\big] / \big[1 + 2\alpha\cos\omega\big] \f$, close to \f$ \omega \f$ up to about \f$ 0.8\pi \f$.

Boundary closures follow the same outside/inside distinction (see the comments in `padecoeffs_init`, which refer to the "Global Conservation" notes of the original authors):

| Point | \f$ \alpha \f$ | Right-hand side (times \f$ 1/h \f$) | Order |
|---|---|---|---|
| outside end | 0 | \f$ \tfrac{1}{24}\left(-71 f_{\frac12} + 141 f_{\frac32} - 93 f_{\frac52} + 23 f_{\frac72}\right) \f$ | 3 |
| next to outside end | 1/22 | \f$ p = 3(3-2\alpha)/8,\ q = 0 \f$ | 4 |
| third point from outside end | 9/62 | interior | 6 |
| inside end | 0 | \f$ \tfrac{1}{24}\left(-23 f_{-\frac12} + 21 f_{\frac12} + 3 f_{\frac32} - f_{\frac52}\right) \f$ (signs mirrored on the right end) | 4 |
| next to inside end | 9/62 | interior | 6 |

# Collocated fourth derivative (LAD) {#disc_d4}

The LAD coefficients need \f$ \partial^4 f/\partial \xi^4 \f$ at the same nodes as \f$ f \f$ (`pade_der4coll`). The interior scheme is fourth order:

\f[
\tfrac14 f^{(4)}_{i-1} + f^{(4)}_i + \tfrac14 f^{(4)}_{i+1}
= \tfrac32\,\frac{f_{i+2} - 4f_{i+1} + 6 f_i - 4 f_{i-1} + f_{i-2}}{h^4} .
\f]

The first two points use second-order explicit six-point formulas, with coefficients (3, −14, 26, −24, 11, −2) and (2, −9, 16, −14, 6, −1).

The distributed version exchanges halos in z. `zder4coll` therefore needs at least 5 planes per rank (\f$ N_z/p_z \ge 5 \f$).

# Compact low-pass filter {#disc_filter}

The non-dissipative compact schemes need a low-pass filter for stability on curvilinear and overset grids. The code uses the sixth-order tridiagonal filter (Lele 1992; Gaitonde & Visbal):

\f[
\alpha_f\,\tilde f_{i-1} + \tilde f_i + \alpha_f\,\tilde f_{i+1}
= \sum_{n=0}^{3} \frac{a_n}{2}\left(f_{i+n} + f_{i-n}\right),
\f]
\f[
a_0 = \frac{11+10\alpha_f}{16},\quad a_1 = \frac{15+34\alpha_f}{32},\quad a_2 = \frac{-3+6\alpha_f}{16},\quad a_3 = \frac{1-2\alpha_f}{32} .
\f]

Its transfer function is

\f[
T(\omega) = \frac{a_0 + a_1\cos\omega + a_2\cos 2\omega + a_3\cos 3\omega}{1 + 2\alpha_f\cos\omega},
\qquad T(\pi) = 0,
\f]

and \f$ \alpha_f \to 0.5 \f$ means no filtering.

Near boundaries and hole edges, the 6th-order one-sided filters of Visbal & Gaitonde (2000) are used at points 2 and 3. Point 1 is not filtered.

Where and how strongly the filter is applied:

| Block | x | y | z |
|---|---|---|---|
| implicit (O-grid), after every step | \f$ \alpha_f \f$ = `filter_coeff` (`xfilt` if periodic, otherwise `xfilt_everywhere`) | the outer `nFiltImp` points, with \f$ \alpha_f \f$ ramped linearly from 0.5 (no filtering) to `filter_coeff` at the outer boundary (`yfilt`); the points closer to the wall are not filtered. With `nFiltImp` close to \f$ N_y \f$ the ramp starts near the wall: the IJHFF 2026 paper ramps from the buffer layer to the edge of the O-grid | `filter_coeff` |
| explicit (H-grid), after every step | `filter_coeff − 0.05` | `filter_coeff − 0.05` | `filter_coeff − 0.05` (see the note on \f$ \rho u^3 \f$ in @ref nav_issues "Known issues") |

The papers use `filter_coeff = 0.45`, hence 0.40 on the H-grid. The test cases in `cases/` use `nFiltImp = 20`.

# Gaussian filter for LAD coefficients {#disc_gauss}

The artificial coefficients are smoothed by the explicit 9-point Gaussian filter of Cook & Cabot (gaussianFilter.f90):

\f[
\tilde f_i = a_g f_i + b_g (f_{i+1}+f_{i-1}) + c_g (f_{i+2}+f_{i-2}) + d_g (f_{i+3}+f_{i-3}) + e_g (f_{i+4}+f_{i-4}),
\f]
\f[
(a_g, b_g, c_g, d_g, e_g) = \left(\tfrac{3565}{10368}, \tfrac{3091}{12960}, \tfrac{1997}{25920}, \tfrac{149}{12960}, \tfrac{107}{103680}\right).
\f]

# Line solvers {#disc_solvers}

The tridiagonal systems along y are solved serially per line. Along x and z they span several ranks and use the distributed solvers in tridiagonal.f90:

- `MPI_triDiagonalM`, `MPI_triPeriodicM`, and the LU forms `MPI_triDiagonalLU` / `MPI_triLUSolveM`.
- These are a partition (reduced-system) algorithm. Each rank eliminates its interior unknowns, a small reduced system couples the ranks (gathered over the communicator), and the interior is back-substituted.

Pentadiagonal versions (pentadiagonal.f90) serve the implicit x and z sweeps. penta1bc.f90 solves the **block** (5×5) pentadiagonal systems of the implicit y sweep.

@note On the optimized branch (`perf/batched-x-pade`), pade_cache.f90 caches the LU factors (`cached_triDiagonalLU`, `cached_triPeriodicLU`) and batches the k-planes of the x operators into one distributed solve. This divides the number of MPI messages by 7–11. The results are bitwise identical.
