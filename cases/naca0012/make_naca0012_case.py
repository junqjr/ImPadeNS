#!/usr/bin/env python3
"""
Generate a small NACA0012 test case for ImPadeNS (single O-grid block).

Writes, in the output folder:
  stagrid.dat    grid coordinates on the staggered nodes + BC identifiers
  flags.dat      x/y node labels used by the compact schemes
  interp.dat     inter-block interpolation info (empty: single block)
  metrics.dat    dydx, g^ij, g_ij, sqrt(g) and Christoffel symbols at the
                 rho-, u-, v- and corner nodes
  steady_3D.dat  initial condition (freestream, velocity damped at the wall)
  parameters.inp, spongedefs.inp

All binary files are Fortran sequential unformatted, big-endian, 8-byte
reals, matching the solver build flags (-r8 -convert big_endian).

Conventions (taken from the solver sources):
  * computational spacing ds = (1, 1, 1): xi = i, eta = j, zeta = k
  * rho-node (i, j); u-node (i-1/2, j); v-node (i, j-1/2);
    corner (tau) node (i-1/2, j-1/2); w-node (k-1/2)
  * metric location index: 1 = rho, 2 = u, 3 = v, 4 = corner
  * dydx(:,:,1:4) = (x_xi, x_eta, y_xi, y_eta) at the rho-node
  * Christoffel symbols c111, c112, c122, c211, c212, c222 = Gamma^k_ij
  * x (i) is periodic around the airfoil, y (j) goes from the wall
    (v-node j = 1, ybc(1) = 0) to the far field (ybc(2) = 100, sponge)
  * z is periodic (span Lz)
  * nondimensionalisation: rho_inf = 1, c_inf = 1, p_inf = 1/gamma,
    T_inf = 1/(gamma-1), u_inf = Ma, chord = 1
  * conserved variables q = J*(rho, rho u^1, rho u^2, rho u^3, E) with
    contravariant velocities and J = x_xi*y_eta - x_eta*y_xi

The mapping is analytic (trigonometric series in xi, closed-form in eta),
so the metrics are evaluated exactly at every staggered location.

Usage: python3 make_naca0012_case.py --help
"""
import argparse
import os
import numpy as np


# ---------------------------------------------------------------------
# Fortran unformatted (sequential, big-endian) writer
# ---------------------------------------------------------------------
class FortranFile:
    def __init__(self, path):
        self.f = open(path, "wb")

    def record(self, *arrays):
        payload = b"".join(np.ascontiguousarray(a).tobytes() for a in arrays)
        n = np.array([len(payload)], dtype=">i4").tobytes()
        self.f.write(n + payload + n)

    def close(self):
        self.f.close()


def i4(*v):
    return np.array(v, dtype=">i4")


def f8(*v):
    return np.array(v, dtype=">f8")


def ford(a, dtype=">f8"):
    """Flatten an array indexed [i, j, ...] in Fortran order."""
    return np.asarray(a).astype(dtype).ravel(order="F")


# ---------------------------------------------------------------------
# Airfoil surface as a trigonometric series in xi
# ---------------------------------------------------------------------
def naca00xx(x, t=0.12):
    # closed trailing edge version of the 4-digit thickness law
    return 5.0 * t * (0.2969 * np.sqrt(np.maximum(x, 0.0)) - 0.1260 * x
                      - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)


class Surface:
    """Z_s(xi) and unit normal n(xi) as truncated Fourier series.

    The airfoil is traversed clockwise (TE -> lower side -> LE -> upper
    side) so that (xi, eta) with eta pointing outward is right-handed.
    The sharp trailing edge is replaced by a circular cap of radius r_te
    (default 0.01 chord) so that an O-grid can resolve it; the airfoil
    therefore ends at x ~ 0.94.
    """

    def __init__(self, nx, nfine=8192, filt_order=8, r_te=1.0e-2, smooth=3.0e-3,
                 a_le=4.0, w_le=0.05, a_te=5.0, w_te=0.03):
        # 1) NACA0012 cut where the half-thickness equals r_te and closed by a
        #    circular cap of radius r_te (rounded trailing edge, resolvable by
        #    an O-grid). Traversed clockwise starting at the TE.
        lo, hi = 0.5, 1.0
        for _ in range(100):
            xm = 0.5 * (lo + hi)
            lo, hi = (xm, hi) if naca00xx(xm) > r_te else (lo, xm)
        xc = 0.5 * (lo + hi)
        nb = 20000
        bt = np.linspace(0.0, np.pi, nb)
        xs = 0.5 * xc * (1.0 + np.cos(bt))                    # xc -> 0
        lower = xs - 1j * naca00xx(xs)
        upper = (xs - 1j * naca00xx(xs)).conj()[::-1]        # 0 -> xc
        z0 = np.concatenate([xc + r_te * np.exp(1j * np.linspace(0.0, -0.5 * np.pi, 200))[:-1],
                             lower[:-1], upper[:-1],
                             xc + r_te * np.exp(1j * np.linspace(0.5 * np.pi, 0.0, 200))[:-1]])
        seg = np.abs(np.diff(np.append(z0, z0[0])))
        s0 = np.concatenate([[0.0], np.cumsum(seg)])
        P = s0[-1]
        m = 2**15
        su = P * np.arange(m) / m
        zu = np.interp(su, s0, np.append(z0.real, z0.real[0])) + \
             1j * np.interp(su, s0, np.append(z0.imag, z0.imag[0]))

        # 2) remove the slope kinks where the cap meets the surface:
        #    light periodic Gaussian smoothing in arc length
        kk = np.fft.fftfreq(m, d=P / m) * 2.0 * np.pi
        zu = np.fft.ifft(np.fft.fft(zu) * np.exp(-0.5 * (kk * smooth) ** 2))
        # re-sample uniformly in arc length after smoothing
        seg = np.abs(np.diff(np.append(zu, zu[0])))
        s1 = np.concatenate([[0.0], np.cumsum(seg)])
        P = s1[-1]
        su = P * np.arange(m) / m
        zc = np.append(zu, zu[0])
        zu = np.interp(su, s1, zc.real) + 1j * np.interp(su, s1, zc.imag)

        # 3) point distribution: clustered at the LE (s = P/2) and TE (s = 0)
        def dper(a, b):
            d = np.abs(a - b) % P
            return np.minimum(d, P - d)
        dens = 1.0 + a_le * np.exp(-(dper(su, 0.5 * P) / w_le) ** 2) \
                   + a_te * np.exp(-(dper(su, 0.0) / w_te) ** 2)
        cum = np.concatenate([[0.0], np.cumsum(dens)]) / dens.sum()
        sfull = np.append(su, P)
        tgt = np.arange(nfine) / nfine
        s_of_xi = np.interp(tgt, cum, sfull)
        z = np.interp(s_of_xi, sfull, np.append(zu.real, zu.real[0])) + \
            1j * np.interp(s_of_xi, sfull, np.append(zu.imag, zu.imag[0]))

        k = np.fft.fftfreq(nfine, d=1.0 / nfine)        # integer wavenumbers
        kc = nx / 2.0      # band-limit the mapping to the grid (smooth metrics)
        sigma = np.exp(-36.0 * (np.abs(k) / kc) ** filt_order)
        sigma[np.abs(k) > kc] = 0.0
        self.k = k
        self.zhat = np.fft.fft(z) / nfine * sigma

        # unit outward normal from the filtered tangent, then its series
        dz = np.fft.ifft(1j * k * self.zhat) * nfine
        nrm = 1j * dz / np.abs(dz)
        self.nhat = np.fft.fft(nrm) / nfine * sigma
        # keep only the retained modes (faster evaluation)
        keep = sigma > 0
        self.k, self.zhat, self.nhat = k[keep], self.zhat[keep], self.nhat[keep]
        self.nx = nx

    def _eval(self, coef, xi, order):
        # xi in index units, beta = 2 pi (xi - 1) / nx
        beta = 2.0 * np.pi * (np.asarray(xi) - 1.0) / self.nx
        dbeta = 2.0 * np.pi / self.nx
        ph = np.exp(1j * np.multiply.outer(beta, self.k))
        fac = (1j * self.k * dbeta) ** order
        return ph @ (coef * fac)

    def z(self, xi, order=0):
        return self._eval(self.zhat, xi, order)

    def n(self, xi, order=0):
        return self._eval(self.nhat, xi, order)


# ---------------------------------------------------------------------
# O-grid mapping Z(xi, eta) and its derivatives
# ---------------------------------------------------------------------
class OGrid:
    def __init__(self, nx, ny, rfar, d1, center=0.5 + 0.0j, r0=0.5):
        self.s = Surface(nx)
        self.nx, self.ny = nx, ny
        self.rfar, self.center, self.r0 = rfar, center, r0
        self.L = ny - 0.5                       # eta range: wall (0.5) -> ny
        # exponential stretching D(s) = R (e^{ks}-1)/(e^k-1), first cell d1
        target = d1
        lo, hi = 1e-6, 50.0
        for _ in range(200):
            kap = 0.5 * (lo + hi)
            dfirst = rfar * np.expm1(kap / self.L) / np.expm1(kap)
            if dfirst > target:
                lo = kap
            else:
                hi = kap
        self.kap = kap

    # radial distance law and its eta-derivatives
    def D(self, eta, order=0):
        s = (eta - 0.5) / self.L
        k, R = self.kap, self.rfar
        if order == 0:
            return R * np.expm1(k * s) / np.expm1(k)
        return R * (k / self.L) ** order * np.exp(k * s) / np.expm1(k)

    # blending between body-normal and circular families (smoothstep)
    def B(self, eta, order=0):
        s = np.clip((eta - 0.5) / self.L, 0.0, 1.0)
        a = 1.0 / self.L
        if order == 0:
            return s**3 * (10 - 15 * s + 6 * s**2)
        if order == 1:
            return a * 30 * s**2 * (1 - s) ** 2
        return a**2 * 60 * s * (1 - s) * (1 - 2 * s)

    def derivs(self, xi, eta):
        """Return Z, Z_xi, Z_eta, Z_xixi, Z_xieta, Z_etaeta on a (xi x eta) grid."""
        xi = np.asarray(xi, float)
        eta = np.asarray(eta, float)
        S = [self.s.z(xi, o)[:, None] for o in range(3)]
        N = [self.s.n(xi, o)[:, None] for o in range(3)]
        beta = 2.0 * np.pi * (xi - 1.0) / self.nx
        db = 2.0 * np.pi / self.nx
        E = [np.exp(-1j * beta)[:, None] * (-1j * db) ** o for o in range(3)]
        D = [self.D(eta, o)[None, :] for o in range(3)]
        Bl = [self.B(eta, o)[None, :] for o in range(3)]
        c, r0 = self.center, self.r0

        # A = body-fitted family, C = circular family
        A = S[0] + D[0] * N[0]
        A_x = S[1] + D[0] * N[1]
        A_e = D[1] * N[0]
        A_xx = S[2] + D[0] * N[2]
        A_xe = D[1] * N[1]
        A_ee = D[2] * N[0]

        C = c + (r0 + D[0]) * E[0]
        C_x = (r0 + D[0]) * E[1]
        C_e = D[1] * E[0]
        C_xx = (r0 + D[0]) * E[2]
        C_xe = D[1] * E[1]
        C_ee = D[2] * E[0]

        b, b1, b2 = Bl
        Z = (1 - b) * A + b * C
        Zx = (1 - b) * A_x + b * C_x
        Ze = (1 - b) * A_e + b * C_e + b1 * (C - A)
        Zxx = (1 - b) * A_xx + b * C_xx
        Zxe = (1 - b) * A_xe + b * C_xe + b1 * (C_x - A_x)
        Zee = (1 - b) * A_ee + b * C_ee + 2 * b1 * (C_e - A_e) + b2 * (C - A)
        return Z, Zx, Ze, Zxx, Zxe, Zee


def metrics_at(grid, xi, eta):
    Z, Zx, Ze, Zxx, Zxe, Zee = grid.derivs(xi, eta)
    xx, yx, xe, ye = Zx.real, Zx.imag, Ze.real, Ze.imag
    J = xx * ye - xe * yx
    g_11 = xx**2 + yx**2
    g_12 = xx * xe + yx * ye
    g_22 = xe**2 + ye**2
    g11 = g_22 / J**2
    g12 = -g_12 / J**2
    g22 = g_11 / J**2
    # contravariant base vectors a^1, a^2
    a1 = (ye - 1j * xe) / J
    a2 = (-yx + 1j * xx) / J

    def dot(a, b):
        return a.real * b.real + a.imag * b.imag

    gam = [dot(a1, Zxx), dot(a1, Zxe), dot(a1, Zee),
           dot(a2, Zxx), dot(a2, Zxe), dot(a2, Zee)]
    return dict(Z=Z, dydx=[xx, xe, yx, ye], J=J,
                gup=[g11, g12, g22], gdn=[g_11, g_12, g_22], gam=gam,
                a1=a1, a2=a2)


# ---------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nx", type=int, default=256, help="points around the airfoil (periodic)")
    ap.add_argument("--ny", type=int, default=96, help="points wall -> far field")
    ap.add_argument("--nz", type=int, default=16, help="spanwise points (periodic)")
    ap.add_argument("--lz", type=float, default=0.2, help="span / chord")
    ap.add_argument("--rfar", type=float, default=10.0, help="far-field radius / chord")
    ap.add_argument("--d1", type=float, default=2.0e-3, help="first wall-normal spacing / chord")
    ap.add_argument("--mach", type=float, default=0.4)
    ap.add_argument("--reynolds", type=float, default=5000.0,
                    help="Reynolds number based on U_inf and chord")
    ap.add_argument("--aoa", type=float, default=5.0, help="angle of attack (deg)")
    ap.add_argument("--px", type=int, default=4, help="MPI ranks in x (>= 3, see README)")
    ap.add_argument("--pz", type=int, default=1, help="MPI ranks in z (1 or >= 3)")
    ap.add_argument("--dt", type=float, default=2.0e-3, help="fixed time step (acoustic units)")
    ap.add_argument("--nsteps", type=int, default=50, help="number of time steps to run")
    ap.add_argument("--sponge", type=int, default=16, help="sponge points at the far field")
    ap.add_argument("--sgs", action="store_true", help="turn the SGS model on")
    ap.add_argument("-o", "--out", default="naca0012_case")
    args = ap.parse_args()

    nx, ny, nz = args.nx, args.ny, args.nz
    if nx % args.px or nz % args.pz:
        raise SystemExit("nx must be divisible by px and nz by pz")
    if args.px < 3 or args.pz == 2:
        # the periodic reduced systems of the legacy x/z ADI sweeps need >= 3 ranks
        raise SystemExit("use px >= 3 and pz = 1 or pz >= 3 (legacy periodic ADI limitation, see README)")
    os.makedirs(args.out, exist_ok=True)
    for d in ("2D", "output"):
        os.makedirs(os.path.join(args.out, d), exist_ok=True)

    gamma = 1.4
    grid = OGrid(nx, ny, args.rfar, args.d1)

    I = np.arange(1, nx + 1, dtype=float)
    Jn = np.arange(1, ny + 1, dtype=float)
    loc = {1: (I, Jn), 2: (I - 0.5, Jn), 3: (I, Jn - 0.5), 4: (I - 0.5, Jn - 0.5)}
    M = {l: metrics_at(grid, *loc[l]) for l in loc}

    for l in M:
        jmin = M[l]["J"].min()
        if jmin <= 0:
            raise SystemExit(f"negative Jacobian at location {l}: {jmin}")

    dz = args.lz / nz
    zw = dz * np.arange(nz)
    zr = zw + 0.5 * dz

    out = lambda f: os.path.join(args.out, f)

    # ---------------- stagrid.dat ----------------
    ff = FortranFile(out("stagrid.dat"))
    ff.record(i4(1))
    ff.record(i4(nx, ny, nz))
    xr, yr = M[1]["Z"].real, M[1]["Z"].imag
    xu = M[2]["Z"].real
    yv = M[3]["Z"].imag
    ff.record(np.stack([xu.T, xr.T], axis=-1).astype(">f8").ravel())
    ff.record(np.stack([yv.T, yr.T], axis=-1).astype(">f8").ravel())
    ff.record(ford(np.ones((nx, ny)), ">i4"))
    ff.record(np.stack([zw, zr], axis=-1).astype(">f8").ravel())
    ff.record(f8(1.0, 1.0, 1.0))                         # ds
    ff.record(i4(1, -200, -200, 0, 100))                 # tscheme, xbc(1:2), ybc(1:2)
    ff.close()

    # ---------------- flags.dat ----------------
    lab = np.full((nx, ny, 2), 10, dtype=int)            # x: periodic -> interior everywhere
    ylab = np.full(ny, 10)
    ylab[:3] = [1, 2, 3]
    ylab[-3:] = [-3, -2, -1]
    lab[:, :, 1] = ylab[None, :]
    ff = FortranFile(out("flags.dat"))
    ff.record(np.frombuffer(b"pn", dtype="S1"))         # grid_pnflags (x periodic, y not)
    ff.record(ford(lab, ">i4"))                          # grid labels
    ff.record(ford(lab, ">i4"))                          # flow labels
    ff.close()

    # ---------------- interp.dat ----------------
    ff = FortranFile(out("interp.dat"))
    ff.record(ford(np.zeros((nx, ny, 3)), ">i4"))
    ff.record(ford(np.zeros((nx, ny, 2))))
    ff.close()

    # ---------------- metrics.dat ----------------
    ff = FortranFile(out("metrics.dat"))
    ff.record(ford(np.stack(M[1]["dydx"], axis=-1)))
    ff.record(ford(np.stack([np.stack([M[l]["gup"][c] for l in (1, 2, 3, 4)], axis=-1)
                             for c in range(3)], axis=-1)))
    ff.record(f8(1.0 / dz**2))
    ff.record(ford(np.stack([np.stack([M[l]["gdn"][c] for l in (1, 2, 3, 4)], axis=-1)
                             for c in range(3)], axis=-1)))
    ff.record(f8(dz**2))
    ff.record(ford(np.stack([M[l]["J"] for l in (1, 2, 3, 4)], axis=-1)))
    ff.record(ford(np.stack([np.stack([M[l]["gam"][c] for l in (1, 2, 3, 4)], axis=-1)
                             for c in range(6)], axis=-1)))
    ff.close()

    # ---------------- steady_3D.dat (initial condition) ----------------
    Ma, aoa = args.mach, np.deg2rad(args.aoa)
    Uinf = Ma * np.exp(1j * aoa)
    pinf, rinf = 1.0 / gamma, 1.0
    Tinf = 1.0 / (gamma - 1.0)
    Twall = Tinf * (1.0 + 0.5 * (gamma - 1.0) * Ma**2)   # ~ adiabatic-wall temperature
    delta = 0.05                                          # wall damping thickness

    def U_at(l):
        eta = loc[l][1]
        dist = grid.D(eta)[None, :]
        return Uinf * np.tanh(dist / delta)

    def contra(l, which):
        a = M[l]["a1"] if which == 1 else M[l]["a2"]
        U = U_at(l)
        return a.real * U.real + a.imag * U.imag

    q = np.zeros((nx, ny, nz, 5))
    Ur = U_at(1)
    E = pinf / (gamma - 1.0) + 0.5 * rinf * np.abs(Ur) ** 2
    q[..., 0] = (M[1]["J"] * rinf)[:, :, None]
    q[..., 1] = (M[2]["J"] * rinf * contra(2, 1))[:, :, None]
    q[..., 2] = (M[3]["J"] * rinf * contra(3, 2))[:, :, None]
    q[..., 3] = 0.0
    q[..., 4] = (M[1]["J"] * E)[:, :, None]

    Re_acoustic = args.reynolds / Ma                      # solver prints Re*Ma
    ff = FortranFile(out("steady_3D.dat"))
    ff.record(i4(1))
    ff.record(i4(nx, ny, nz))
    ff.record(f8(Ma, args.aoa, Re_acoustic, 0.0, Twall))
    ff.record(ford(q))
    ff.close()

    # ---------------- parameters.inp ----------------
    T_end = args.nsteps * args.dt
    L = lambda b: "T" if b else "F"
    with open(out("parameters.inp"), "w") as f:
        f.write(f"""{args.px} {args.pz}            px, pz
-1             irst (<0: fresh start from steady_3D.dat)
{T_end:.10g}    sim_time_input
-1.0 {args.dt:.10g}    fact_CFL (<0: fixed dt), dt
{T_end:.10g}    fresultOut
{T_end:.10g}    fresult2DOut
{args.nsteps}             frestart (iterations)
{Ma}           Ma
{Re_acoustic:.10g}    Re (acoustic, Re_U/Ma)
0.72           Pr
0.4            mu_const (Sutherland constant S/T_ref)
{gamma}            gamma
0.45           filter_coeff
20             nFiltImp
F 0.0          useArtVis_mu, Cmu_art
F 0.0          useArtVis_b,  Cb_art
F 0.0          useArtCond,   Ck_art
{L(args.sgs)}              useSGSModel
F              usebodyforce
1.0 2          Asp, Nsp (sponge amplitude, power)
1              tfac
F              useSlurm
1.0e9          total_simulation_time (wall-clock s)
""")

    with open(out("spongedefs.inp"), "w") as f:
        f.write(f"0 0\n0 0\n0 1\n0 {args.sponge}\n")

    # summary
    dmin_x = np.abs(np.diff(M[1]["Z"][:, 0])).min()
    print(f"grid {nx} x {ny} x {nz} = {nx*ny*nz/1e6:.3f} M points, px={args.px} pz={args.pz}")
    print(f"first wall spacing {grid.D(1.0):.3e}, far field R = {args.rfar}, min surface spacing {dmin_x:.3e}")
    print(f"J range rho-node: {M[1]['J'].min():.3e} .. {M[1]['J'].max():.3e}")
    print(f"Ma={Ma}  Re_U={args.reynolds}  aoa={args.aoa} deg  Twall={Twall:.4f}  dt={args.dt}  steps={args.nsteps}")
    print(f"case written to {os.path.abspath(args.out)}")


if __name__ == "__main__":
    main()
