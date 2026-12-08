#!/usr/bin/env python3
"""
Laminar oblique-shock / boundary-layer interaction of Degrez, Boccadoro &
Wendt (J. Fluid Mech. 177, 1987), as used in the High-Order CFD Workshop
(test case BL2):

  M_inf = 2.15, Re = rho U x_sh / mu = 1e5 (x_sh: distance from the plate
  leading edge to the inviscid shock impingement), incident shock angle
  30.8 deg, gamma 1.4, Pr 0.72, Sutherland's law (T_inf = 288.15 K),
  adiabatic plate.

Set-up for ImPadeNS (single block, implicit time integration):
  * lengths scaled by x_sh, so the shock impinges at x = 1
  * the domain starts at x0 (default 0.2) with the compressible similarity
    (Howarth-Dorodnitsyn) laminar boundary-layer profile, computed here, and
    the post-shock (Rankine-Hugoniot) state above the incident shock, as in
    the BL2 definition; it ends at x = 2 with the PNS outflow (xbc = 300)
  * wall at the v-node j = 1 (ybc(1) = 0), adiabatic (wallbc.inp);
    top boundary at y = ytop with a damping sponge towards the initial state
  * initial state: the similarity profile under the inviscid flow with the
    incident and regularly reflected shocks (smeared over ~3 cells); the
    outflow sponge (--sponge-out, --asp) damps towards it.  The sponge is
    needed: the PNS outflow alone is unstable where the boundary layer is
    subsonic (the wall velocity at the last point reverses within ~100 steps)
  * 2-D by default (nz = 1); x is split over px ranks (px >= 4). With --nz > 1
    the case is extruded in z (periodic span --lz), split over pz ranks
    (pz = 1 or >= 3); y is never split
  * LAD shock capturing on by default (--lad off to disable)

Requires the solver fix that filters x with the non-periodic filter in the
implicit step when x is not periodic (timestep.f90, imp_341); without it the
periodic x filter mixes the outflow state into the inflow points.

Files: stagrid.dat, flags.dat, interp.dat, metrics.dat, steady_3D.dat,
parameters.inp, spongedefs.inp, wallbc.inp, case.json. Post-processing:
degrez_postprocess.py.
"""
import argparse
import json
import os
import sys

import numpy as np
from scipy.integrate import solve_bvp, cumulative_trapezoid

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "naca0012"))
from make_naca0012_case import FortranFile, ford, i4, f8  # noqa: E402


# ---------------------------------------------------------------------
# Compressible laminar boundary layer (similarity solution)
# ---------------------------------------------------------------------
def similarity(M, gamma, Pr, S, adiabatic=True, Tw=1.0, etamax=12.0):
    """f(eta), f'(eta), g(eta)=T/Te, with Chapman-Rubesin C from Sutherland."""
    def mu(g):
        return g**1.5 * (1 + S) / (g + S)

    def rhs(eta, y):
        f, fp, tau, g, q = y
        g = np.maximum(g, 1e-3)
        C = mu(g) / g
        fpp = tau / C
        gp = Pr * q / C
        return np.vstack([fp, fpp, -f * fpp, gp, -f * gp - (gamma - 1) * M**2 * C * fpp**2])

    def bc(ya, yb):
        if adiabatic:
            return np.array([ya[0], ya[1], ya[4], yb[1] - 1, yb[3] - 1])
        return np.array([ya[0], ya[1], ya[3] - Tw, yb[1] - 1, yb[3] - 1])

    eta = np.linspace(0, etamax, 400)
    Taw = 1 + 0.85 * 0.5 * (gamma - 1) * M**2
    y0 = np.vstack([eta - np.tanh(eta), np.tanh(eta), 1 - np.tanh(eta)**2,
                    1 + (Taw - 1) * (1 - np.tanh(eta)**2), 0 * eta])
    sol = solve_bvp(rhs, bc, eta, y0, tol=1e-8, max_nodes=100000)
    if not sol.success:
        raise SystemExit("similarity solution did not converge: " + sol.message)
    eta = np.linspace(0, etamax, 4001)
    f, fp, tau, g, q = sol.sol(eta)
    G = cumulative_trapezoid(g, eta, initial=0.0)       # y = sqrt(2 nu_e x / u_e) * G
    return dict(eta=eta, f=f, fp=fp, g=g, G=G)


def bl_profile(sim, x, y, Re_unit):
    """u/ue, v/ue, T/Te at (x, y) arrays (x > 0), Re_unit = ue / nu_e."""
    Rex = Re_unit * x
    Y = y / np.sqrt(2 * x / Re_unit)                    # = G(eta)
    Yc = np.minimum(Y, sim["G"][-1])
    eta = np.interp(Yc, sim["G"], sim["eta"]) + np.maximum(Y - sim["G"][-1], 0)
    em = sim["eta"][-1]
    ec = np.minimum(eta, em)
    fp = np.interp(ec, sim["eta"], sim["fp"])
    g = np.interp(ec, sim["eta"], sim["g"])
    f = np.interp(ec, sim["eta"], sim["f"]) + (eta - ec)       # f' = 1, g = 1 outside
    G = np.interp(ec, sim["eta"], sim["G"]) + (eta - ec)
    v = (fp * G - g * f) / np.sqrt(2 * Rex)
    return fp, v, g


# ---------------------------------------------------------------------
# Oblique shocks (Rankine-Hugoniot)
# ---------------------------------------------------------------------
def oblique_shock(M, sigma, gamma):
    Mn = M * np.sin(sigma)
    p21 = 1 + 2 * gamma / (gamma + 1) * (Mn**2 - 1)
    r21 = (gamma + 1) * Mn**2 / ((gamma - 1) * Mn**2 + 2)
    theta = np.arctan(2 / np.tan(sigma) * (Mn**2 - 1) / (M**2 * (gamma + np.cos(2 * sigma)) + 2))
    return p21, r21, theta


def shock_angle(M, theta, gamma):
    """Weak oblique-shock angle for a flow deflection theta (theta-beta-M relation)."""
    def defl(b):
        return np.arctan(2 / np.tan(b) * (M**2 * np.sin(b)**2 - 1)
                         / (M**2 * (gamma + np.cos(2 * b)) + 2))
    lo, hi = np.arcsin(1 / M) + 1e-12, np.arcsin(1 / M) + 1e-12
    bmax = lo
    for b in np.linspace(lo, np.pi / 2, 20001):     # angle of maximum deflection
        if defl(b) > defl(bmax):
            bmax = b
    if theta > defl(bmax):
        raise SystemExit("reflected shock detached (Mach reflection): reduce the shock angle")
    hi = bmax
    for _ in range(200):
        b = 0.5 * (lo + hi)
        lo, hi = (b, hi) if defl(b) < theta else (lo, b)
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------
# Analytic 1-D stretchings and their index derivatives
# ---------------------------------------------------------------------
class Cluster1D:
    """x = c + L/(2 pi) (th - A sin th), th in [-pi, pi]: finest at x = c."""
    def __init__(self, n, x0, x1, c, A):
        self.n, self.A = n, A
        self.L = 2 * max(c - x0, x1 - c)
        self.c = c
        a = self.L / (2 * np.pi)
        inv = lambda x: self._th(x, a)
        self.th0, self.th1 = inv(x0), inv(x1)
        self.dth = (self.th1 - self.th0) / (n - 1)

    def _th(self, x, a):
        th = (x - self.c) / a
        for _ in range(60):
            th -= (self.c + a * (th - self.A * np.sin(th)) - x) / (a * (1 - self.A * np.cos(th)))
        return th

    def x(self, xi, order=0):
        th = self.th0 + (np.asarray(xi, float) - 1) * self.dth
        a = self.L / (2 * np.pi)
        if order == 0:
            return self.c + a * (th - self.A * np.sin(th))
        if order == 1:
            return a * (1 - self.A * np.cos(th)) * self.dth
        return a * self.A * np.sin(th) * self.dth**2


class Wall1D:
    """y = H (exp(k s) - 1)/(exp(k) - 1), s = (eta - 1/2)/(n - 1/2): wall at eta = 1/2."""
    def __init__(self, n, H, d1):
        self.n, self.H, self.Ls = n, H, n - 0.5
        lo, hi = 1e-6, 60.0
        for _ in range(200):
            k = 0.5 * (lo + hi)
            if H * np.expm1(k / self.Ls) / np.expm1(k) > d1:
                lo = k
            else:
                hi = k
        self.k = k

    def x(self, eta, order=0):
        s = (np.asarray(eta, float) - 0.5) / self.Ls
        if order == 0:
            return self.H * np.expm1(self.k * s) / np.expm1(self.k)
        return self.H * (self.k / self.Ls)**order * np.exp(self.k * s) / np.expm1(self.k)


def cart_metrics(sx, sy, xi, eta):
    one = np.ones((xi.size, eta.size))
    xx = sx.x(xi, 1)[:, None] * one
    ye = sy.x(eta, 1)[None, :] * one
    z = 0 * one
    return dict(X=sx.x(xi)[:, None] * one, Y=sy.x(eta)[None, :] * one,
                dydx=[xx, z, z, ye], J=xx * ye,
                gup=[1 / xx**2, z, 1 / ye**2], gdn=[xx**2, z, ye**2],
                gam=[sx.x(xi, 2)[:, None] / xx, z, z, z, z, sy.x(eta, 2)[None, :] / ye])


def labels(n):
    lab = np.full(n, 10)
    lab[:3] = [1, 2, 3]
    lab[-3:] = [-3, -2, -1]
    return lab


# ---------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nx", type=int, default=320)
    ap.add_argument("--ny", type=int, default=128)
    ap.add_argument("--x0", type=float, default=0.2, help="inflow abscissa (x_sh units)")
    ap.add_argument("--x1", type=float, default=2.0, help="outflow abscissa")
    ap.add_argument("--ytop", type=float, default=0.8, help="domain height")
    ap.add_argument("--d1", type=float, default=2.0e-4, help="first wall spacing")
    ap.add_argument("--xcluster", type=float, default=1.0, help="abscissa of finest x spacing")
    ap.add_argument("--stretch", type=float, default=0.4, help="x stretching A (0..0.9)")
    ap.add_argument("--nz", type=int, default=1, help="spanwise points (1: 2-D)")
    ap.add_argument("--lz", type=float, default=0.05, help="span when nz > 1")
    ap.add_argument("--mach", type=float, default=2.15)
    ap.add_argument("--reynolds", type=float, default=1.0e5, help="Re based on x_sh")
    ap.add_argument("--sigma", type=float, default=30.8, help="incident shock angle (deg)")
    ap.add_argument("--no-shock", action="store_true",
                    help="flat-plate boundary layer only (no incident shock)")
    ap.add_argument("--tinf", type=float, default=288.15, help="free-stream temperature (K)")
    ap.add_argument("--wall", choices=["adiabatic", "isothermal"], default="adiabatic")
    ap.add_argument("--twall", type=float, default=0.0,
                    help="Tw/Tinf for --wall isothermal (0: adiabatic-wall temperature)")
    ap.add_argument("--lad", choices=["off", "D2-0"], default="D2-0")
    ap.add_argument("--px", type=int, default=4,
                    help="ranks in x (>= 4: the non-periodic implicit x-ADI reduced system "
                         "needs it, see README)")
    ap.add_argument("--pz", type=int, default=1,
                    help="ranks in z (needs --nz > 1; 1 or >= 3: the periodic implicit z "
                         "solver does not support pz = 2)")
    ap.add_argument("--cfl", type=float, default=0.5,
                    help="(u+c) CFL on the finest x (and z, in 3-D) spacing (0.5 tested; 1.0 diverged)")
    ap.add_argument("--time", type=float, default=6.0,
                    help="simulated time in units of x_sh / U_inf (steady state: ~5)")
    ap.add_argument("--nout", type=int, default=6, help="number of restart files written")
    ap.add_argument("--steps", type=int, default=0,
                    help="run exactly this many time steps at the --cfl time step (overrides "
                         "--time; for benchmarks: weak/strong scaling)")
    ap.add_argument("--sponge", type=int, default=12, help="sponge points below the top boundary")
    ap.add_argument("--sponge-out", type=int, default=16,
                    help="sponge points before the outflow (0: none); damps towards the "
                         "initial state, which includes the inviscid reflected shock")
    ap.add_argument("--asp", type=float, default=200.0,
                    help="outflow sponge strength (1/acoustic time at the last point)")
    ap.add_argument("-o", "--out", default="degrez_case")
    args = ap.parse_args()

    nx, ny = args.nx, args.ny
    if nx % args.px:
        raise SystemExit("nx must be divisible by px")
    if args.px < 4 or nx // args.px < 8:
        raise SystemExit("use px >= 4 with at least 8 points per rank")
    if args.pz != 1:
        if args.nz == 1:
            raise SystemExit("pz > 1 needs a 3-D grid (--nz > 1)")
        if args.pz == 2 or args.pz < 1:
            raise SystemExit("use pz = 1 or pz >= 3 (pz = 2 breaks the periodic implicit z solver)")
        if args.nz % args.pz or args.nz // args.pz < 8:
            raise SystemExit("nz must be divisible by pz with at least 8 points per rank")
    os.makedirs(args.out, exist_ok=True)
    for d in ("2D", "output"):
        os.makedirs(os.path.join(args.out, d), exist_ok=True)
    out = lambda f: os.path.join(args.out, f)

    gamma, Pr = 1.4, 0.72
    M = args.mach
    S = 110.4 / args.tinf
    sigma = np.deg2rad(args.sigma)
    Re_unit = args.reynolds                     # U x_sh / nu with x_sh = 1

    # ---------------- grid and metrics ----------------
    sx = Cluster1D(nx, args.x0, args.x1, args.xcluster, args.stretch)
    sy = Wall1D(ny, args.ytop, args.d1)
    I, J = np.arange(1, nx + 1.0), np.arange(1, ny + 1.0)
    loc = {1: (I, J), 2: (I - 0.5, J), 3: (I, J - 0.5), 4: (I - 0.5, J - 0.5)}
    Mt = {l: cart_metrics(sx, sy, *loc[l]) for l in loc}
    if abs(sx.x(1.0) - args.x0) > 1e-9 or abs(sx.x(float(nx)) - args.x1) > 1e-9:
        raise SystemExit("x mapping error")

    # ---------------- flow states ----------------
    sim = similarity(M, gamma, Pr, S, adiabatic=(args.wall == "adiabatic"),
                     Tw=args.twall if args.twall > 0 else 1.0)
    Taw = sim["g"][0]
    p21, r21, theta = oblique_shock(M, sigma, gamma)
    pinf, rinf, Tinf = 1.0 / gamma, 1.0, 1.0 / (gamma - 1)
    U1 = M
    # post-shock: tangential velocity kept, normal velocity / r21, flow turned towards the wall
    Vt = U1 * np.cos(sigma)
    Vn = U1 * np.sin(sigma) / r21
    V2 = np.hypot(Vt, Vn)
    u2, v2 = V2 * np.cos(theta), -V2 * np.sin(theta)
    p2, r2 = pinf * p21, rinf * r21

    ysh = lambda x: (1.0 - x) * np.tan(sigma)         # inviscid incident shock line

    # inviscid regular reflection at x = 1: region 3 behind the reflected shock,
    # flow parallel to the wall again
    a2 = np.sqrt(gamma * p2 / r2)
    M2 = V2 / a2
    beta_r = shock_angle(M2, theta, gamma)
    p32, r32, _ = oblique_shock(M2, beta_r, gamma)
    p3, r3 = p2 * p32, r2 * r32
    Vn2 = V2 * np.sin(beta_r)
    V3 = np.hypot(V2 * np.cos(beta_r), Vn2 / r32)
    u3 = V3
    phi = beta_r - theta                               # reflected shock angle to the wall
    yref = lambda x: (x - 1.0) * np.tan(phi)

    def state(l):
        X, Y = Mt[l]["X"], Mt[l]["Y"]
        fp, vbl, g = bl_profile(sim, X, Y, Re_unit)
        # inviscid outer state: free stream below/upstream of the incident shock,
        # post-shock state above it (smeared over ~3 cells: a sharp initial jump
        # makes the first implicit steps and the LAD sensors needlessly stiff)
        w = 3.0 * dxmin
        a = 0.5 * (1 + np.tanh((Y - ysh(X)) * np.cos(sigma) / w))
        if args.no_shock:
            a = 0 * a
        b = 0.5 * (1 + np.tanh((yref(X) - Y) * np.cos(phi) / w))
        if args.no_shock:
            b = 0 * b
        ro = rinf + a * (r2 - rinf)
        uo = U1 + a * (u2 - U1)
        vo = a * v2
        po = pinf + a * (p2 - pinf)
        ro, uo, vo, po = ro + b * (r3 - ro), uo + b * (u3 - uo), vo - b * vo, po + b * (p3 - po)
        # the similarity boundary layer is applied under the outer state everywhere,
        # so the wall stays no-slip/adiabatic-like downstream of the impingement too
        rho = ro / g
        u = uo * fp
        v = vo * fp + U1 * vbl
        return rho, u, v, po

    nz = args.nz
    dxmin = np.diff(sx.x(I)).min()
    q = np.zeros((nx, ny, nz, 5))
    rho1, u1_, v1_, p1_ = state(1)
    rho2, u2_, _, _ = state(2)
    rho3, _, v3_, _ = state(3)
    q[..., 0] = (Mt[1]["J"] * rho1)[:, :, None]
    q[..., 1] = (Mt[2]["J"] * rho2 * u2_ / Mt[2]["dydx"][0])[:, :, None]   # contravariant u^1 = u / x_xi
    q[..., 2] = (Mt[3]["J"] * rho3 * v3_ / Mt[3]["dydx"][3])[:, :, None]   # u^2 = v / y_eta
    q[..., 4] = (Mt[1]["J"] * (p1_ / (gamma - 1) + 0.5 * rho1 * (u1_**2 + v1_**2)))[:, :, None]

    # ---------------- files ----------------
    ff = FortranFile(out("stagrid.dat"))
    ff.record(i4(1))
    ff.record(i4(nx, ny, nz))
    ff.record(np.stack([Mt[2]["X"].T, Mt[1]["X"].T], axis=-1).astype(">f8").ravel())
    ff.record(np.stack([Mt[3]["Y"].T, Mt[1]["Y"].T], axis=-1).astype(">f8").ravel())
    ff.record(ford(np.ones((nx, ny)), ">i4"))
    dz = args.lz / nz
    zw = dz * np.arange(nz)
    ff.record(np.stack([zw, zw + 0.5 * dz], axis=-1).astype(">f8").ravel())   # zgw, zgr
    ff.record(f8(1.0, 1.0, 1.0))
    ff.record(i4(1, 200, 300, 0, 100))                              # implicit; inflow, PNS outflow; wall, top
    ff.close()

    lab = np.zeros((nx, ny, 2), int)
    lab[:, :, 0] = labels(nx)[:, None]
    lab[:, :, 1] = labels(ny)[None, :]
    ff = FortranFile(out("flags.dat"))
    ff.record(np.frombuffer(b"nn", dtype="S1"))
    ff.record(ford(lab, ">i4")); ff.record(ford(lab, ">i4"))
    ff.close()

    ff = FortranFile(out("interp.dat"))
    ff.record(ford(np.zeros((nx, ny, 3)), ">i4")); ff.record(ford(np.zeros((nx, ny, 2))))
    ff.close()

    ff = FortranFile(out("metrics.dat"))
    ff.record(ford(np.stack(Mt[1]["dydx"], axis=-1)))
    ff.record(ford(np.stack([np.stack([Mt[l]["gup"][c] for l in (1, 2, 3, 4)], axis=-1) for c in range(3)], axis=-1)))
    ff.record(f8(1.0 / dz**2 if nz > 1 else 1.0))
    ff.record(ford(np.stack([np.stack([Mt[l]["gdn"][c] for l in (1, 2, 3, 4)], axis=-1) for c in range(3)], axis=-1)))
    ff.record(f8(dz**2 if nz > 1 else 1.0))
    ff.record(ford(np.stack([Mt[l]["J"] for l in (1, 2, 3, 4)], axis=-1)))
    ff.record(ford(np.stack([np.stack([Mt[l]["gam"][c] for l in (1, 2, 3, 4)], axis=-1) for c in range(6)], axis=-1)))
    ff.close()

    Twall = Tinf * (Taw if args.wall == "adiabatic" or args.twall <= 0 else args.twall)
    Re_ac = args.reynolds / M
    ff = FortranFile(out("steady_3D.dat"))
    ff.record(i4(1)); ff.record(i4(nx, ny, nz))
    ff.record(f8(M, 0.0, Re_ac, 0.0, Twall))
    ff.record(ford(q))
    ff.close()

    with open(out("wallbc.inp"), "w") as f:
        f.write(args.wall + "\n")

    # the CFL also covers the spanwise spacing in 3-D (z acoustic CFL ~1
    # makes the extruded case diverge within a few implicit steps)
    hmin = min(dxmin, args.lz / nz) if nz > 1 else dxmin
    dt = args.cfl * hmin / (M + 1.0)
    if args.steps > 0:                         # fixed step count (benchmarks)
        nsteps = args.steps
        T_end = nsteps * dt
        args.time = T_end * M
    else:
        T_end = args.time / M                  # x_sh / U_inf in acoustic units
        nsteps = int(np.ceil(T_end / dt))
        dt = T_end / nsteps
    fr = max(1, nsteps // args.nout)
    L = lambda b: "T" if b else "F"
    with open(out("case.json"), "w") as f:              # read by degrez_postprocess.py
        json.dump(dict(mach=M, reynolds=args.reynolds, gamma=gamma, Pr=Pr, S=S,
                       sigma_deg=args.sigma, wall=args.wall, x_shock=1.0,
                       p2=float(p2 / pinf), p3=float(p3 / pinf), dt=dt, nsteps=nsteps,
                       nx=nx, ny=ny, nz=nz, px=args.px, pz=args.pz), f, indent=1)
    with open(out("parameters.inp"), "w") as f:
        f.write(f"""{args.px} {args.pz}            px, pz
-1             irst (<0: fresh start from steady_3D.dat)
{T_end:.12g}    sim_time_input
-1.0 {dt:.12g}    fact_CFL (<0: fixed dt), dt
{T_end:.12g}    fresultOut
{T_end:.12g}    fresult2DOut
{fr}             frestart (iterations)
{M}           Ma
{Re_ac:.10g}    Re (acoustic, Re/Ma)
{Pr}           Pr
{S:.6g}       mu_const (Sutherland constant S/T_inf)
{gamma}            gamma
0.45           filter_coeff
20             nFiltImp
F 0.002        useArtVis_mu, Cmu_art
{L(args.lad != "off")} 1.75         useArtVis_b,  Cb_art
{L(args.lad != "off")} 0.01         useArtCond,   Ck_art
F              useSGSModel
F              usebodyforce
{args.asp} 2         Asp, Nsp (outflow i-sponge amplitude, power)
1              tfac
F              useSlurm
1.0e9          total_simulation_time (wall-clock s)
""")
    with open(out("spongedefs.inp"), "w") as f:
        f.write(f"0 {int(args.sponge_out > 0)}\n0 {max(args.sponge_out, 1)}\n"
                f"0 1\n0 {args.sponge}\n")

    print(f"Degrez SBLI: {nx} x {ny} x {nz}, x in [{args.x0}, {args.x1}], ytop {args.ytop}, px={args.px}, pz={args.pz} ({args.px * args.pz} MPI ranks)")
    print(f"M={M} Re_xsh={args.reynolds:g} sigma={args.sigma} deg: p2/p1={p21:.4f}, "
          f"flow deflection {np.rad2deg(theta):.3f} deg, reflected shock {np.rad2deg(phi):.2f} deg "
          f"(p3/p1={p3/pinf:.4f}); {args.wall} wall, Tw/Tinf={Twall/Tinf:.4f}")
    print(f"min dx {dxmin:.2e}, first dy {sy.x(1.0):.2e}; dt={dt:.4e}, {nsteps} steps "
          f"(t = {args.time} x_sh/U), restart every {fr} steps; LAD {args.lad}")
    print(f"case written to {os.path.abspath(args.out)}")


if __name__ == "__main__":
    main()
