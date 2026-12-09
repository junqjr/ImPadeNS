#!/usr/bin/env python3
"""
Generate a two-block overset NACA0012 test case for ImPadeNS, following the
grid strategy of the turbine papers in the repository (Lui et al. 2022,
Hamada et al. 2024-2026):

  grid 1  body-fitted O-grid around the airfoil, resolves the boundary layer,
          implicit Beam-Warming time integration (tscheme = 1),
          periodic in xi1 (xbc = -200), wall at the v-node j = 1 (ybc(1) = 0),
          outer rows filled by interpolation from grid 2.
  grid 2  background Cartesian H-grid, third-order Runge-Kutta (tscheme = 0),
          supersonic-type inflow (xbc(1) = 200) and extrapolation outflow
          (xbc(2) = 400) with damping sponges, periodic in y (ybc = -200),
          i.e. a cascade with a large pitch. A hole is cut where the O-grid
          is, and a fringe of points around the hole is filled by
          interpolation from grid 1.
  Data exchange: 4th-order Hermite interpolation (interface.f90) of the
  physical variables at rho-nodes. This script writes the donor cells and
  the local coordinates (interp.dat) and checks that every donor cell is
  made of active (non-hole, non-receiver) points.
  As in the papers, the H-grid has half the spanwise points of the O-grid
  (interface.f90 supports Nz_H = Nz_O / 2) and both grids have the same
  number of points in xi2 (the solver assumes a common Ny).

Files written: stagrid.dat, flags.dat, interp.dat, metrics.dat,
steady_3D.dat, parameters.inp, spongedefs.inp (Fortran unformatted,
big-endian, 8-byte reals), plus overset_grid.png if matplotlib is present.

Usage: python3 make_naca0012_overset.py --help
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from make_naca0012_case import FortranFile, OGrid, metrics_at, ford, i4, f8  # noqa: E402



# ---------------------------------------------------------------------
# Background Cartesian grid: smooth analytic stretching
#   x = xc + Lx/(2 pi) (th - A sin th),  th in [-pi, pi]      (non periodic)
#   y =      Ly/(2 pi) (th - A sin th),  th in [-pi, pi)      (periodic)
# spacing is smallest at the airfoil and grows by (1+A)/(1-A) at the ends
# ---------------------------------------------------------------------
class Stretch1D:
    def __init__(self, n, length, center, A, periodic):
        self.n, self.L, self.c, self.A, self.periodic = n, length, center, A, periodic
        # rho-node i at index coordinate xi = i
        self.dth = 2 * np.pi / (n if periodic else (n - 1))

    def theta(self, xi):
        return -np.pi + (np.asarray(xi, float) - 1.0) * self.dth

    def x(self, xi, order=0):
        th = self.theta(xi)
        a = self.L / (2 * np.pi)
        if order == 0:
            return self.c + a * (th - self.A * np.sin(th))
        if order == 1:
            return a * (1 - self.A * np.cos(th)) * self.dth
        return a * self.A * np.sin(th) * self.dth**2

    def inverse(self, x):
        """index coordinate xi for physical x (Newton)"""
        x = np.asarray(x, float)
        a = self.L / (2 * np.pi)
        th = (x - self.c) / a
        for _ in range(50):
            f = self.c + a * (th - self.A * np.sin(th)) - x
            th -= f / (a * (1 - self.A * np.cos(th)))
        return 1.0 + (th + np.pi) / self.dth


def hgrid_metrics(sx, sy, xi, eta):
    X = sx.x(xi)[:, None] + 0 * eta[None, :]
    Y = sy.x(eta)[None, :] + 0 * xi[:, None]
    xx = sx.x(xi, 1)[:, None] + 0 * eta[None, :]
    ye = sy.x(eta, 1)[None, :] + 0 * xi[:, None]
    xxx = sx.x(xi, 2)[:, None] + 0 * eta[None, :]
    yee = sy.x(eta, 2)[None, :] + 0 * xi[:, None]
    z = np.zeros_like(X)
    J = xx * ye
    return dict(Z=X + 1j * Y, dydx=[xx, z, z, ye], J=J,
                gup=[1 / xx**2, z, 1 / ye**2], gdn=[xx**2, z, ye**2],
                gam=[xxx / xx, z, z, z, z, yee / ye],
                a1=(1 / xx) + 0j, a2=1j / ye)


# ---------------------------------------------------------------------
# Inverse of the O-grid mapping at arbitrary points (Newton)
# ---------------------------------------------------------------------
def ogrid_point_derivs(g, xi, eta):
    S = [g.s.z(xi, o) for o in range(2)]
    N = [g.s.n(xi, o) for o in range(2)]
    beta = 2 * np.pi * (xi - 1) / g.nx
    db = 2 * np.pi / g.nx
    E0 = np.exp(-1j * beta)
    E1 = E0 * (-1j * db)
    D0, D1 = g.D(eta), g.D(eta, 1)
    b, b1 = g.B(eta), g.B(eta, 1)
    A = S[0] + D0 * N[0]
    C = g.center + (g.r0 + D0) * E0
    Z = (1 - b) * A + b * C
    Zx = (1 - b) * (S[1] + D0 * N[1]) + b * (g.r0 + D0) * E1
    Ze = (1 - b) * D1 * N[0] + b * D1 * E0 + b1 * (C - A)
    return Z, Zx, Ze


def ogrid_inverse(g, P, Zgrid):
    """(xi, eta) of points P (complex array) in the O-grid; eta=nan if not found."""
    from scipy.spatial import cKDTree
    nx, ny = Zgrid.shape
    pts = np.c_[Zgrid.real.ravel(), Zgrid.imag.ravel()]
    _, idx = cKDTree(pts).query(np.c_[P.real, P.imag])
    xi = (idx // ny + 1).astype(float)
    eta = (idx % ny + 1).astype(float)
    for _ in range(30):
        Z, Zx, Ze = ogrid_point_derivs(g, xi, np.clip(eta, 0.5, None))
        r = Z - P
        det = Zx.real * Ze.imag - Ze.real * Zx.imag
        dxi = (Ze.imag * r.real - Ze.real * r.imag) / det
        deta = (-Zx.imag * r.real + Zx.real * r.imag) / det
        xi -= np.clip(dxi, -2, 2)
        eta -= np.clip(deta, -2, 2)
    Z, _, _ = ogrid_point_derivs(g, xi, np.clip(eta, 0.5, None))
    ok = np.abs(Z - P) < 1e-9
    xi = (xi - 1) % nx + 1
    eta[~ok] = np.nan
    return xi, eta


# ---------------------------------------------------------------------
# Labels of a line (1,2,3 ... -3,-2,-1 around holes/ends, 0 in holes)
# ---------------------------------------------------------------------
def line_labels(active, periodic):
    n = active.size
    lab = np.where(active, 10, 0)
    if periodic and active.all():
        return lab
    # active segments
    idx = np.arange(n)
    starts = [i for i in idx if active[i] and (not active[i - 1] if (periodic or i > 0) else True)]
    for s in starts:
        seg = [s]
        i = s
        while True:
            i2 = i + 1
            if i2 == n:
                if not periodic:
                    break
                i2 = 0
            if not active[i2] or i2 == s:
                break
            seg.append(i2)
            i = i2
        if len(seg) < 7:
            raise ValueError(f"active segment of {len(seg)} points is too short")
        for k, v in zip(seg[:3], (1, 2, 3)):
            lab[k] = v
        for k, v in zip(seg[-3:], (-3, -2, -1)):
            lab[k] = v
    return lab


# ---------------------------------------------------------------------
PRESETS = {
    "subsonic":   dict(mach=0.4, reynolds=5000.0, aoa=5.0, gamma=1.4, prandtl=0.72,
                       sutherland=0.4, twall=None, lad="off"),
    "supersonic": dict(mach=2.0, reynolds=10000.0, aoa=5.0, gamma=1.31, prandtl=0.747,
                       sutherland=0.07182, twall=0.75, lad="D2-0",
                       nxo=192, ny=64, nzo=16, nxh=160),
}


def main(argv=None, body=None, presets=None, doc=None, defaults=None):
    """Build the case.  Other bodies reuse this driver (see
    ../cylinder_overset/make_cylinder_overset.py):
      body(args, nxo, nyo) -> O-grid object with the OGrid interface,
      presets              -> {name: {option: value}} replacing PRESETS,
      defaults             -> parser defaults (e.g. preset, output directory)."""
    presets = PRESETS if presets is None else presets
    ap = argparse.ArgumentParser(description=doc or __doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--nxo", type=int, default=256, help="O-grid points around the airfoil")
    ap.add_argument("--ny", type=int, default=96,
                    help="points in xi2 for BOTH grids (O-grid wall-normal, H-grid y): "
                         "the solver assumes the same Ny for all blocks")
    ap.add_argument("--nzo", type=int, default=16, help="O-grid spanwise points")
    ap.add_argument("--ro", type=float, default=0.4, help="O-grid thickness at LE/TE (chords)")
    ap.add_argument("--d1", type=float, default=2.0e-3, help="first wall-normal spacing")
    ap.add_argument("--nxh", type=int, default=192, help="H-grid points in x")
    ap.add_argument("--lx", type=float, default=6.0, help="H-grid length (chords), centred on mid-chord")
    ap.add_argument("--pitch", type=float, default=3.0, help="H-grid periodic height (chords)")
    ap.add_argument("--stretch-x", type=float, default=0.5, help="H-grid x stretching A (0..0.9)")
    ap.add_argument("--stretch-y", type=float, default=0.6, help="H-grid y stretching A (0..0.9)")
    ap.add_argument("--lz", type=float, default=0.2, help="span (chords)")
    ap.add_argument("--fringe", type=int, default=3, help="H-grid fringe width (points) around the hole")
    ap.add_argument("--orecv", type=int, default=4, help="O-grid outer rows filled from the H-grid")
    ap.add_argument("--preset", choices=list(presets), default=list(presets)[0],
                    help="subsonic: Ma 0.4, Re 5000, gamma 1.4, no shock capturing; "
                         "supersonic: Ma 2, gamma 1.31, Pr 0.747, S_mu 0.07182, cooled wall "
                         "Tw/Tinf 0.75 (as in the turbine papers), LAD-D2-0 on, Re 10000, "
                         "coarser default grid. Explicit options below override the preset.")
    ap.add_argument("--mach", type=float)
    ap.add_argument("--reynolds", type=float, help="Re based on U_inf and chord")
    ap.add_argument("--aoa", type=float, help="angle of attack (deg)")
    ap.add_argument("--gamma", type=float)
    ap.add_argument("--prandtl", type=float)
    ap.add_argument("--sutherland", type=float, help="non-dimensional Sutherland constant (mu_const)")
    ap.add_argument("--twall", type=float,
                    help="isothermal wall temperature / T_inf (default: recovery-like for the "
                         "subsonic preset, 0.75 for the supersonic one)")
    ap.add_argument("--lad", choices=["off", "D2-0", "full"],
                    help="localized artificial diffusivity: off, D2-0 (artificial bulk viscosity "
                         "+ conductivity, no shear viscosity, as in the papers) or full "
                         "(also artificial shear viscosity)")
    ap.add_argument("--cmu", type=float, default=0.002, help="C_mu of the artificial shear viscosity")
    ap.add_argument("--cbeta", type=float, default=1.75, help="C_beta of the artificial bulk viscosity")
    ap.add_argument("--ckappa", type=float, default=0.01, help="C_kappa of the artificial conductivity")
    ap.add_argument("--px", type=int, default=4, help="MPI ranks in x (>= 3)")
    ap.add_argument("--pz", type=int, default=1, help="MPI ranks in z (1 or >= 3)")
    ap.add_argument("--dt", type=float, default=0.0, help="time step (0: automatic, see --cfl/--cflo)")
    ap.add_argument("--cfl", type=float, default=0.6, help="acoustic CFL on the explicit H-grid")
    ap.add_argument("--cflo", type=float, default=1.5,
                    help="acoustic CFL along xi1 on the implicit O-grid wall (empirical stability "
                         "limit of this case: ~1.5 runs, ~4 diverges at the trailing edge)")
    ap.add_argument("--nsteps", type=int, default=50)
    ap.add_argument("--sponge", type=int, default=16, help="sponge points at H-grid inflow/outflow")
    ap.add_argument("--sgs", action="store_true")
    ap.add_argument("--thermal-ic", action="store_true",
                    help="initial temperature blended from T_wall to T_inf across the same "
                         "near-wall layer as the velocity (constant pressure); avoids the "
                         "start-up jump with a hot wall")
    ap.add_argument("--no-plot", action="store_true")
    ap.add_argument("-o", "--out", default="naca0012_overset")
    if defaults:
        ap.set_defaults(**defaults)
    args = ap.parse_args(argv)
    # preset values apply to the options not given explicitly on the command line
    for k, v in presets[args.preset].items():
        if getattr(args, k) is None or getattr(args, k) == ap.get_default(k):
            setattr(args, k, v)

    nxo, nyo, nzo = args.nxo, args.ny, args.nzo
    nxh, nyh, nzh = args.nxh, args.ny, args.nzo // 2
    for n, name in ((nxo, "nxo"), (nxh, "nxh")):
        if n % args.px:
            raise SystemExit(f"{name} must be divisible by px")
    if nzh % args.pz or nzo % args.pz:
        raise SystemExit("nzo and nzo/2 must be divisible by pz")
    if (nzh // args.pz) < 5 and nzh > 1:
        # zder4coll (used by the LAD) exchanges 5 halo planes in z
        raise SystemExit("each rank needs at least 5 z-planes of the H-grid (nzo/2/pz >= 5)")
    if args.px < 3 or args.pz == 2:
        raise SystemExit("use px >= 3 and pz = 1 or pz >= 3 (legacy periodic ADI limitation)")
    os.makedirs(args.out, exist_ok=True)
    for d in ("2D", "output"):
        os.makedirs(os.path.join(args.out, d), exist_ok=True)
    out = lambda f: os.path.join(args.out, f)

    # ---------------- grids ----------------
    og = body(args, nxo, nyo) if body else OGrid(nxo, nyo, args.ro, args.d1)
    Io, Jo = np.arange(1, nxo + 1.0), np.arange(1, nyo + 1.0)
    locs_o = {1: (Io, Jo), 2: (Io - 0.5, Jo), 3: (Io, Jo - 0.5), 4: (Io - 0.5, Jo - 0.5)}
    MO = {l: metrics_at(og, *locs_o[l]) for l in locs_o}

    sx = Stretch1D(nxh, args.lx, 0.5, args.stretch_x, periodic=False)
    sy = Stretch1D(nyh, args.pitch, 0.0, args.stretch_y, periodic=True)
    Ih, Jh = np.arange(1, nxh + 1.0), np.arange(1, nyh + 1.0)
    locs_h = {1: (Ih, Jh), 2: (Ih - 0.5, Jh), 3: (Ih, Jh - 0.5), 4: (Ih - 0.5, Jh - 0.5)}
    MH = {l: hgrid_metrics(sx, sy, *locs_h[l]) for l in locs_h}

    for name, M in (("O", MO), ("H", MH)):
        for l in M:
            if M[l]["J"].min() <= 0:
                raise SystemExit(f"{name}-grid: non-positive Jacobian at location {l}")

    # ---------------- hole, fringe and donors ----------------
    Zh = MH[1]["Z"]
    Zo = MO[1]["Z"]
    near = np.abs(Zh - og.center) < og.r0 + args.ro + 0.1
    eta_h = np.full(Zh.shape, np.inf)
    xi_h = np.full(Zh.shape, np.nan)
    xi_n, eta_n = ogrid_inverse(og, Zh[near], Zo)
    xi_h[near], eta_h[near] = xi_n, eta_n
    # points inside the body or where the inverse failed in the near region -> hole
    eta_h[near & np.isnan(eta_h)] = -1.0

    jmax_donor = nyo - args.orecv          # last O row that is not a receiver
    fr = args.fringe

    def classify(eta_cut):
        hole = eta_h < eta_cut
        # fringe: non-hole points within `fr` index steps of a hole point
        grow = hole.copy()
        for _ in range(fr):
            g2 = grow.copy()
            g2[1:, :] |= grow[:-1, :]
            g2[:-1, :] |= grow[1:, :]
            g2 = g2 | np.roll(grow, 1, axis=1) | np.roll(grow, -1, axis=1)
            grow = g2
        fringe = grow & ~hole
        return hole, fringe

    # O-grid receivers (outer rows): donor cells in the H-grid
    don_o = np.zeros((nxo, nyo, 3), int)
    crd_o = np.zeros((nxo, nyo, 2))
    corners_o = []
    for j in range(nyo - args.orecv, nyo):
        P = Zo[:, j]
        xi = sx.inverse(P.real)
        eta = (sy.inverse(P.imag) - 1) % nyh + 1
        ip = np.floor(xi).astype(int)
        jp = np.floor(eta).astype(int)
        if ip.min() < 1 or ip.max() >= nxh:
            raise SystemExit("O-grid receiver outside the H-grid")
        don_o[:, j, 0] = 2
        don_o[:, j, 1] = ip
        don_o[:, j, 2] = jp
        crd_o[:, j, 0] = xi - ip - 0.5
        crd_o[:, j, 1] = eta - jp - 0.5
        for a_, b_ in ((ip, jp), (ip + 1, jp), (ip, jp % nyh + 1), (ip + 1, jp % nyh + 1)):
            corners_o.append((a_ - 1, b_ - 1))
    ci = np.concatenate([c[0] for c in corners_o])
    cj = np.concatenate([c[1] for c in corners_o])

    # largest hole such that (a) the H fringe has O donors made of active O rows
    # and (b) the O receivers have H donors that are neither hole nor fringe
    eta_cut = None
    for cut in np.arange(jmax_donor - 2.0, 1.0, -0.5):
        hole, fringe = classify(cut)
        if not fringe.any() or np.nanmax(eta_h[fringe]) >= jmax_donor - 1.0:
            continue
        if (hole[ci, cj] | fringe[ci, cj]).any():
            continue
        eta_cut = cut
        break
    if eta_cut is None:
        raise SystemExit("could not place the hole: make the O-grid thicker or the H-grid finer")

    active_h = ~hole

    # H-grid fringe receivers: donors in the O-grid
    don_h = np.zeros((nxh, nyh, 3), int)
    crd_h = np.zeros((nxh, nyh, 2))
    fi, fj = np.nonzero(fringe)
    xi = xi_h[fi, fj]
    eta = eta_h[fi, fj]
    ip = np.floor(xi).astype(int)
    jp = np.floor(eta).astype(int)
    if jp.min() < 1 or (jp + 1).max() > jmax_donor:
        raise SystemExit("H fringe point without a valid O donor cell")
    ip = (ip - 1) % nxo + 1
    don_h[fi, fj, 0] = 1
    don_h[fi, fj, 1] = ip
    don_h[fi, fj, 2] = jp
    crd_h[fi, fj, 0] = (xi - ip - 0.5 + nxo / 2) % nxo - nxo / 2
    crd_h[fi, fj, 1] = eta - jp - 0.5
    for c in (crd_o, crd_h):
        if np.abs(c).max() > 0.5 + 1e-9:
            raise SystemExit("interpolation coordinate outside [-0.5, 0.5]")

    # ---------------- labels ----------------
    lab_o = np.full((nxo, nyo, 2), 10, int)
    ylab = np.full(nyo, 10)
    ylab[:3] = [1, 2, 3]
    ylab[-3:] = [-3, -2, -1]
    lab_o[:, :, 1] = ylab[None, :]

    flab_h = np.zeros((nxh, nyh, 2), int)
    glab_h = np.zeros((nxh, nyh, 2), int)
    for j in range(nyh):
        flab_h[:, j, 0] = line_labels(active_h[:, j], periodic=False)
        glab_h[:, j, 0] = line_labels(np.ones(nxh, bool), periodic=False)
    for i in range(nxh):
        flab_h[i, :, 1] = line_labels(active_h[i, :], periodic=True)
        glab_h[i, :, 1] = line_labels(np.ones(nyh, bool), periodic=True)

    # ---------------- write grid, flags, interpolation, metrics ----------------
    dzo, dzh = args.lz / nzo, args.lz / nzh
    ff = FortranFile(out("stagrid.dat"))
    ff.record(i4(2))
    ff.record(i4(nxo, nyo, nzo, nxh, nyh, nzh))
    for M, nz, dz, bc in ((MO, nzo, dzo, (1, -200, -200, 0, 100)),
                          (MH, nzh, dzh, (0, 200, 400, -200, -200))):
        xr, yr = M[1]["Z"].real, M[1]["Z"].imag
        xu, yv = M[2]["Z"].real, M[3]["Z"].imag
        ff.record(np.stack([xu.T, xr.T], axis=-1).astype(">f8").ravel())
        ff.record(np.stack([yv.T, yr.T], axis=-1).astype(">f8").ravel())
        ff.record(ford(np.ones(xr.shape), ">i4"))
        zw = dz * np.arange(nz)
        ff.record(np.stack([zw, zw + 0.5 * dz], axis=-1).astype(">f8").ravel())
        ff.record(f8(1.0, 1.0, 1.0))
        ff.record(i4(*bc))
    ff.close()

    ff = FortranFile(out("flags.dat"))
    ff.record(np.frombuffer(b"pnnp", dtype="S1"))          # grid_pnflags: O (x per.), H (y per.)
    ff.record(ford(lab_o, ">i4")); ff.record(ford(lab_o, ">i4"))
    ff.record(ford(glab_h, ">i4")); ff.record(ford(flab_h, ">i4"))
    ff.close()

    ff = FortranFile(out("interp.dat"))
    for don, crd in ((don_o, crd_o), (don_h, crd_h)):
        ff.record(ford(don, ">i4"))
        ff.record(ford(crd))
    ff.close()

    ff = FortranFile(out("metrics.dat"))
    for M, dz in ((MO, dzo), (MH, dzh)):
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

    # ---------------- initial condition ----------------
    GAMMA = args.gamma
    Ma, aoa = args.mach, np.deg2rad(args.aoa)
    Uinf = Ma * np.exp(1j * aoa)
    pinf, rinf = 1.0 / GAMMA, 1.0
    Tinf = 1.0 / (GAMMA - 1.0)
    if args.twall is None:
        Twall = Tinf * (1.0 + 0.5 * (GAMMA - 1.0) * Ma**2)   # ~ recovery temperature
    else:
        Twall = Tinf * args.twall
    delta = 0.05

    def qfield(M, locs, nz, damp):
        def U(l):
            # a body may supply its own start-up velocity field (complex u + i v,
            # e.g. potential flow), otherwise the flow starts uniform
            if hasattr(og, "ic_velocity"):
                u0 = og.ic_velocity(M[l]["Z"], Uinf)
            else:
                u0 = Uinf + 0 * M[l]["J"]
            if damp:
                return u0 * np.tanh(og.D(locs[l][1])[None, :] / delta)
            return u0

        def contra(l, a):
            u = U(l)
            return a.real * u.real + a.imag * u.imag

        def rho(l):
            if damp and args.thermal_ic:
                w = np.tanh(og.D(locs[l][1])[None, :] / delta) + 0 * M[l]["J"]
                return rinf / (Twall / Tinf + (1.0 - Twall / Tinf) * w)
            return rinf + 0 * M[l]["J"]

        nxl, nyl = M[1]["J"].shape
        q = np.zeros((nxl, nyl, nz, 5))
        E = pinf / (GAMMA - 1.0) + 0.5 * rho(1) * np.abs(U(1)) ** 2
        q[..., 0] = (M[1]["J"] * rho(1))[:, :, None]
        q[..., 1] = (M[2]["J"] * rho(2) * contra(2, M[2]["a1"]))[:, :, None]
        q[..., 2] = (M[3]["J"] * rho(3) * contra(3, M[3]["a2"]))[:, :, None]
        q[..., 4] = (M[1]["J"] * E)[:, :, None]
        return q

    Re_ac = args.reynolds / Ma
    ff = FortranFile(out("steady_3D.dat"))
    ff.record(i4(2))
    ff.record(i4(nxo, nyo, nzo, nxh, nyh, nzh))
    for M, locs, nz, damp in ((MO, locs_o, nzo, True), (MH, locs_h, nzh, False)):
        ff.record(f8(Ma, args.aoa, Re_ac, 0.0, Twall))
        ff.record(ford(qfield(M, locs, nz, damp)))
    ff.close()

    # ---------------- parameters ----------------
    hmin = min(np.abs(np.diff(MH[1]["Z"][:, 0])).min(), np.abs(np.diff(MH[1]["Z"][0, :])).min())
    smin = np.abs(np.diff(np.append(Zo[:, 0], Zo[0, 0]))).min()      # O-grid spacing along the wall
    # In 3-D the spanwise spacing also limits the step: the explicit H-grid adds the
    # z acoustic CFL to the in-plane ones (dz < dx made a 3-D cylinder diverge in
    # 3-4 steps), and the implicit O-grid diverged with a z CFL near 1 (Degrez).
    if nzh > 1:
        hmin = min(hmin, dzh)
    if nzo > 1:
        smin = min(smin, dzo)
    dt = args.dt if args.dt > 0 else min(args.cfl * hmin, args.cflo * smin) / (1.0 + Ma)
    T_end = args.nsteps * dt
    L = lambda b: "T" if b else "F"
    with open(out("parameters.inp"), "w") as f:
        f.write(f"""{args.px} {args.pz}            px, pz
-1             irst (<0: fresh start from steady_3D.dat)
{T_end:.12g}    sim_time_input
-1.0 {dt:.12g}    fact_CFL (<0: fixed dt), dt
{T_end:.12g}    fresultOut
{T_end:.12g}    fresult2DOut
{args.nsteps}             frestart (iterations)
{Ma}           Ma
{Re_ac:.10g}    Re (acoustic, Re_U/Ma)
{args.prandtl}          Pr
{args.sutherland}         mu_const (non-dimensional Sutherland constant)
{GAMMA}           gamma
0.45           filter_coeff
20             nFiltImp
{L(args.lad == "full")} {args.cmu}          useArtVis_mu, Cmu_art
{L(args.lad != "off")} {args.cbeta}          useArtVis_b,  Cb_art
{L(args.lad != "off")} {args.ckappa}          useArtCond,   Ck_art
{L(args.sgs)}              useSGSModel
F              usebodyforce
1.0 2          Asp, Nsp (sponge amplitude, power)
1 1            tfac (O-grid, H-grid)
F              useSlurm
1.0e9          total_simulation_time (wall-clock s)
""")
    with open(out("spongedefs.inp"), "w") as f:
        f.write("0 0\n0 0\n0 0\n0 0\n")                                   # O-grid: none
        f.write(f"1 1\n{args.sponge} {args.sponge}\n0 0\n0 0\n")          # H-grid: inflow/outflow

    # ---------------- summary ----------------
    print(f"O-grid {nxo} x {nyo} x {nzo} (implicit), H-grid {nxh} x {nyh} x {nzh} (RK3)"
          f" = {(nxo*nyo*nzo + nxh*nyh*nzh)/1e6:.3f} M points, px={args.px} pz={args.pz}")
    print(f"H-grid: x in [{sx.x(1.0):.2f}, {sx.x(float(nxh)):.2f}], pitch {args.pitch}, "
          f"min spacing {hmin:.4f}; hole: O-grid eta < {eta_cut:.1f} "
          f"({hole.sum()} points), fringe {fringe.sum()} points")
    print(f"O-grid outer rows {nyo-args.orecv+1}..{nyo} interpolated from the H-grid; "
          f"first wall spacing {og.D(1.0):.2e}")
    print(f"{args.preset}: Ma={Ma} Re_U={args.reynolds} aoa={args.aoa} gamma={GAMMA} "
          f"Tw/Tinf={Twall/Tinf:.3f} LAD={args.lad} dt={dt:.4e} steps={args.nsteps}")
    print(f"case written to {os.path.abspath(args.out)}")

    if not args.no_plot:
        try:
            plot(out("overset_grid.png"), MO, MH, hole, fringe, nyo - args.orecv)
        except ImportError:
            pass


def plot(path, MO, MH, hole, fringe, jrec):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    Zo, Zh = MO[1]["Z"], MH[1]["Z"]
    Zo = np.vstack([Zo, Zo[:1]])
    fig, axs = plt.subplots(1, 2, figsize=(16, 7))
    for ax, (xl, yl, step) in zip(axs, (((-2.6, 3.6), (-2.1, 2.1), 2), ((-0.3, 1.3), (-0.55, 0.55), 1))):
        for j in range(0, Zh.shape[1], step):
            ax.plot(Zh[:, j].real, Zh[:, j].imag, color="0.6", lw=0.3)
        for i in range(0, Zh.shape[0], step):
            ax.plot(Zh[i, :].real, Zh[i, :].imag, color="0.6", lw=0.3)
        for j in range(0, Zo.shape[1], step):
            ax.plot(Zo[:, j].real, Zo[:, j].imag, "k", lw=0.3)
        for i in range(0, Zo.shape[0], step):
            ax.plot(Zo[i, :].real, Zo[i, :].imag, "k", lw=0.3)
        ax.plot(Zh[hole].real, Zh[hole].imag, ".", color="0.85", ms=1.5)
        ax.plot(Zh[fringe].real, Zh[fringe].imag, "r.", ms=2.5, label="H fringe (from O-grid)")
        ax.plot(Zo[:-1, jrec:].real.ravel(), Zo[:-1, jrec:].imag.ravel(), "b.", ms=1.5,
                label="O outer rows (from H-grid)")
        ax.set_xlim(xl); ax.set_ylim(yl); ax.set_aspect("equal")
    axs[1].legend(loc="upper right", fontsize=8)
    axs[0].set_title("Overset grids (every 2nd line): O-grid black, H-grid grey")
    axs[1].set_title("Overlap: hole (light grey), interpolation fringes (red / blue)")
    plt.savefig(path, dpi=110, bbox_inches="tight")


if __name__ == "__main__":
    main()
