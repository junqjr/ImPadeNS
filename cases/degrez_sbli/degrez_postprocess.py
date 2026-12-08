#!/usr/bin/env python3
"""
Post-processing of the Degrez et al. (1987) shock/boundary-layer interaction
case written by make_degrez_case.py.

Reads the grid (stagrid.dat, metrics.dat), the case summary (case.json) and a
solution file -- a restart file (rstfile.xxx) or the initial condition
(steady_3D.dat) -- and produces, at the wall:

  * p_w / p_inf     (from the first rho-node above the wall, y = dy/2)
  * C_f             (2 mu_w du/dy|_w / (Re M), u fitted through 0 at the wall)
  * separation / reattachment points (zero crossings of C_f)

It writes wall.csv and degrez_wall.png (wall pressure and C_f, with the inviscid
pressure levels and the reference separation/reattachment points), plus
degrez_field.png (pressure and streamwise-velocity fields).

Reference: Degrez, Boccadoro & Wendt (1987), J. Fluid Mech. 177, 247-263
(experiment: wall pressure, LDV profiles; Beam-Warming Navier-Stokes
solution: wall pressure, C_f, separation/reattachment).  The overall pressure
ratio is 1.55.  The paper gives these results as figures only, so the
separation/reattachment points marked on the plot (x_S ~ 0.78, x_R ~ 1.29,
X_SEP_REF / X_REA_REF below) are approximate values read from published plots
and should be replaced by your own digitisation; pass digitised wall-pressure
data with --exp.  Note that HiOCFD BL2 defines C_f = tau_w/(rho V^2), half the
value printed here.

Usage:
  python3 degrez_postprocess.py CASE_DIR [--sol rstfile.000] [--exp exp.csv]
  python3 degrez_postprocess.py CASE_DIR --residual rstA rstB   # steady-state check
"""
import argparse
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "naca0012"))
from compare_restart import records, flow_fields  # noqa: E402

X_SEP_REF, X_REA_REF = 0.78, 1.29


def read_case(d):
    with open(os.path.join(d, "case.json")) as f:
        c = json.load(f)
    r = records(os.path.join(d, "stagrid.dat"))
    nx, ny, nz = (int(v) for v in np.frombuffer(r[1], ">i4"))
    xs = np.frombuffer(r[2], ">f8").reshape((ny, nx, 2))      # [..., 0] u-node, [..., 1] rho-node
    ys = np.frombuffer(r[3], ">f8").reshape((ny, nx, 2))      # [..., 0] v-node, [..., 1] rho-node
    m = records(os.path.join(d, "metrics.dat"))
    dydx = np.frombuffer(m[0], ">f8").reshape((nx, ny, 4), order="F")
    jac = np.frombuffer(m[5], ">f8").reshape((nx, ny, 4), order="F")
    return c, dict(nx=nx, ny=ny, x=xs[0, :, 1], xu=xs[0, :, 0], y=ys[:, 0, 1], yv=ys[:, 0, 0],
                   dydx=dydx, J=jac)


def read_solution(path, g):
    if os.path.basename(path).startswith("steady_3D"):
        r = records(path)
        return np.frombuffer(r[-1], ">f8").reshape((g["nx"], g["ny"], -1, 5), order="F")
    return flow_fields(path)[0]


def primitives(q, c, g):
    """Span-averaged rho, u, v, p at the rho nodes (nondimensional, p_inf = 1/gamma)."""
    gam = c["gamma"]
    q = q.mean(axis=2)
    J, dydx = g["J"], g["dydx"]
    rho = q[..., 0] / J[..., 0]
    # x_xi at u-nodes = x_xi at rho nodes for this Cartesian grid up to O(dx^2);
    # use the exact stored rho-node value shifted half a cell
    xxi_u = np.empty_like(dydx[..., 0])
    xxi_u[1:] = 0.5 * (dydx[1:, :, 0] + dydx[:-1, :, 0])
    xxi_u[0] = dydx[0, :, 0]
    mu_ = q[..., 1] * xxi_u / J[..., 1]                       # rho*u at u-nodes (i - 1/2)
    mu_r = np.empty_like(mu_)
    mu_r[:-1] = 0.5 * (mu_[:-1] + mu_[1:])
    mu_r[-1] = 1.5 * mu_[-1] - 0.5 * mu_[-2]
    yeta_v = np.empty_like(dydx[..., 3])
    yeta_v[:, 1:] = 0.5 * (dydx[:, 1:, 3] + dydx[:, :-1, 3])
    yeta_v[:, 0] = dydx[:, 0, 3]
    mv_ = q[..., 2] * yeta_v / J[..., 2]                      # rho*v at v-nodes (j - 1/2)
    mv_r = np.empty_like(mv_)
    mv_r[:, :-1] = 0.5 * (mv_[:, :-1] + mv_[:, 1:])
    mv_r[:, -1] = mv_[:, -1]
    u, v = mu_r / rho, mv_r / rho
    p = (gam - 1) * (q[..., 4] / J[..., 0] - 0.5 * rho * (u**2 + v**2))
    return rho, u, v, p


def wall_quantities(q, c, g):
    gam, M, Re, S = c["gamma"], c["mach"], c["reynolds"], c["S"]
    rho, u, v, p = primitives(q, c, g)
    y1, y2 = g["y"][0], g["y"][1]
    # u(y) = a y + b y^2 through u(0) = 0
    dudy = (u[:, 0] * y2**2 - u[:, 1] * y1**2) / (y1 * y2 * (y2 - y1))
    Tr = gam * p / rho                                         # T / T_inf
    # wall temperature: quadratic extrapolation of the first two rho nodes
    # with zero slope (adiabatic) is close enough for mu_w
    Tw = (y2**2 * Tr[:, 0] - y1**2 * Tr[:, 1]) / (y2**2 - y1**2)
    mu_w = Tw**1.5 * (1 + S) / (Tw + S)
    cf = 2 * mu_w * dudy / (Re * M)
    pw = gam * p[:, 0]
    return dict(x=g["x"], pw=pw, cf=cf, Tw=Tw, rho=rho, u=u, v=v, p=p)


def crossings(x, f, lo=0.3, hi=1.85):
    out = []
    for i in range(len(x) - 1):
        if lo < x[i] < hi and f[i] * f[i + 1] < 0:
            out.append(x[i] - f[i] * (x[i + 1] - x[i]) / (f[i + 1] - f[i]))
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case")
    ap.add_argument("--sol", default=None, help="solution file (default: newest rstfile.*)")
    ap.add_argument("--exp", default=None, help="CSV x,p/p_inf of digitised experimental data")
    ap.add_argument("--residual", nargs=2, metavar=("A", "B"),
                    help="report max |dq|/|q| between two restart files and exit")
    ap.add_argument("--no-plot", action="store_true")
    a = ap.parse_args()

    c, g = read_case(a.case)
    if a.residual:
        qa, qb = (read_solution(os.path.join(a.case, f), g) for f in a.residual)
        for l, n in enumerate(["rho", "rho.u", "rho.v", "rho.w", "E"]):
            if l == 3 and np.abs(qa[..., 3]).max() == 0:
                continue
            print(f"{n:6s} max|dq|/max|q| = {np.abs(qa[..., l] - qb[..., l]).max() / np.abs(qa[..., l]).max():.3e}")
        return

    sol = a.sol
    if sol is None:
        rst = sorted(f for f in os.listdir(a.case) if f.startswith("rstfile."))
        sol = rst[-1] if rst else "steady_3D.dat"
    q = read_solution(os.path.join(a.case, sol), g)
    w = wall_quantities(q, c, g)

    sep = crossings(w["x"], w["cf"])
    print(f"solution: {sol}")
    print(f"min C_f = {w['cf'].min():.4e} at x = {w['x'][np.argmin(w['cf'])]:.4f}")
    if sep:
        print("C_f zero crossings: " + ", ".join(f"{s:.4f}" for s in sep))
        if len(sep) >= 2:
            print(f"separation x_S = {sep[0]:.4f} (approx. ref {X_SEP_REF}), "
                  f"reattachment x_R = {sep[-1]:.4f} (approx. ref {X_REA_REF}), "
                  f"bubble length {sep[-1] - sep[0]:.4f} (approx. ref {X_REA_REF - X_SEP_REF:.2f})")
    else:
        print("no separation (C_f > 0 everywhere in 0.3 < x < 1.85)")
    i = np.searchsorted(w["x"], 1.7)
    print(f"p_w/p_inf at x = 1.7: {w['pw'][i]:.4f}   (inviscid p3/p1 = {c['p3']:.4f})")
    T, rho = w["p"] * c["gamma"] / w["rho"], w["rho"]
    print(f"min rho = {rho.min():.4f}, min T/T_inf = {T.min():.4f}, max T/T_inf = {T.max():.4f}")

    with open(os.path.join(a.case, "wall.csv"), "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["x", "p_w/p_inf", "Cf", "T_w/T_inf"])
        for row in zip(w["x"], w["pw"], w["cf"], w["Tw"]):
            wr.writerow([f"{v:.8e}" for v in row])

    if a.no_plot:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(2, 1, figsize=(7, 6.5), sharex=True)
    ax[0].plot(w["x"], w["pw"], "k-", lw=1.4, label="ImPadeNS")
    ax[0].axhline(1.0, color="0.6", ls=":", lw=1)
    ax[0].axhline(c["p3"], color="0.6", ls="--", lw=1, label="inviscid $p_3/p_1$")
    if a.exp:
        e = np.loadtxt(a.exp, delimiter=",", comments="#")
        ax[0].plot(e[:, 0], e[:, 1], "o", mfc="none", color="C3", label="experiment")
    ax[0].set_ylabel(r"$p_w/p_\infty$")
    ax[0].legend(frameon=False, fontsize=9)
    ax[1].plot(w["x"], 1e3 * w["cf"], "k-", lw=1.4)
    ax[1].axhline(0, color="0.6", lw=0.8)
    for xr, lab in ((X_SEP_REF, "approx. $x_S$"), (X_REA_REF, "approx. $x_R$")):
        ax[1].axvline(xr, color="C0", ls="--", lw=1)
        ax[1].text(xr, ax[1].get_ylim()[1] * 0.9, lab, color="C0", fontsize=8, ha="center")
    ax[1].set_ylabel(r"$10^3 C_f$")
    ax[1].set_xlabel(r"$x/x_{sh}$")
    for a_ in ax:
        a_.set_xlim(w["x"][0], w["x"][-1])
    fig.tight_layout()
    fig.savefig(os.path.join(a.case, "degrez_wall.png"), dpi=150)

    X, Y = np.meshgrid(g["x"], g["y"], indexing="ij")
    fig, ax = plt.subplots(2, 1, figsize=(8, 6), sharex=True)
    cs = ax[0].contourf(X, Y, c["gamma"] * w["p"], 40, cmap="viridis")
    fig.colorbar(cs, ax=ax[0], label=r"$p/p_\infty$")
    cs = ax[1].contourf(X, Y, w["u"] / c["mach"], np.linspace(-0.1, 1.05, 47), cmap="RdBu_r")
    ax[1].contour(X, Y, w["u"], [0.0], colors="k", linewidths=0.8)
    fig.colorbar(cs, ax=ax[1], label=r"$u/U_\infty$")
    ax[1].set_ylim(0, 0.06)
    ax[1].set_xlabel(r"$x/x_{sh}$")
    for a_ in ax:
        a_.set_ylabel(r"$y/x_{sh}$")
    fig.tight_layout()
    fig.savefig(os.path.join(a.case, "degrez_field.png"), dpi=130)


if __name__ == "__main__":
    main()
