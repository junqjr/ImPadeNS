#!/usr/bin/env python3
"""
Post-processing of the supersonic cylinder overset case
(make_cylinder_overset.py): bow-shock stand-off distance against the
Billig (1967) correlation, and a Mach-number map of both grids with the
Billig shock shape overlaid.

The stand-off is measured on the stagnation line (y = 0, x < x_c) as the
point where the pressure crosses the mid-value between the free stream and
the normal-shock pressure, independently on

  * the O-grid line through the stagnation point (xi = 1 + nx/2 for the
    default seam angle), and
  * the H-grid line y = 0, searching from the inflow (upstream of the hole),

so the two grids can be compared where the shock crosses the overlap.

Billig (1967), cylinder:
    Delta / R = 0.386 exp(4.67 / M^2)
    R_c   / R = 1.386 exp(1.8 / (M - 1)^0.75)          (shock radius at the vertex)
    x = R + Delta - R_c cot^2(beta) [ sqrt(1 + y^2 tan^2(beta) / R_c^2) - 1 ]
with beta the free-stream Mach angle and x measured upstream from the centre.

Usage: python3 cylinder_postprocess.py CASE_DIR [--sol rstfile.000] [--gamma 1.4]
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "naca0012"))
from compare_restart import records, flow_fields  # noqa: E402

CENTER, RADIUS = 0.5, 0.5


def read_params(d):
    vals = {}
    with open(os.path.join(d, "parameters.inp")) as f:
        for line in f:
            parts = line.split()
            if len(parts) >= 2 and parts[1] in ("Ma", "gamma"):
                vals[parts[1]] = float(parts[0])
    return vals["Ma"], vals.get("gamma", 1.4)


def read_grids(d):
    r = records(os.path.join(d, "stagrid.dat"))
    ng = int(np.frombuffer(r[0], ">i4")[0])
    dims = np.frombuffer(r[1], ">i4").reshape(ng, 3)
    m = records(os.path.join(d, "metrics.dat"))
    fl = records(os.path.join(d, "flags.dat"))
    grids = []
    for g in range(ng):
        nx, ny, _ = (int(v) for v in dims[g])
        xs = np.frombuffer(r[2 + 6 * g], ">f8").reshape((ny, nx, 2))
        ys = np.frombuffer(r[3 + 6 * g], ">f8").reshape((ny, nx, 2))
        dydx = np.frombuffer(m[7 * g], ">f8").reshape((nx, ny, 4), order="F")
        jac = np.frombuffer(m[7 * g + 5], ">f8").reshape((nx, ny, 4), order="F")
        lab = np.frombuffer(fl[2 + 2 * g], ">i4").reshape((nx, ny, 2), order="F")
        grids.append(dict(nx=nx, ny=ny, X=xs[..., 1].T, Y=ys[..., 1].T, dydx=dydx, J=jac,
                          active=lab[..., 0] != 0))
    return grids


def primitives(q, g, gamma, xper, yper):
    """rho, Cartesian velocity, p at the rho nodes (span average, 2nd-order averages)."""
    q = q.mean(axis=2)
    J, d = g["J"], g["dydx"]
    rho = q[..., 0] / J[..., 0]
    a = q[..., 1] / J[..., 1]                      # rho u^1 at u-nodes (i - 1/2)
    a = 0.5 * (a + (np.roll(a, -1, 0) if xper else np.concatenate([a[1:], 2 * a[-1:] - a[-2:-1]])))
    b = q[..., 2] / J[..., 2]                      # rho u^2 at v-nodes (j - 1/2)
    b = 0.5 * (b + (np.roll(b, -1, 1) if yper else np.concatenate([b[:, 1:], b[:, -1:]], axis=1)))
    u1, u2 = a / rho, b / rho
    # covariant base vectors a_1 = (x_xi, y_xi), a_2 = (x_eta, y_eta)
    u = u1 * d[..., 0] + u2 * d[..., 1]
    v = u1 * d[..., 2] + u2 * d[..., 3]
    p = (gamma - 1) * (q[..., 4] / J[..., 0] - 0.5 * rho * (u**2 + v**2))
    return rho, u, v, p


def first_crossing(s, f, level):
    """s increasing along the search direction; first point where f rises above level."""
    for k in range(len(f) - 1):
        if f[k] < level <= f[k + 1]:
            return s[k] + (level - f[k]) * (s[k + 1] - s[k]) / (f[k + 1] - f[k])
    return np.nan


def billig(M):
    R = RADIUS
    delta = R * 0.386 * np.exp(4.67 / M**2)
    rc = R * 1.386 * np.exp(1.8 / (M - 1) ** 0.75)
    beta = np.arcsin(1 / M)
    y = np.linspace(-3, 3, 241)
    x = R + delta - rc / np.tan(beta) ** 2 * (np.sqrt(1 + (y * np.tan(beta) / rc) ** 2) - 1)
    return delta, rc, CENTER - x, y


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("case")
    ap.add_argument("--sol", default=None, help="restart file (default: newest rstfile.*)")
    ap.add_argument("--no-plot", action="store_true")
    a = ap.parse_args()

    M, gamma = read_params(a.case)
    sol = a.sol
    if sol is None:
        rst = sorted(f for f in os.listdir(a.case) if f.startswith("rstfile."))
        if not rst:
            sys.exit("no restart file found")
        sol = rst[-1]
    go, gh = read_grids(a.case)
    qo, qh = flow_fields(os.path.join(a.case, sol))
    po_ = primitives(qo, go, gamma, True, False)
    ph_ = primitives(qh, gh, gamma, False, True)

    pinf = 1 / gamma
    p2 = pinf * (1 + 2 * gamma / (gamma + 1) * (M**2 - 1))       # normal shock
    pmid = 0.5 * (pinf + p2)
    delta_b, rc, xb, yb = billig(M)

    # O-grid: line through the stagnation point, searched from the outer boundary inwards
    i_s = int(np.argmin(np.hypot(go["X"][:, 0] - (CENTER - RADIUS), go["Y"][:, 0])))
    r = np.hypot(go["X"][i_s] - CENTER, go["Y"][i_s])
    p_line = po_[3][i_s]
    rs = first_crossing(-r[::-1], p_line[::-1], pmid)
    delta_o = -rs - RADIUS if np.isfinite(rs) else np.nan
    # H-grid: line y = 0 from the inflow
    j0 = int(np.argmin(np.abs(gh["Y"][0])))
    xh = gh["X"][:, j0]
    ph = ph_[3][:, j0]
    up = (xh < CENTER - RADIUS) & gh["active"][:, j0]
    xs = first_crossing(xh[up], ph[up], pmid)
    delta_h = CENTER - RADIUS - xs if np.isfinite(xs) else np.nan
    p0_o = gamma * p_line[0]

    # Rayleigh pitot pressure (stagnation pressure behind a normal shock) / p_inf
    pitot = ((gamma + 1) ** 2 * M**2 / (4 * gamma * M**2 - 2 * (gamma - 1))) ** (gamma / (gamma - 1)) \
        * (1 - gamma + 2 * gamma * M**2) / (gamma + 1)

    print(f"solution {sol}: M = {M}, gamma = {gamma}")
    print(f"stand-off Delta/D:  O-grid {delta_o:.4f}   H-grid {delta_h:.4f}   "
          f"Billig {delta_b:.4f}   (O-grid error {100 * (delta_o / delta_b - 1):+.1f} %)")
    print(f"stagnation pressure p_0/p_inf: computed {p0_o:.3f} (first cell), "
          f"Rayleigh pitot {pitot:.3f}")
    with open(os.path.join(a.case, "standoff.txt"), "w") as f:
        f.write(f"# M gamma Delta_O/D Delta_H/D Delta_Billig/D p0/pinf pitot/pinf\n"
                f"{M} {gamma} {delta_o:.6f} {delta_h:.6f} {delta_b:.6f} {p0_o:.5f} {pitot:.5f}\n")

    if a.no_plot:
        return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(1, 2, figsize=(13, 5.2), gridspec_kw=dict(width_ratios=[1.5, 1]))
    lev = np.linspace(0, M * 1.05, 43)
    for g, (rho, u, v, p), mask in ((gh, ph_, ~gh["active"]), (go, po_, None)):
        mach = np.hypot(u, v) / np.sqrt(gamma * np.maximum(p, 1e-12) / rho)
        if mask is not None:
            mach = np.ma.array(mach, mask=mask)
        cs = ax[0].contourf(g["X"], g["Y"], mach, lev, cmap="viridis", extend="both")
    ax[0].plot(xb, yb, "w--", lw=1.2, label="Billig shock shape")
    th = np.linspace(0, 2 * np.pi, 200)
    ax[0].fill(CENTER + RADIUS * np.cos(th), RADIUS * np.sin(th), color="0.3")
    ax[0].plot(CENTER + (RADIUS + 0.6) * np.cos(th), (RADIUS + 0.6) * np.sin(th), "w:", lw=0.6)
    ax[0].set_xlim(-2, 4)
    ax[0].set_ylim(-2.5, 2.5)
    ax[0].set_aspect("equal")
    ax[0].legend(loc="lower left", fontsize=8)
    fig.colorbar(cs, ax=ax[0], label="Mach")
    ax[0].set_title("Mach number, H-grid and O-grid")

    ax[1].plot(CENTER - r, gamma * p_line, "k.-", ms=3, label="O-grid (stagnation line)")
    sel = (xh > CENTER - 2.5) & (xh < CENTER - RADIUS) & gh["active"][:, j0]
    ax[1].plot(xh[sel], gamma * ph[sel], "o", mfc="none", color="C1", ms=4, label="H-grid (y = 0)")
    ax[1].axvline(CENTER - RADIUS - delta_b, color="C0", ls="--", lw=1, label="Billig")
    ax[1].axhline(gamma * p2, color="0.6", ls=":", lw=1)
    ax[1].set_xlabel("x / D")
    ax[1].set_ylabel(r"$p/p_\infty$")
    ax[1].set_xlim(CENTER - 2.0, CENTER - RADIUS)
    ax[1].legend(fontsize=8)
    ax[1].set_title(f"Stand-off: {delta_o:.3f} D (Billig {delta_b:.3f} D)")
    fig.tight_layout()
    fig.savefig(os.path.join(a.case, "cylinder_shock.png"), dpi=140)


if __name__ == "__main__":
    main()
