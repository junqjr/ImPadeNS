#!/usr/bin/env python3
"""2-D cut planes of ImPadeNS CGNS output as PNG images (and MP4 movies).

Reads the solver's CGNS files (qoutNNNNNN.cgns + grid.cgns, or the span-averaged
2D/qoutNNNNNN_2D.cgns + 2D/grid_2D.cgns) with h5py -- no ParaView needed -- cuts
every zone (grid block) along a grid plane and draws the cut with matplotlib.
Overset cases are drawn block by block; points blanked in the hole (Iblank = 0)
are left out, and block 1 (the body-fitted O-grid) is drawn on top.

Variables (free-stream scaling of the solver: rho_inf = 1, c_inf = 1,
p_inf = 1/gamma, so T/T_inf = gamma p / rho):
  mach       local Mach number |u| / c
  p          p / p_inf
  T          T / T_inf
  rho        rho / rho_inf
  u          u / U_inf (streamwise velocity)
  schlieren  numerical schlieren exp(-K |grad rho| / G), shocks dark; G = 99th
             percentile of |grad rho| over all frames (--schlieren-ref, --schlieren-k)
  gradrho    |grad rho| (log colour scale)

Cuts (grid planes; values are 1-based indices, "mid" = middle index):
  z            plane z = middle of the span (nearest grid plane in every block)
  z=0.05       plane z = 0.05 (nearest grid plane in every block)
  k=8 / k=mid  grid plane k (in every block)
  j=1          grid plane j (j = 1: the wall of the body-fitted block)
  i=100        grid plane i
i/j cuts are drawn against x or y (or the arc length s along a curved wall) and
z, for block 1 only unless --blocks says otherwise.
The 2D/ files are already planes: no cut is needed (--cut is ignored).

Examples:
  python3 cgns_slices.py naca0012_case_opt --var mach schlieren p T
  python3 cgns_slices.py degrez_case_opt/qout000002.cgns --var schlieren --window 0.3,1.9,0,0.4
  python3 cgns_slices.py cylinder_case_opt --var mach --movie          # every qout -> MP4
  python3 cgns_slices.py degrez_case_opt --2d --var p                  # span-averaged files
  python3 cgns_slices.py naca0012_case_opt --cut j=1 --var p           # surface pressure map
  python3 cgns_slices.py naca0012_case_opt --var p --window=-0.5,1.5,-0.6,0.6 --grid 4

A folder argument means every qout file in it (or in 2D/ with --2d). A folder
name not found here is looked up in the case folders (cases/*/NAME). Images go
to <run folder>/png/ unless --outdir is given. The colour scale of a variable is
the same for every file of one call, so the frames of a movie are comparable.

The CGNS files must be HDF5 (the default of CGNS >= 3.4). For ADF files, convert
first with the CGNS tool `adf2hdf file.cgns`.
"""
import argparse
import glob
import os
import re
import shutil
import subprocess
import sys

import h5py
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                    # noqa: E402
from matplotlib.colors import LogNorm, Normalize   # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "naca0012"))
VARS = {  # name: (label, colormap)
    "mach": ("Mach number", "turbo"),
    "p": (r"$p/p_\infty$", "viridis"),
    "T": (r"$T/T_\infty$", "inferno"),
    "rho": (r"$\rho/\rho_\infty$", "cividis"),
    "u": (r"$u/U_\infty$", "RdBu_r"),
    "schlieren": ("numerical schlieren", "gray"),
    "gradrho": (r"$|\nabla\rho|$", "magma_r"),
}


# --------------------------------------------------------------------------- input
def find_dir(d):
    if os.path.exists(d):
        return d
    hits = [h for h in sorted(glob.glob(os.path.join(HERE, "..", "*", d))) if os.path.exists(h)]
    if len(hits) == 1:
        return os.path.relpath(hits[0])
    sys.exit(f"{d}: not found" + (" (several cases: " + ", ".join(hits) + ")" if hits else ""))


def solution_files(paths, two_d):
    files = []
    for p in paths:
        p = find_dir(p)
        if os.path.isdir(p):
            if two_d:
                got = sorted(glob.glob(os.path.join(p, "2D", "qout*_2D.cgns"))) or \
                      sorted(glob.glob(os.path.join(p, "qout*_2D.cgns")))
            else:
                got = sorted(f for f in glob.glob(os.path.join(p, "qout*.cgns"))
                             if not f.endswith("_2D.cgns"))
            if not got:
                sys.exit(f"no {'2D/qout*_2D' if two_d else 'qout*'}.cgns file in {p}")
            files += got
        else:
            files.append(p)
    return files


def run_params(sol):
    """gamma and Ma from parameters.inp of the run folder (above 2D/ or output/)."""
    d = os.path.dirname(os.path.abspath(sol))
    for cand in (d, os.path.dirname(d)):
        p = os.path.join(cand, "parameters.inp")
        if os.path.isfile(p):
            vals = {}
            for line in open(p):
                t = line.split()
                if len(t) >= 2 and t[-1] in ("gamma", "Ma"):
                    vals[t[-1]] = float(t[0])
            return vals.get("gamma", 1.4), vals.get("Ma", None), cand
    return 1.4, None, d


def is_hdf5(path):
    with open(path, "rb") as f:
        return f.read(8) == b"\x89HDF\r\n\x1a\n"


def zones(f):
    base = f["Base"]
    return sorted((k for k in base if isinstance(base[k], h5py.Group) and "ZoneType" in base[k]),
                  key=lambda s: [int(t) if t.isdigit() else t for t in re.split(r"(\d+)", s)])


def coords_group(f, sol, zone):
    g = f["Base"][zone]["GridCoordinates"]
    if " file" in g:                 # CGNS link to the grid file
        fname = bytes(g[" file"][()]).decode().strip("\x00").strip()
        path = bytes(g[" path"][()]).decode().strip("\x00").strip()
        gf = h5py.File(os.path.join(os.path.dirname(os.path.abspath(sol)), fname), "r")
        return gf[path], gf
    return g, None


def read_time(f):
    try:
        return float(f["Base/TimeIterValues/TimeValues/ data"][0])
    except KeyError:
        return None


# --------------------------------------------------------------------------- cuts
def parse_cut(s):
    m = re.fullmatch(r"([ijkz])(?:=(.+))?", s)
    if not m:
        sys.exit(f"bad --cut {s!r} (use z, z=VALUE, k=N|mid, j=N|mid, i=N|mid)")
    return m.group(1), m.group(2) or "mid"


def cut_index(ds_coord, kind, val, shape):
    """Index along the h5py axis (h5py order is k, j, i) of the cut plane."""
    axis = {"k": 0, "z": 0, "j": 1, "i": 2}[kind]
    n = shape[axis]
    if kind == "z":
        zs = ds_coord["CoordinateZ"][" data"][:, 0, 0]
        z = 0.5 * (zs.min() + zs.max()) if val == "mid" else float(val)
        return axis, int(np.argmin(np.abs(zs - z)))
    idx = (n + 1) // 2 if val == "mid" else int(val)
    if not 1 <= idx <= n:
        sys.exit(f"{kind}={idx} outside 1..{n}")
    return axis, idx - 1


def take(ds, axis, idx):
    sl = [slice(None)] * 3
    sl[axis] = idx
    return ds[tuple(sl)]


def hole_masks(rundir):
    """Hole points (overset label 0) of every block, as (ny, nx) arrays, from
    flags.dat of the run folder. The CGNS Iblank field does not mark them."""
    try:
        from compare_restart import records
        r = records(os.path.join(rundir, "stagrid.dat"))
        fl = records(os.path.join(rundir, "flags.dat"))
    except (OSError, ImportError):
        return None
    ng = int(np.frombuffer(r[0], ">i4")[0])
    dims = np.frombuffer(r[1], ">i4").reshape(ng, 3)
    out = []
    for g in range(ng):
        nx, ny = int(dims[g][0]), int(dims[g][1])
        lab = np.frombuffer(fl[2 + 2 * g], ">i4").reshape((nx, ny, 2), order="F")
        out.append((lab[..., 0] == 0).T)
    return out


def plane_mask(hole, axis, idx, shape2d):
    """Hole mask of a cut (shape2d) from the (ny, nx) mask of the block."""
    if hole is None:
        return None
    if axis in (None, 0):                       # x-y plane
        h = hole
        if shape2d[1] == h.shape[1] + 1:        # closing column of x-periodic blocks
            h = np.concatenate([h, h[:, :1]], axis=1)
        return h if h.shape == tuple(shape2d) else None
    if axis == 1:                               # (k, i): row j of the block
        h = hole[idx, :]
        if shape2d[1] == h.size + 1:
            h = np.r_[h, h[:1]]
        return np.broadcast_to(h, shape2d) if h.size == shape2d[1] else None
    h = hole[:, min(idx, hole.shape[1] - 1)]    # (k, j): column i
    return np.broadcast_to(h, shape2d) if h.size == shape2d[1] else None


def unwrap(d):
    """A block periodic in one direction may store its points starting in the
    middle of the period (the H-grid starts near y = 0): the cells between the
    last and the first stored line then jump across the whole domain. Roll the
    arrays so that the jump lies at the edge of the array instead."""
    for axis in (0, 1):
        step = np.hypot(np.diff(d["X"], axis=axis), np.diff(d["Y"], axis=axis))
        step = step.mean(axis=1 - axis)
        if step.size < 3:
            continue
        jumps = np.where(step > 20 * np.median(step))[0]
        if jumps.size == 1:
            for k, v in d.items():
                if isinstance(v, np.ndarray) and v.ndim == 2:
                    d[k] = np.roll(v, -(jumps[0] + 1), axis=axis)
    return d


def read_cut(sol, cut, rundir, only=None):
    """Return the time and, for every zone, the cut as a dict of 2-D arrays."""
    f = h5py.File(sol, "r")
    holes = hole_masks(rundir)
    out = []
    for iz, zn in enumerate(zones(f)):
        if only and iz + 1 not in only:
            continue
        fs = f["Base"][zn]["FlowSolution"]
        cg, gf = coords_group(f, sol, zn)
        names = ("Density", "MomentumX", "MomentumY", "MomentumZ", "Pressure")
        nd = fs["Density"][" data"].ndim
        if nd == 2:                  # span-averaged file: already a plane
            q = {n: fs[n][" data"][()] for n in names}
            ib = fs["Iblank"][" data"][()] if "Iblank" in fs else None
            X, Y = cg["CoordinateX"][" data"][()], cg["CoordinateY"][" data"][()]
            plane = ("x", "y")
            axis, idx = None, None
        else:
            axis, idx = cut_index(cg, cut[0], cut[1], fs["Density"][" data"].shape)
            q = {n: take(fs[n][" data"], axis, idx) for n in names}
            ib = take(fs["Iblank"][" data"], axis, idx) if "Iblank" in fs else None
            c = {a: take(cg["Coordinate" + a][" data"], axis, idx) for a in "XYZ"}
            if axis == 0:
                plane, X, Y = ("x", "y"), c["X"], c["Y"]
            else:
                # j- or i-plane: horizontal axis along the remaining in-plane grid
                # direction -- x (j-plane) or y (i-plane) when monotonic, else the
                # arc length s (j = 1 of an O-grid: along the wall), vertical z
                h = c["X"] if axis == 1 else c["Y"]
                if np.all(np.diff(h[0]) > 0) or np.all(np.diff(h[0]) < 0):
                    plane, X = ("x" if axis == 1 else "y", "z"), h
                else:
                    ds = np.hypot(np.diff(c["X"], axis=1), np.diff(c["Y"], axis=1))
                    X = np.concatenate([np.zeros((ds.shape[0], 1)), np.cumsum(ds, axis=1)], axis=1)
                    plane = ("s (arc length)" if axis == 1 else "n (distance along j)", "z")
                Y = c["Z"]
        hole = plane_mask(holes[iz] if holes and iz < len(holes) else None, axis, idx, X.shape)
        if hole is not None:
            ib = np.where(hole, 0, 1 if ib is None else ib)
        out.append(unwrap(dict(zone=zn, X=X, Y=Y, ib=ib, plane=plane, **q)))
        if gf is not None:
            gf.close()
    t = read_time(f)
    f.close()
    return t, out


# --------------------------------------------------------------------------- fields
def derived(z, var, gamma, mach_inf):
    rho = z["Density"]
    u, v, w = (z[m] / rho for m in ("MomentumX", "MomentumY", "MomentumZ"))
    p = z["Pressure"]
    if var == "mach":
        return np.sqrt(u * u + v * v + w * w) / np.sqrt(np.maximum(gamma * p / rho, 1e-30))
    if var == "p":
        return gamma * p
    if var == "T":
        return gamma * p / rho
    if var == "rho":
        return rho
    if var == "u":
        return u / (mach_inf or 1.0)
    return grad_mag(rho, z["X"], z["Y"])   # gradrho, schlieren (mapped when drawn)


def grad_mag(f, X, Y):
    """|grad f| in the cut plane, chain rule on the curvilinear (xi, eta) grid."""
    f_e, f_x = np.gradient(f)          # axis 0: eta (rows), axis 1: xi (columns)
    x_e, x_x = np.gradient(X)
    y_e, y_x = np.gradient(Y)
    jac = x_x * y_e - x_e * y_x
    jac = np.where(np.abs(jac) < 1e-300, 1e-300, jac)
    fx = (f_x * y_e - f_e * y_x) / jac
    fy = (f_e * x_x - f_x * x_e) / jac
    return np.hypot(fx, fy)


# --------------------------------------------------------------------------- drawing
def masked(z, a):
    m = ~np.isfinite(a)
    if z["ib"] is not None:
        m |= z["ib"] == 0
    return np.ma.masked_where(m, a)


def draw(cutdata, var, key, norm, t, args, title, fname, window):
    label, cmap = VARS[var]
    X0 = np.concatenate([z["X"].ravel() for z in cutdata])
    Y0 = np.concatenate([z["Y"].ravel() for z in cutdata])
    x0, x1, y0, y1 = window or (X0.min(), X0.max(), Y0.min(), Y0.max())
    aspect = (y1 - y0) / max(x1 - x0, 1e-30)
    equal = 0.08 < aspect < 12
    w = args.width
    h = min(max(w * aspect * 0.92 + 0.9, 2.5), 3 * w) if equal else 0.45 * w
    fig, ax = plt.subplots(figsize=(w, h), dpi=args.dpi)
    pl_xy = cutdata[0]["plane"] == ("x", "y")
    for iz, z in enumerate(reversed(cutdata)):      # block 1 on top
        pm = ax.pcolormesh(z["X"], z["Y"], masked(z, z[key]), cmap=cmap, norm=norm,
                           shading="gouraud", rasterized=True)
        if args.grid:
            s = args.grid
            ax.plot(z["X"][::s, :].T, z["Y"][::s, :].T, "k-", lw=0.2, alpha=0.4)
            ax.plot(z["X"][:, ::s], z["Y"][:, ::s], "k-", lw=0.2, alpha=0.4)
        if len(cutdata) > 1 and args.outline and iz > 0 and pl_xy:
            # outer boundary (last j row) of the body-fitted blocks = overlap edge
            ax.plot(z["X"][-1, :], z["Y"][-1, :], "w-", lw=0.5, alpha=0.7)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    ax.set_aspect("equal" if equal else "auto")
    pl = cutdata[0]["plane"]
    ax.set_xlabel(pl[0])
    ax.set_ylabel(pl[1])
    ax.set_title(title + (f"   t = {t:.5g}" if t is not None else ""), fontsize=9)
    if var != "schlieren":
        fig.colorbar(pm, ax=ax, label=label, shrink=0.85, pad=0.02)
    fig.tight_layout()
    fig.savefig(fname)
    plt.close(fig)


def make_movie(frames, out, fps):
    if not shutil.which("ffmpeg"):
        print("  ffmpeg not found: no movie (the PNG frames are written)")
        return
    lst = out + ".txt"
    with open(lst, "w") as f:
        for fr in frames:
            f.write(f"file '{os.path.abspath(fr)}'\nduration {1.0 / fps}\n")
        f.write(f"file '{os.path.abspath(frames[-1])}'\n")
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "0", "-i", lst,
                    "-vf", "pad=ceil(iw/2)*2:ceil(ih/2)*2,format=yuv420p", "-c:v", "libx264",
                    "-preset", "veryfast", "-crf", "20", "-r", str(fps), out], check=True)
    os.remove(lst)
    print(f"  movie {out}")


# --------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("paths", nargs="+", help="qout*.cgns files and/or run folders")
    ap.add_argument("--var", nargs="+", default=["mach", "schlieren"], choices=list(VARS))
    ap.add_argument("--cut", default="z", help="z | z=VALUE | k=N|mid | j=N|mid | i=N|mid (default z: mid-span)")
    ap.add_argument("--blocks", type=int, nargs="+", metavar="N",
                    help="grid blocks to draw (default: all for z/k cuts, block 1 for i/j cuts)")
    ap.add_argument("--2d", dest="two_d", action="store_true", help="use the span-averaged 2D/ files")
    ap.add_argument("--window", help="x0,x1,y0,y1 zoom window (cut-plane coordinates); "
                    "write --window=-1,2,-1,1 when it starts with a minus sign")
    ap.add_argument("--clim", action="append", default=[], metavar="VAR=MIN,MAX",
                    help="fixed colour range, e.g. --clim mach=0,3 (repeatable)")
    ap.add_argument("--schlieren-k", type=float, default=5.0, help="schlieren contrast K (default 5)")
    ap.add_argument("--schlieren-ref", type=float, default=99.0, metavar="PCT",
                    help="|grad rho| percentile used as reference (default 99: the wall layers "
                         "saturate and weaker shocks stay visible; 100 = maximum)")
    ap.add_argument("--grid", type=int, default=0, metavar="N", help="draw every N-th grid line")
    ap.add_argument("--no-outline", dest="outline", action="store_false",
                    help="overset: do not outline the blocks")
    ap.add_argument("--gamma", type=float, help="ratio of specific heats (default: parameters.inp)")
    ap.add_argument("--width", type=float, default=8.0, help="figure width in inches")
    ap.add_argument("--dpi", type=int, default=150)
    ap.add_argument("--outdir", help="output folder (default: <run folder>/png)")
    ap.add_argument("--movie", action="store_true", help="also an MP4 per variable (needs ffmpeg)")
    ap.add_argument("--fps", type=float, default=6)
    a = ap.parse_args()

    files = solution_files(a.paths, a.two_d)
    for s in files:
        if not is_hdf5(s):
            sys.exit(f"{s} is not an HDF5 CGNS file (ADF?): convert it with  adf2hdf {s}")
    cut = parse_cut(a.cut)
    only = a.blocks or ([1] if cut[0] in "ij" and not a.two_d else None)
    window = [float(v) for v in a.window.split(",")] if a.window else None
    clim = {}
    for c in a.clim:
        k, v = c.split("=")
        clim[k] = [float(t) for t in v.split(",")]

    # pass 1: read the cuts and the derived fields, collect the colour ranges
    frames = []
    samples = []                       # |grad rho| samples for the schlieren reference
    lo = {v: np.inf for v in a.var}
    hi = {v: -np.inf for v in a.var}
    for s in files:
        gamma, mach_inf, rundir = run_params(s)
        gamma = a.gamma or gamma
        t, cd = read_cut(s, cut, rundir, only)
        for z in cd:
            for v in a.var:
                z[v] = derived(z, v, gamma, mach_inf)
                m = masked(z, z[v])
                if window:
                    inside = ((z["X"] >= window[0]) & (z["X"] <= window[1]) &
                              (z["Y"] >= window[2]) & (z["Y"] <= window[3]))
                    m = np.ma.masked_where(~inside | np.ma.getmaskarray(m), m)
                if v == "schlieren" and m.count():
                    samples.append(m.compressed())
                if m.count():
                    lo[v] = min(lo[v], float(m.min()))
                    hi[v] = max(hi[v], float(m.max()))
        frames.append((s, t, cd, rundir))
        print(f"read {s}  (t = {t}, {len(cd)} block{'s' if len(cd) > 1 else ''}, gamma = {gamma})")

    gref = (np.percentile(np.concatenate(samples), a.schlieren_ref) if samples else 1.0) or 1.0

    # pass 2: draw
    tag = "2d" if a.two_d else (f"{cut[0]}{cut[1]}" if cut[0] != "z" or cut[1] != "mid" else "zmid")
    tag = tag.replace(".", "p")
    made = {v: [] for v in a.var}
    for s, t, cd, rundir in frames:
        outdir = a.outdir or os.path.join(rundir, "png")
        os.makedirs(outdir, exist_ok=True)
        stem = os.path.splitext(os.path.basename(s))[0]
        for v in a.var:
            key = v
            if v == "schlieren":          # |grad rho| -> exp(-K |grad rho| / max), global max
                key = "_schlieren_img"
                for z in cd:
                    z[key] = np.exp(-a.schlieren_k * z[v] / gref)
                norm = Normalize(0, 1)
            elif v == "gradrho":
                norm = LogNorm(*(clim.get(v) or (max(hi[v] * 1e-4, lo[v], 1e-12), hi[v])))
            else:
                norm = Normalize(*(clim.get(v) or (lo[v], hi[v])))
            fn = os.path.join(outdir, f"{stem}_{tag}_{v}.png")
            draw(cd, v, key, norm, t, a, f"{stem}  {VARS[v][0]}  ({tag})", fn, window)
            made[v].append(fn)
        print(f"  {len(a.var)} image(s) in {outdir}")
    if a.movie and len(frames) > 1:
        outdir = a.outdir or os.path.join(frames[0][3], "png")
        for v in a.var:
            make_movie(made[v], os.path.join(outdir, f"movie_{tag}_{v}.mp4"), a.fps)


if __name__ == "__main__":
    main()
