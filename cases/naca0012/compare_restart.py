#!/usr/bin/env python3
"""
Compare two ImPadeNS restart files (rstfile.xxx) written by two builds of
the solver on the same case, e.g. the legacy and the optimised versions.

Reports whether the files are bitwise identical and, if not, the maximum
absolute and relative differences per conserved variable.

Usage: python3 compare_restart.py legacy/rstfile.000 optimized/rstfile.000
"""
import sys
import numpy as np


def records(path):
    out = []
    with open(path, "rb") as f:
        while True:
            h = f.read(4)
            if not h:
                break
            n = int(np.frombuffer(h, ">i4")[0])
            out.append(f.read(n))
            f.read(4)
    return out


def flow_fields(path):
    """Return the list of q(nx,ny,nz,5) arrays, one per grid block."""
    rec = records(path)
    ngrid = int(np.frombuffer(rec[0], ">i4")[0])
    fields, r = [], 4
    for _ in range(ngrid):
        nx, ny, nz = (int(v) for v in np.frombuffer(rec[r], ">i4"))
        q = np.frombuffer(rec[r + 1], ">f8").reshape((nx, ny, nz, 5), order="F")
        fields.append(q)
        # skip q and the boundary/auxiliary records written after it
        r += 1
        while r < len(rec) and len(rec[r]) != 12:
            r += 1
    return fields


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    a, b = sys.argv[1:]
    with open(a, "rb") as fa, open(b, "rb") as fb:
        same = fa.read() == fb.read()
    print(f"bitwise identical: {same}")
    if same:
        return
    names = ["J.rho", "J.rho.u1", "J.rho.u2", "J.rho.u3", "J.E"]
    for ig, (qa, qb) in enumerate(zip(flow_fields(a), flow_fields(b)), 1):
        for l in range(5):
            d = np.abs(qa[..., l] - qb[..., l])
            scale = max(np.abs(qa[..., l]).max(), 1e-300)
            print(f"grid {ig} {names[l]:9s} max|diff| = {d.max():.3e}   relative = {d.max()/scale:.3e}")


if __name__ == "__main__":
    main()
