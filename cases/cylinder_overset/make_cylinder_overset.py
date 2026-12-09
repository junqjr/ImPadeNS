#!/usr/bin/env python3
"""
Two-block overset case for a circular cylinder in supersonic cross-flow,
the reference test for bow-shock capturing across an overset interface:

  grid 1  body-fitted polar O-grid around the cylinder (implicit, tscheme 1),
          periodic around the body, isothermal no-slip wall at j = 1/2,
          outer rows filled from grid 2;
  grid 2  Cartesian H-grid (RK3, tscheme 0), supersonic inflow / extrapolation
          outflow with sponges, periodic in y with a large pitch.

The bow shock stands off the cylinder inside the O-grid on the stagnation line
and crosses the O/H interface on its flanks, so the LAD sensors, the Hermite
interpolation and the two time integrators all see the shock.

Lengths are scaled by the diameter D (radius 0.5, centre at (0.5, 0)), the
free stream is along +x.  The reference result is the shock stand-off
distance on the stagnation line, Billig (1967):

    Delta / R = 0.386 exp(4.67 / M^2)       (cylinder, gamma = 1.4)

e.g. Delta/D = 0.324 at M = 3 and 0.620 at M = 2 (computed by
cylinder_postprocess.py together with the shock shape).  At these Reynolds
numbers the stand-off is essentially inviscid; the wake is unsteady.

Grid generation, hole cutting, donor search and file writing are shared with
the overset NACA0012 generator (../naca0012/make_naca0012_overset.py); only
the body and the presets differ.  Every option of that script is available.

Usage: python3 make_cylinder_overset.py [--preset mach3|mach2] [options]
       python3 make_cylinder_overset.py --help
"""
import argparse
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "naca0012"))
import make_naca0012_overset as ov            # noqa: E402
from make_naca0012_case import OGrid           # noqa: E402

CENTER, RADIUS = 0.5 + 0.0j, 0.5


class CircleSurface:
    """Same interface as make_naca0012_case.Surface: z(xi, order), n(xi, order).
    Clockwise from x = xc + R (as the airfoil, from its trailing edge), so the
    stagnation point of a flow along +x is at xi = 1 + nx/2."""

    def __init__(self, nx, center=CENTER, radius=RADIUS, beta0=0.0):
        self.nx, self.c, self.R, self.beta0 = nx, center, radius, beta0

    def _e(self, xi, order):
        db = 2 * np.pi / self.nx
        beta = db * (np.asarray(xi, float) - 1.0) + self.beta0
        return np.exp(-1j * beta) * (-1j * db) ** order

    def z(self, xi, order=0):
        return (self.c if order == 0 else 0) + self.R * self._e(xi, order)

    def n(self, xi, order=0):
        return self._e(xi, order)


EXTRA = dict(ic="potential", seam=0.0)


def cylinder(args, nxo, nyo):
    """Polar O-grid: the body-fitted and circular families of OGrid coincide."""
    og = OGrid(nxo, nyo, args.ro, args.d1, center=CENTER, r0=RADIUS)
    og.s = CircleSurface(nxo, beta0=np.deg2rad(EXTRA["seam"]))

    def ic_velocity(Z, Uinf):
        # incompressible potential flow, u - i v = U (1 - R^2 / z^2): no flow
        # through the wall at t = 0, which avoids the impulsive start of a
        # uniform supersonic stream against the cylinder (negative temperature
        # in the first ~50 steps at Mach 3)
        z = Z - CENTER
        r = np.maximum(np.abs(z), RADIUS)
        z = r * np.exp(1j * np.angle(z))
        w = Uinf.real * (1 - RADIUS**2 / z**2)
        return np.conj(w)
    if EXTRA["ic"] == "potential":
        og.ic_velocity = ic_velocity
    return og


def billig_standoff(M):
    """Shock stand-off distance / diameter (Billig 1967, cylinder)."""
    return 0.5 * 0.386 * np.exp(4.67 / M**2)


PRESETS = {
    # Mach 3, Re_D = 10^4: bow shock at Delta ~ 0.32 D, inside the O-grid on the
    # stagnation line, crossing the interface (r = 1.1 D) on the flanks
    "mach3": dict(mach=3.0, reynolds=1.0e4, aoa=0.0, gamma=1.4, prandtl=0.72,
                  sutherland=0.3831, twall=None, lad="D2-0",
                  nxo=256, ny=96, nzo=16, nxh=240, ro=0.6, d1=1.0e-3,
                  lx=10.0, pitch=12.0, stretch_x=0.6, stretch_y=0.8, lz=0.1),
    # Mach 2: Delta ~ 0.62 D, the shock sits close to the interface
    "mach2": dict(mach=2.0, reynolds=1.0e4, aoa=0.0, gamma=1.4, prandtl=0.72,
                  sutherland=0.3831, twall=None, lad="D2-0",
                  nxo=256, ny=96, nzo=16, nxh=240, ro=0.9, d1=1.0e-3,
                  lx=12.0, pitch=14.0, stretch_x=0.6, stretch_y=0.8, lz=0.1),
}


if __name__ == "__main__":
    pre = argparse.ArgumentParser(add_help=False)
    pre.add_argument("--ic", choices=["potential", "uniform"], default="potential",
                     help="start-up velocity field (default: potential flow)")
    pre.add_argument("--seam", type=float, default=0.0,
                     help="angle (deg) of the O-grid periodic seam / first point, "
                          "measured clockwise from the downstream axis")
    known, rest = pre.parse_known_args()
    EXTRA.update(ic=known.ic, seam=known.seam)
    ov.main(argv=rest, body=cylinder, presets=PRESETS, doc=__doc__,
            defaults=dict(out="cylinder_overset", nsteps=2000, cfl=0.5, cflo=0.5, thermal_ic=True))
