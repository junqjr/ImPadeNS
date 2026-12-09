# Supersonic cylinder, two overset grids

A circular cylinder in supersonic cross-flow, set up like the turbine cases of the papers:

- **Grid 1:** a polar O-grid around the body, advanced with implicit Beam-Warming, periodic around the cylinder, isothermal no-slip wall.
- **Grid 2:** a Cartesian H-grid advanced with RK3. It has supersonic inflow, extrapolation outflow, sponges, and is periodic in y with a large pitch.

The two grids exchange data by the 4th-order Hermite interpolation. The bow shock stands off the cylinder inside the O-grid and crosses the O/H overlap on its flanks.

The reference quantity is the shock stand-off distance, from Billig (1967):

  Δ/R = 0.386 exp(4.67/M²)  →  Δ/D = 0.324 at M = 3, 0.620 at M = 2,

plus Billig's shock shape. At Re_D = 10⁴ the stand-off is essentially inviscid.

Only the generator is in the repository. Grid generation, hole cutting, donor search and file writing are shared with `../naca0012/make_naca0012_overset.py`; only the body differs. That script's `main()` now takes a body hook and presets. The NACA0012 output is unchanged, byte for byte.

## Files

| File | Purpose |
|---|---|
| `make_cylinder_overset.py` | Writes the two-block case. Presets: `mach3` (default) and `mach2`. Extra options: `--ic potential\|uniform` (start-up field) and `--seam` (angle of the O-grid periodic seam). All options of the NACA overset generator are also available. |
| `make_comparison.py` | Sets up the 3-D case for the legacy and the optimised solver (short run, before the start-up divergence), with `run.sbatch` files and `submit_both.sh`. |
| `cylinder_postprocess.py` | Measures the stand-off on the stagnation line in each grid separately (O-grid line, and H-grid line y = 0) and compares it with Billig. It also compares the stagnation pressure with the Rayleigh pitot value, and draws the Mach number of both grids with Billig's shock shape (`cylinder_shock.png`, `standoff.txt`). |

## Usage

```bash
python3 make_cylinder_overset.py -o cyl                      # mach3, 0.58 M points, px = 4
python3 make_cylinder_overset.py -o cyl --nxo 192 --ny 80 --nzo 10 --nxh 200   # 0.23 M points
cd cyl && mpirun -np 4 /path/to/codigo
python3 ../cylinder_postprocess.py .
```

## Legacy vs optimised

```bash
python3 make_comparison.py      # mach3, 480x128x64 O + 360x128x32 H = 5.4 M points, 5x4 ranks, 20 steps
./submit_both.sh                # cylinder_case/ (job "cylinder") then cylinder_case_opt/ ("cylinder_opt")
python3 ../tools/compare_runs.py cylinder_case cylinder_case_opt
```

**Time step in 3-D.** The time step uses CFL 0.5 on both grids (`--cfl` and `--cflo`), and in 3-D the spanwise spacing now counts too. Before this, a 3-D case with a fine span (dz smaller than the in-plane spacing) diverged after 3–4 steps. With the change, a 160×64×40 + 120×64×20 test that used to diverge at step 4 ran 40 steps without NaN. The step can be much smaller than in 2-D: about 2e-4 instead of 1.6e-3 for the default comparison grid.

The start-up diverges after a few tens of steps (see below), so the comparison runs only 20 steps. That is enough to measure the cost per step and to check that both builds give the same restart files, but it says nothing about the physics. See `../naca0012/README.md` for the options.

## Status: start-up diverges (legacy and optimized alike)

The case does **not** run to a steady state yet. Every variant tried diverges (negative temperature, then NaN) while the bow shock forms. Here is what was tried and where it failed:

| Variant (0.23 M-point grid) | Diverges at |
|---|---|
| M = 3, uniform start, O-grid to r = 1.1 D | step 52, O-grid, stagnation region |
| same, legacy executable | step 52 (identical) |
| M = 3, potential-flow start | step 47–78, O-grid near the rear seam, or H-grid fringe |
| M = 3, LAD off / LAD "full" / C_β = 5, C_κ = 0.1 | steps 83 / 52 / 70 |
| M = 3, compact filter α_f = 0.30 instead of 0.45 | step 63 |
| M = 3, dt halved | same physical time |
| M = 2, cool wall (T_w = T∞), uniform start | step 145: O-grid, ±43° from the stagnation line, near where the sonic line of a blunt body sits; the blow-up happens in a single step |

What the evidence says:

- **Not the optimization.** The legacy executable diverges at the same step.
- **Not an explicit-diffusion limit.** Halving dt moves the failure to the same physical time, so it is not a CFL limit of the LAD.
- **Probably the implicit solve.** The single-step blow-up of the M = 2 run points at the implicit O-grid operator where the shock is strong and nearly normal to a grid line. The implicit LHS is centred, with no implicit dissipation. The supersonic NACA0012 case (oblique shocks only) runs.

Next things to try:

- Add implicit (LHS) dissipation, or an entropy fix on |u ± c| in `lhs.f90`.
- Start at a lower Mach number and raise it by restarts.
- Use a finer O-grid in the shock region.

The generator and the post-processing are ready for when the solver handles this case.
