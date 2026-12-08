# Degrez laminar shock/boundary-layer interaction (single block, implicit)

The laminar oblique shock / boundary-layer interaction of Degrez, Boccadoro & Wendt (J. Fluid Mech. 177, 247–263, 1987), the configuration of the High-Order CFD Workshop case BL2:

- Free stream: M = 2.15, Re = ρU x_sh/μ = 10⁵, T∞ = 288.15 K, γ = 1.4, Pr = 0.72, Sutherland's law.
- Incident shock angle: 30.8°, which gives an overall pressure ratio of 1.55.
- Wall: adiabatic flat plate.
- The flow is steady and two-dimensional.

The case exercises the code path of a single implicit block that is *not* periodic in x: supersonic inflow (`xbc = 200`), PNS outflow (`xbc = 300`), wall at `j = 1`, LAD shock capturing. The turbine set-ups of the papers never use this path, because there the implicit grid is an O-grid.

Only the generator is in the repository. The case files (`*.dat`, about 3 MB for the default grid) are written by `make_degrez_case.py`.

## Files

| File | Purpose |
|---|---|
| `make_degrez_case.py` | Writes `stagrid.dat`, `flags.dat`, `interp.dat`, `metrics.dat`, `steady_3D.dat`, `parameters.inp`, `spongedefs.inp`, `wallbc.inp`, `case.json`. |
| `degrez_postprocess.py` | Wall pressure, C_f, separation and reattachment from a restart file. Writes `wall.csv`, `degrez_wall.png` and `degrez_field.png`. With `--residual A B` it compares two restarts to check steadiness. |

## Usage

```bash
python3 make_degrez_case.py -o degrez_case            # 320 x 128, px = 4, CFL 0.5, t = 6 x_sh/U
python3 make_degrez_case.py -o degrez_case --cfl 1.0 --time 20 --nout 20   # what was run below
cd degrez_case && mpirun -np 4 /path/to/codigo
python3 ../degrez_postprocess.py .                   # newest rstfile.*
python3 ../degrez_postprocess.py . --exp degrez_exp.csv   # with your digitised p_w/p_inf
```

CGNS output: the case is one block (`Ngrid = 1`, first record of `stagrid.dat`) with one spanwise plane (`nz = 1`). The solver writes `grid.cgns`, `qoutNNNNNN.cgns` and `funcNNNNNN.cgns` (3-D zones with a single k-plane) and, because `nz = 1`, the proper 2-D files `2D/grid_2D.cgns` and `2D/qoutNNNNNN_2D.cgns` every `fresult2DOut`. Open the `2D/` files in ParaView/Tecplot.

`python3 make_degrez_case.py --help` lists all options: grid size and clustering, domain, wall condition, LAD on/off, sponges, CFL, simulated time and number of restart files.

## Set-up

- **Scaling.** Lengths are scaled by x_sh, so the inviscid shock reaches the wall at x = 1. The domain is x ∈ [0.2, 2.0], y ∈ [0, 0.8].
- **Grid.** x is clustered at x = 1 (min Δx = 3.5·10⁻³). y is exponential, with the first cell 2·10⁻⁴ (first rho-node at 10⁻⁴). The default is 320 × 128 × 1.
- **Inflow (x = 0.2).** The compressible similarity profile (Howarth–Dorodnitsyn, Sutherland's law, solved by `scipy.integrate.solve_bvp`) is imposed below the incident shock, and the Rankine–Hugoniot state above it. BL2 instead starts upstream of the leading edge with a symmetry plane.
- **Initial field.** The similarity profile under the inviscid flow, including the incident and regularly reflected shocks, smeared over about 3 cells.
- **Outflow (x = 2).** PNS outflow plus a 16-point sponge (`Asp` = 200) that damps towards the initial field. The sponge is needed: on its own, the PNS outflow is unstable where the boundary layer is subsonic, and the wall velocity at the last point reverses within ~100 steps.
- **Top boundary.** Generic boundary condition with a 12-point sponge.
- **Wall.** The adiabatic wall is read from `wallbc.inp`. The solver now reads this optional file; without it the wall stays isothermal as before.
- **Time step.** Fixed. `--cfl` is the (U+c) CFL on the finest Δx. CFL 0.5 and 1.0 have been run; earlier attempts at 1.0 diverged before the outflow sponge was added.
- **Partitioning.** px ≥ 4 is required: with px = 2 the non-periodic implicit x-ADI diverged at the first step.

## Solver fixes this case needed (in `solver/rome`, both branches)

1. **Periodic x filter in the implicit step.** `imp_341` filtered x with `xfilt`, which is the periodic z filter applied along x. With inflow/outflow x boundaries it mixed the outflow state into the inflow points: on a plain flat plate, density at i = 2 drifted 15–25 % within ~20 steps. Non-periodic x now uses the label-aware `xfilt_everywhere`. Periodic grids are unchanged.
2. **2-D vorticity never computed.** In `fluxevaluate` with `n3 == 1`, the `else` branch of the n3 test also enclosed the ω_z computation. As a result, the vorticity used by the Ducros sensor of the LAD was uninitialised stack memory, and runs diverged at random (typically right after a restart write). 3-D runs are unchanged.
3. **Wall condition at run time.** `wallBC` was a compile-time parameter; it is now read from `wallbc.inp`.

## Results (320 × 128, CFL 1.0, t = 20 x_sh/U, 68 min on 2 cores)

`degrez_postprocess.py` prints these numbers and draws `degrez_wall.png` (wall pressure, C_f) and `degrez_field.png` (pressure, u, and the separation streamline u = 0).

- **Expected features.** The wall pressure shows the upstream-influence rise, the plateau over the bubble and the second rise at reattachment. The wall pressure recovers to p/p∞ ≈ 1.51 at x = 1.7 (inviscid value 1.54).
- **Slow convergence.** The bubble is still growing slowly at t = 20. From t = 8 to t = 16 it grew by 0.017, 0.012, 0.009 and 0.007 per 2 x_sh/U, and by 0.002 per x_sh/U at the end.
- **Steadiness check.** `--residual rstfile.018 rstfile.019` gives max|Δq|/max|q| ≈ 10⁻³ per x_sh/U (10⁻² for ρv).

| | x_S | x_R | L_bubble |
|---|---|---|---|
| t = 20 | 0.776 | 1.243 | 0.467 |
| extrapolated (geometric), t → ∞ | ≈ 0.77 | ≈ 1.25 | ≈ 0.48 |
| Degrez et al. (approx., read from plots) | ≈ 0.78 | ≈ 1.29 | ≈ 0.51 |

The legacy and optimized executables give bitwise-identical restart files on this case (169 steps, CFL 1, LAD on).

Two caveats on the comparison. First, the reference separation and reattachment points are approximate values read from published figures, not tabulated data. Second, this grid is coarse for BL2. Before drawing conclusions, digitise the wall pressure of the paper (`--exp`), run longer, and refine the grid (`--nx 480 --ny 192`).
