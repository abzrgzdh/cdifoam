# hemmatifar2015

Flow-between CDI cell of Hemmatifar, Stadermann & Santiago, J. Phys. Chem. C 119 (2015) 24681:
100 x 20 mm electrodes (0.68 mm thick), 0.8 mm gap, 20 mM KCl, 0.42 mL/min, 1 V.
Table 1 of the paper is in `constant/`.

The whole cell is modelled (no symmetry plane) in three regions, `gap`, `anode` (positive, adsorbs Cl-) and
`cathode` (negative, adsorbs K+), with one transport equation for each ion, K+ and Cl-, instead of the salt
equation of the paper; for this symmetric cell with equal diffusivities the solution is that of the paper's
model (the same results as the single-salt formulation, antisymmetric in the two electrodes).

```
./Allrun              # mesh, init, charge (14.4 tau), discharge (until 28 tau)
./Allrun -parallel    # same, decomposed
./Allclean
```

Single steps: `Allrun.pre` (mesh), `Allrun.init` (fields).

`V_CHARGE` sets the external (cell) voltage `Vext` of the charge (default 1 V; formerly `EV_CHARGE`, the electrode potential `Vext/2`).
`Allrun` writes `Vext` to `constant/circuitProperties` for each stage and never reads it back; the charge value is restored on exit.

The case is laid out like the cht tutorials of OpenFOAM. The regions are the cellZones of `blockMeshDict`
(`gap` = spacer, `anode`, `cathode` = electrodes, listed by type in `constant/regionProperties`), split into meshes
by `splitMeshRegions -cellZones -overwrite` (`Allrun.pre`), which splits the global initial fields of `0.orig/` too and
makes the interface patches `<region>_to_<region>` (`mappedWall`). The boundary conditions of every region
(`cdiCoupled` on the interfaces) are set by `changeDictionary -region` from `system/<region>/changeDictionaryDict`.
Dictionaries per region: `constant/<region>/`, `system/<region>/` (`fvSchemes`, `fvSolution`, `decomposeParDict`,
`changeDictionaryDict`). The global `system/fvSchemes` is only there so that the pre-processing of the default
region (`checkMesh`, ...) can proceed; the global `system/fvSolution` holds the outer-iteration settings (`CDI`).

Settings worth knowing:
- `system/myvars.h`: mesh density (`no_x_inlet_outlet`), Courant number `co` (implicit solver; 5-20).
- `constant/electrolyteProperties`: `VT` and the species (`z`, `D`, `c0` of K and Cl; add or change species here).
- `constant/<region>/porousProperties`: porosity, `D_e/D`, microporosity (Table 1 of the paper); `constant/cdiProperties`: `resetV`, geometry/mass for the diagnostics, the salt unit.
- `constant/<electrode>/edlProperties`: `doubleLayerModel modifiedDonnan` and its `Cm`, `muAtt` (an asymmetric cell: different values for the two electrodes).
- `constant/circuitProperties`: `externalCircuit voltageSource` with the electrode regions, `Vext` and `Rc` (default 4.7 ohm, Table 1 of the paper, for the comparison with Fig. 4; 0 = ideal voltage source).
- `system/fvSolution`: `CDI { nOuter outerTol andersonDepth }` (depth 0
  switches the Anderson acceleration of the outer iteration off) and, optionally,
  `deltaTSchedule ((t dt) ...)` (piecewise constant time step, replaces
  `deltaT` of `controlDict`) and `outerVerbose (<time-step indices>)` to log
  every outer iteration of those steps. The step log line ends with the
  wall-clock time and `converged = 0/1` (`0`: the loop stopped at `nOuter`
  above `outerTol`).

Output (function objects of `libcdiFunctionObjects`, called from `system/controlDict`, parameters in `system/cdiDiagnostics`):
- `postProcessing/cdiDiagnostics/<startTime>/cdiDiagnostics.dat`: time, c_out/c0 (flux weighted and area averaged), Gamma_vol, Gamma_out, Gamma_inv [mg/g], Sigma [C/g], I [A], balance [mg/g].
  One directory per stage (charge, discharge), also in parallel runs.
- `c_out_flux.<species>/c0`: the last columns, one per species.
  Check that `balance` (global salt balance) stays near zero.

Outer iterations and residuals per step are in the solver log (`outer iters = N, residual = R`).

## Checking the results

```
./plotResults.py  # figure + checks
./plotResults.py --log log.cdiFoam.adsorption --log log.cdiFoam.desorption  # + iteration statistics
./plotResults.py --save results.png --no-show
./plotResults.py --ref fig4_1V.csv # overlay digitised paper data: columns t_star,c_over_c0
```

The script prints PASS/FAIL for: finite values, global salt balance, single-step spikes of the current
(a diagnostic used a wrong time step), outer-iteration count, and the end of
the charge against the closed-form equilibrium (Hemmatifar Eqs. 18-20: for VE = 0.5 V `dphi_D = 53 mV`, `Gamma = 11.5 mg/g`, `Sigma = 19.2 C/g`, charge efficiency `tanh(x/2) = 0.775`).
Then repeat with `co` = 5 and 20 (time step) and `no_x_inlet_outlet` 300/450/600 (mesh).

Known behaviour with the default `outerTol 1e-4`: late in the charge, when the current has fallen below
about 1e-4 A, it shows small steps (3 to 15 %) at the time steps where the outer-iteration count drops
(the diagnostic current is a difference of the stored charge, so a convergence error of 1e-5 shows up in
it). `Gamma`, `Sigma`, the concentrations and the salt balance are not affected. Use `outerTol 1e-6` with
`nOuter 100` for a smooth current (slower).

### Profiles (Hemmatifar SI, Figs. S2, S4, S6)

```
./plotProfiles.py --save profiles.png  # plots + checks against the SI statements
```

Checked values (20 mM, 1 V): macropore starvation `c/c0 ~ 1e-3` at t* ~ 1; near-interface micropore counterion concentration ~30 at t* ~ 1 and 35 at equilibrium;
near-collector state pinned at `cm/c0 ~ 10` and `phi ~ 7 V_T` for t* = 1 ... 4;
macropore potential back to zero by t* ~ 8.
The profiles across the cell at x = L/2 are sampled during the run by one function object per region (`system/sampleGap`, `sampleAnode`, `sampleCathode`) every 30 s of simulated time, also in parallel runs, into `postProcessing/sample<Region>/<time>/` (columns are named in the file name and sorted alphabetically, e.g. `midLine_V_VD_c.Cl_c.K_cm.Cl_cm.K.xy`). `plotProfiles.py` assembles the half cell of the paper from the gap and the anode: `c = (c.K + c.Cl)/2`, counter-ion `cm.Cl`.
The sampling line must not lie on a processor boundary (`x = 62.51 mm` instead of 62.5 mm for a 4-way split).
Plots use the paper's sign of phi (negative while charging) and the paper's times (discharge: 14 + time after the short circuit); `y_refine 2` in `system/myvars.h` refines the cells in y only.

### Writing and speed

A time directory is written every 30 min of wall-clock time for `./Allrun -resume` (`writeControl
clockTime`, `purgeWrite 2` in `controlDict`; the original `writeControl timeStep` is kept as a
comment); cdiFoam writes the end time itself, which the discharge restart needs.
Profiles (`sample*`) and the integral diagnostics (`cdiDiagnostics`) are independent of that.
`Allrun.pre` runs `splitMeshRegions` and then `renumberMesh -allRegions -overwrite`, i.e. before any decomposition. The full cell has about twice the cells of the former half cell: lower `no_x_inlet_outlet` in `system/myvars.h` for a quick test.

### External resistor (`Rc > 0`)

`V_cell = V_ext - I Rc` is solved inside the outer iteration by a Newton step on the electrode potentials (one sensitivity of V per terminal) with the second equation `I_+ + I_- = 0` of the isolated cell.
Sanity values for `Rc = 4.7 ohm`, 1 V: right after the start `phiE` = (`phi_+ - phi_-`)/2 is about 0.1-0.3 V (not 0.5) and the current at most about 1 V / (Rc + gap resistance) = 0.15 A.
The solver log prints `phiE` and `I` per time step and, on a second line, the potentials and currents of the two electrodes (`phi_+ = -phi_-` for this cell).
