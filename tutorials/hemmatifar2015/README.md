# hemmatifar2015

Flow-between CDI cell of Hemmatifar, Stadermann & Santiago, J. Phys. Chem. C 119 (2015) 24681:
100 x 20 mm electrodes (0.68 mm thick), 0.8 mm gap, 20 mM KCl, 0.42 mL/min, 1 V (VE = 0.5 V on the modelled half cell).
Table 1 of the paper is in `base/constant/`.

```
base/                  everything the runs share: 0.orig, constant, system and the scripts of one case
plotScripts/           plotResults.py, plotProfiles.py
reference/             digitised data of the paper
```

A single case runs in `base/`:

```
cd base
./Allrun              # mesh, init, charge (14.4 tau), discharge (until 28 tau)
./Allrun -parallel    # same, decomposed
./Allclean
```

Single steps: `base/Allrun.pre` (mesh), `base/Allrun.init` (fields).

`V_CHARGE` sets the external (cell) voltage `Vext` of the charge (default 1 V; formerly `EV_CHARGE`, the electrode potential `Vext/2`).
`Allrun` writes `Vext` to `base/constant/circuitProperties` for each stage and never reads it back; the charge value is restored on exit.

Regions are cellZones created in `blockMeshDict` (`gap`, `electrode`);
no region fields are needed.

Settings worth knowing:
- `base/system/caseParameters.H`: geometry (mm), mesh refinement (`refinementLevel` for x and y together, `xRefinement`, `yRefinement` for one direction), mean inlet speed (`Uavg`), the Courant number of the baseline mesh (`courantNumber`), `timeStepFactor` and the outer iteration (`maxOuterIterations`, `outerTolerance`, used by `CDI` in `system/fvSolution`). The active `deltaTSchedule` in `system/fvSolution` uses 1x, 2x and 4x multiples of the derived `initialDeltaT`. The time step is derived from the baseline mesh and does not follow the refinement factors (it did follow `refinementLevel` before), so mesh and time step are varied independently; `timeStepFactor = 1/refinementLevel` restores a constant Courant number.
- `base/constant/transportProperties`: `VT`, the `zones` (porosity, `Deff`, microporosity of `gap` and `electrode`, from Table 1 of the paper), `resetV`, geometry/mass for diagnostics.
- `base/constant/edlProperties`: electrode zone, `doubleLayerModel modifiedDonnan` and its `Cm`, `muAtt`.
- `base/constant/circuitProperties`: `externalCircuit voltageSource` with `Vext` and `Rc` (default 4.7 ohm, Table 1 of the paper, for the comparison with Fig. 4; 0 = ideal voltage source).
- `base/system/fvSolution`: `CDI { nOuter outerTol andersonDepth }` (depth 0
  switches the Anderson acceleration of the outer iteration off) and, optionally,
  `deltaTSchedule ((t dt) ...)` (piecewise constant time step, replaces
  `deltaT` of `controlDict`) and `outerVerbose (<time-step indices>)` to log
  every outer iteration of those steps. The step log line ends with the
  wall-clock time and `converged = 0/1` (`0`: the loop stopped at `nOuter`
  above `outerTol`).

Output (function objects of `libcdiFunctionObjects`, called from `base/system/controlDict`, parameters in `base/system/cdiDiagnostics` and `base/system/cdiFields`):
- `postProcessing/cdiDiagnostics/<startTime>/cdiDiagnostics.dat`: time, c_out/c0 (flux weighted and area averaged), Gamma_vol, Gamma_out, Gamma_inv [mg/g], Sigma [C/g], I [A], balance [mg/g].
  One directory per stage (charge, discharge), also in parallel runs.
- field `cmCounter` (micropore counterion concentration) at the write times.
  Check that `balance` (global salt balance) stays near zero.

Outer iterations and residuals per step are in the solver log (`outer iters = N, residual = R`).

## Checking the results

```
# from the case directory (base/ for a single case)
../plotScripts/plotResults.py  # figure + checks
../plotScripts/plotResults.py --log log.cdiFoam.adsorption --log log.cdiFoam.desorption  # + iteration statistics
../plotScripts/plotResults.py --save results.png --no-show
../plotScripts/plotResults.py --ref ../reference/hemmatifar2015_fig4_model.csv # overlay digitised paper data
```

The script prints PASS/FAIL for: finite values, global salt balance, single-step spikes of the current
(a diagnostic used a wrong time step), outer-iteration count, and the end of
the charge against the closed-form equilibrium (Hemmatifar Eqs. 18-20: for VE = 0.5 V `dphi_D = 53 mV`, `Gamma = 11.5 mg/g`, `Sigma = 19.2 C/g`, charge efficiency `tanh(x/2) = 0.775`).
Then repeat with `timeStepFactor` and `refinementLevel` (or `xRefinement`, `yRefinement`) changed one at a time.

Known behaviour with the default `outerTol 1e-4`: late in the charge, when the current has fallen below
about 1e-4 A, it shows small steps (3 to 15 %) at the time steps where the outer-iteration count drops
(the diagnostic current is a difference of the stored charge, so a convergence error of 1e-5 shows up in
it). `Gamma`, `Sigma`, the concentrations and the salt balance are not affected. Use `outerTol 1e-6` with
`nOuter 100` for a smooth current (slower).

### Profiles (Hemmatifar SI, Figs. S2, S4, S6)

```
../plotScripts/plotProfiles.py --save profiles.png  # plots + checks against the SI statements
```

Checked values (20 mM, 1 V): macropore starvation `c/c0 ~ 1e-3` at t* ~ 1; near-interface micropore counterion concentration ~30 at t* ~ 1 and 35 at equilibrium;
near-collector state pinned at `cm/c0 ~ 10` and `phi ~ 7 V_T` for t* = 1 ... 4;
macropore potential back to zero by t* ~ 8.
The profiles across the cell at x = L/2 are sampled during the run by the function object `sampleMidline` every 30 s of simulated time (`base/system/sampleMidline`, after `cdiFields`, which provides `cmCounter = w - q = c e^mu exp(dphi_D/V_T)`, valid while charging), also in parallel runs, into `postProcessing/sampleMidline/<time>/` (columns are named in the file name and sorted alphabetically, e.g. `midLine_V_VD_c_cmCounter.xy`).
The sampling line must not lie on a processor boundary (`x = 62.51 mm` instead of 62.5 mm for a 4-way split).
Plots use the paper's sign of phi (negative while charging) and the paper's times (discharge: 14 + time after the short circuit).

### Writing and speed

A time directory is written every 30 min of wall-clock time for `./Allrun -resume` (`writeControl
clockTime`, `purgeWrite 2` in `controlDict`; the original `writeControl timeStep` is kept as a
comment); cdiFoam writes the end time itself, which the discharge restart needs.
Profiles (`sampleMidline`) and the integral diagnostics (`cdiDiagnostics`) are independent of that.
`Allrun.pre` runs `renumberMesh -overwrite` after `blockMesh`, i.e. before any decomposition.

### External resistor (`Rc > 0`)

`V_cell = V_ext - I Rc` is solved inside the outer iteration by a Newton step on the electrode potential with the sensitivity of the linearised V equation.
Sanity values for `Rc = 4.7 ohm`, 1 V: right after the start `phiE` is about 0.1-0.3 V (not 0.5) and the current at most about 1 V / (Rc + gap resistance) = 0.15 A.
The solver log prints `phiE` and `I` per time step.
