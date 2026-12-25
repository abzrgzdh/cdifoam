# hemmatifar2015

Flow-between CDI cell of Hemmatifar, Stadermann & Santiago, J. Phys. Chem. C 119 (2015) 24681:
100 x 20 mm electrodes (0.68 mm thick), 0.8 mm gap, 20 mM KCl, 0.42 mL/min, 1 V (VE = 0.5 V on the modelled half cell).
Table 1 of the paper is in `base/constant/`.

```
base/                  everything the runs share: 0.orig, constant, system and the scripts of one case
Allrun                 verification studies: runs a set of cases in a run directory (see below)
AllrunWithLogging      the same, with the output also in the run directory
Allclean               cleans base/ and removes all run directories
plotScripts/           plotResults.py, plotProfiles.py, mergeResults.py, studySummary.py, cdiResults.py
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

## Verification studies

`./Allrun` makes a run directory `run_<cpu>_<date>/`, copies `base/` to one case directory per level of a
study, changes the one parameter that the study varies, runs `base/Allrun` in each case, merges the
results of the stages and restarts of the case and prints a summary. The details (environment variables,
levels) are in the header of `Allrun`.

```
STUDY=outerTol ./Allrun                       # 1. outer tolerance 1e-3 ... 1e-9
STUDY=timeStep OUTER_TOL=1e-6 ./Allrun        # 2. time step: timeStepFactor 4 ... 0.25
STUDY=meshX    OUTER_TOL=1e-6 ./Allrun        # 3. cells in x only: xRefinement 0.25 ... 2
STUDY=meshY    OUTER_TOL=1e-6 X_REFINE=0.5 ./Allrun   # 4. cells in y only, at the x chosen in 3
STUDY=mesh     OUTER_TOL=1e-6 ./Allrun        # 5. both, refinementLevel 0.5 ... 2
PARALLEL=1 NUMBER_OF_SUBDOMAINS=8 STUDY=timeStep ./Allrun
STUDY=timeStep CHARGE_ONLY=1 T_CHARGE=1460 ./Allrun   # screening: charge to t* = 3
./Allrun run_<cpu>_<date>                     # continue an interrupted run directory
```

The studies are run one at a time and in this order: the iteration error must be small before the time step
and the mesh are studied, and the time step is fixed in seconds (it does not follow the mesh) so that a mesh
study shows only the spatial error. Pass the same `STUDY` and settings when continuing a run directory; cases
that are done are skipped and an interrupted case is resumed from its last checkpoint. A case with the same
parameters as an earlier case of the run (the baseline is part of every study) is not run again.
A case name (`meshX.0p25`) belongs to the settings it was made with: if a case of that name exists with other settings (e.g. the same `STUDY` and `LEVELS` but another `Y_REFINE`), the driver refuses to run it and does not touch it, so use another run directory for a study with other fixed settings. The driver checks the solver before it starts: `cdiFoam` must be in the `PATH` (source the environment of the repository first) and no source file of `applications/` or `src/` may be newer than the solver or the `libcdi*` libraries, otherwise it stops and asks for `./Allwmake`. It also stops if it finds more than one `cdiFoam` in the `PATH` or `libcdi*` in more than one directory (`FOAM_MODULE_PREFIX/lib`, `FOAM_USER_LIBBIN`, `LD_LIBRARY_PATH`), e.g. an old build or another worktree; use a new shell with only the environment of this repository. `ALLOW_STALE_BUILD=1` overrides these checks. Every process run of a case appends the solver checksum, build time and repository state to `<case>/build.info`, and `studySummary.py` warns if the cases of a study were run with different solver binaries and shows the last time of each case: a run ends exactly at its end time with the current `cdiControl`, so a case that ends at 1460.34 s instead of 1460 s was run with an older solver. `SET_ENTRIES="file:key=value;..."` sets entries of every case of the run (the file relative to the case; the entry must be a one-line `key value;` that appears once), e.g. 200 mM instead of 20 mM: `SET_ENTRIES="constant/transportProperties:c0=200;0.orig/c:internalField=uniform 200"`. It is part of `case.meta`, so a case name cannot be reused with other entries. Inputs taken from the reference paper (Rc, De, Cm, ...) are not meant to be changed this way. `./AllrunWithLogging` is the same with the output also stored in the run directory. Cases that failed are
reported at the end and tried again when the run directory is continued.

`plotScripts/studySummary.py RUN_DIR` prints, per study, the quantities of interest of each case (minimum of
c_out/c0 and its time, c_out/c0, Gamma and Sigma at t* = 1, 2, 5 and at the end of the charge, current at t* = 0.01, 0.05, 0.2 and 1,
discharge peak, position of the micropore front, starvation minimum), the difference to the reference case (the
finest or tightest; also for the whole outlet curve and the profiles across the cell), the number of time steps,
the steps that stopped at `nOuter` without converging and the wall-clock time. For the time-step and mesh
studies it adds the grid convergence index of Celik et al. (2008): observed order p, extrapolated value,
approximate relative error, GCI of the fine grid and the asymptotic-range check from the three finest cases.
It writes `summary.<study>.csv` and `gci.<study>.csv` in the run directory. `studySummary.py --selftest` and
`cdiResults.py --selftest` test the scripts on synthetic data.

`outerTol` is the change of c/c0 and V/VT between two outer iterations, not the error: the iteration error
is larger by the factor 1/(1 - rho) of the convergence rate rho of the iteration. Judge it by the difference
to the tightest case of the `outerTol` study, and look at "not converged" in the table: it must be zero.

`plotScripts/mergeResults.py CASE` writes `CASE/results/cdiDiagnostics.dat`: the diagnostics of the charge, the
discharge and every run resumed after an interruption as one time series (a resumed run supersedes the rows of
the interrupted one from its start time on; Gamma_out, which restarts from 0 in every run, is made continuous).

`plotScripts/compareCases.py CASE_A CASE_B [--tmax T]` compares two cases column by column (merged diagnostics) and profile by profile
(sample times that both have) and gives PASS or FAIL against a relative tolerance (`--rtol`, default 1e-9). Use it for two builds of
the solver (compare up to a few seconds before the end time), a serial and a decomposed run, or a restarted and an uninterrupted run.

