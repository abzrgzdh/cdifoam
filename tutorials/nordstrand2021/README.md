# nordstrand2021

Flow-between CDI cell of Hemmatifar, Stadermann & Santiago, J. Phys. Chem. C **119** (2015) 24681
(100 x 20 mm electrodes, 0.68 mm thick, 0.8 mm gap, 20 mM KCl, 0.42 mL/min, `Rc` = 4.7 ohm), with the
**improved modified Donnan** micropores and the charge-dependent capacitance (SmD) of
J. Nordstrand, J. Dutta, *A new automated model brings stability to finite-element simulations of
capacitive deionization*, Nano Select **3** (2022) 1021. Mesh, flow, zones, circuit and scripts are those of
`../hemmatifar2015`; what differs is `constant/edlProperties` (`doubleLayerModel improvedModifiedDonnan`)
and the microporosity entries of `constant/transportProperties`. With `PARAMS=table1` (`pm` 0.3) the transport parameters
equal those of `../hemmatifar2015`, so that run is the Hemmatifar cell with the imD/SmD double layer: compare it with
`../hemmatifar2015` (mD) and with the experiment.

```
./Allrun              # mesh, init, charge (14.4 tau = 7010 s), discharge (until 28 tau)
./Allrun -parallel    # same, decomposed
V_CHARGE=0.6 ./Allrun # other cell voltage (0.4, 0.6, 0.8, 1.0 V in the paper); use one case copy per voltage
PARAMS=table1 ./Allrun   # the electrode parameters of Table 1 of the paper instead (below)
FLOW=porousElectrode ./Allrun -parallel   # background flow from a porous flow solve (below)
./Allclean
```

## Model and parameters

    w = c exp(E/w) cosh(x),   q = -w tanh(x),   x = dphi_D/V_T
    phi_S - V = V_T x + (2F/C_m)(-q),   C_m = Cm0 + alpha q^2

| entry | delivered | `PARAMS=supp0575` | `PARAMS=table1` |
|---|---|---|---|
| `pm` (`transportProperties`) | 0.55 | 0.575 | 0.3 |
| `Cm0` (`edlProperties`) [F/m3] | 7.132e7 | 6.796e7 | 146e6 |
| `E` [mol/m3] (image-force energy) | 13.79 | 12.07 | 10 |
| `alpha` [F m3/mol2] (= F/(m3 mM2)); 0 is the imD model with a constant capacitance | 610.4 | 639 | 278 |

`pm`, `Cm0`, `E` and `alpha` belong together: the equilibrium charge and adsorption fix the last three for a given `pm` (the
charge per micropore volume scales with 1/`pm`), so change them together. `PARAMS` writes the four numbers into the dictionaries
at a fresh start of `./Allrun` (not with `-resume`); `pM = pTot - pm` follows (`pTot` = 0.7), and the electrode
diffusivity `pM De` with it.

### Where the numbers come from

Table 1 of the paper lists SmD with `pm` = 0.3, `Cm0` = 146, `E` = 10, `alpha` = 278. The Supplementary Information
(COMSOL models, MATLAB scripts and data) shows that these are **not the parameters of the paper's simulations**:

- The numbers of Table 1 are the ones stored in the COMSOL model files (`model_imD.mph`: `pm` 0.3, `E` 10.0924 mM,
  `C` 145.66 MF/m3, `alpha` 278.78, `w0` 28.50 mM), which every script overwrites before it solves.
- S-8 (`main.m`, the voltage sweep of Fig. 7) sets `pm = 0.55` and calls `getParsCOMSOL(pm)`, which fits `E`, `C` and
  `alpha` to the equilibrium data (`eqData.csv`) for that `pm`, then runs the model at 0.4, 0.6, 0.8 and 1 V.
- S-10 (the multi-voltage fit of Fig. 8) does the same inside `fminbnd` over `pm` in [0.2, 0.6] (`TolX` 1e-2); the
  trial values it saved (`pm_iterations.mat`) end at 0.575, so the optimum is about 0.57.
- The `pm` of 0.3 is the Hemmatifar value of the mD model. For imD/SmD the time-dependent data ask for about 0.55-0.575 (the caption of Fig. 7
  gives 0.55 as the value that the algorithm of Fig. 2 extracted from the 0.4 V effluent).

`./fitEquilibrium.py --method supp --pm 0.55` repeats the fit of `getParsCOMSOL.m` (their equilibrium data,
`reference/nordstrand2021_supp_equilibrium.csv`; the Donnan potential of each voltage is fixed by the measured charge, `E` by the
adsorption, `Cm0` and `alpha` by a least-squares line through `Cm` against `q^2`). It gives the delivered numbers; the plain
`./fitEquilibrium.py` fits `Sigma` and `Gamma` together by relative least squares and gives for `pm` = 0.55 `Cm0` 7.32e7, `E` 9.6,
`alpha` 528, with a better `Gamma` at 1 V (14.5) and a worse `Sigma` (21.6). The closure cannot follow the
data at every voltage whatever the parameters: their charge efficiency (0.63, 0.70, 0.89, 0.80) is not monotone.

The closure is monotone for micropore charges below sqrt(`Cm0`/`alpha`) = 342 mol/m3 (326 for `pm` 0.575), which it reaches at a cell
voltage of about 1.1 V; the solver warns once if a cell needs more. For Table 1 the limit is 725 mol/m3 (about 1.2 V).

## Equilibrium check values (20 mM KCl, uniform `c` = `c0`, `phi_S - V` = Vext/2)

Solved with the equations above, independently of the C++ code (`plotResults.py`):

| Vext [V] | Sigma_eq [C/g] | Gamma_eq [mg/g] | | Table 1: Sigma_eq | Gamma_eq | measured Sigma | Gamma |
|---|---|---|---|---|---|---|---|
| 0.4 | 6.1 | 2.7 | | 6.0 | 3.5 | 5.8 (0.393 V) | 2.8 |
| 0.6 | 9.9 | 5.4 | | 10.1 | 6.6 | 10.3 | 5.6 |
| 0.8 | 14.8 | 9.1 | | 15.1 | 10.5 | 14.9 | 10.2 |
| 1.0 | 22.5 | 15.0 | | 22.2 | 15.9 | 22.2 | 13.6 |

(left: the delivered set, `pm` 0.55; the measured values are the equilibrium data of the supplementary information).
At 1 V: `dphi_D` = 78.5 mV, micropore charge `q` = -221 mol/m3, charge efficiency 0.86 (Table 1: 94.7 mV, 400 mol/m3, 0.93; measured
0.80). `Sigma_eq` agrees with the charge curve of Fig. 6 for both sets, and the adsorption is 10 % (delivered) or 17 % (Table 1)
above the measured value at 1 V. The experimental charge of 2 h at 1 V is 21.6 C/g and the adsorption 13.2 mg/g, so the
charge of 2 h is not quite at equilibrium.

## Flow (`FLOW`, `flow/`)

cdiFoam only reads the velocity `U` and the face flux `phi` (the superficial, Darcy flux) of the time directory.
The environment variable `FLOW` selects how `Allrun.init` makes them:

| `FLOW` | background flow |
|---|---|
| `initializeVelocity` (default) | plane Poiseuille profile in the gap, no flow in the electrode (utility `initializeVelocity`) |
| `porousElectrode` | steady `porousSimpleFoam` solve (`flow/`): open spacer, porous electrode (`flow/constant/porosityProperties.electrode`, K = 1e-12 m2) |
| `porousSpacerElectrode` | `porousSimpleFoam`: porous spacer (K = 1e-9 m2) and porous electrode (K = 1e-12 m2), uniform inlet (`flow/constant/porosityProperties.spacerElectrode`) |
| `porousBlocked` | `porousSimpleFoam` with the electrode blocked (K = 1e-14 m2): reproduces `initializeVelocity`, a check of the flow solve |

```
FLOW=porousSpacerElectrode ./Allrun                 # serial
FLOW=porousSpacerElectrode ./Allrun -parallel       # flow solve and cdiFoam on system/decomposeParDict
./Allrun.pre && FLOW=porousBlocked ./flow/Allrun     # the flow solve alone, here the check of the solve
./flow/Allrun [-parallel]                           # alone, FLOW=porousElectrode by default
```

`flow/` is a case of its own on the same mesh (`flow/Allrun` copies `constant/polyMesh`, and `system/decomposeParDict` for
`-parallel`, so the cell order and the cellZones are those of cdiFoam and `U`, `phi` are copied as they are
into `0/`; `reconstructPar -latestTime` first if parallel). It solves the laminar steady flow with a Darcy sink
in the porous zones (`constant/porosityProperties.*`, one entry per cellZone, `d = 1/K` in 1/m2, K illustrative:
replace with measured values), `constant/turbulenceProperties` being `laminar`. The inlet is the fully developed
parabola of the cdiFoam case (open gap) or, for a porous spacer, a uniform velocity (`flow/0.orig/include/`); `midPlane` is a
slip wall. The solve stops when `residualControl` of `flow/system/fvSolution` is met (at most 6000 iterations); the
settings (relaxation 0.3/0.7, tolerances) are conservative first guesses.

`checkFlow.py` (run by `flow/Allrun`, writes `flow/flowCheck.txt`) compares the profile at x = L/2 with plane Poiseuille
flow and gives the flux fractions and the inlet/outlet fluxes. A 1D solution of the same discretisation predicts what to expect
(14 cells over the half gap, 24 over the electrode):

| | umax/(1.5 Uavg) | L2 error of u(y) | electrode flux / gap flux |
|---|---|---|---|
| `porousBlocked` (K = 1e-14 m2) | 0.966 | 4e-2 | 5e-7 |
| `porousElectrode` (K = 1e-12 m2) | 0.966 | 4e-2 | 5e-5 |
| `porousSpacerElectrode` | 0.70 | (not parabolic) | 2e-3 |

The 4 % come from the first electrode cell, which moves the no-slip wall by half a cell (14 um); they halve when
the mesh is twice as fine. So the porous solve is not identical to `initializeVelocity` even for a blocked
electrode, which keeps the exact parabola. In the porous modes the electrode takes a small share of the flux through
its interface with the gap: for the permeabilities of the table it changes the salt transport very little, so
compare a run with `initializeVelocity` first. The porosity of the zones for the salt (`zones` in
`constant/transportProperties`: `porosity`, `Deff`) is independent of the permeability: a porous spacer needs its
porosity and diffusivity there.

## First run with Table 1 (1 V, `FLOW=initializeVelocity`)

Charge to t* = 14.4 (7010 s) and discharge to t* = 28, `pm` = 0.3:

| | experiment (Hemmatifar Fig. 4a) | Hemmatifar mD (Fig. 4b) | imD/SmD, Table 1 |
|---|---|---|---|
| lowest effluent c/c0 | 0.37 (t* 0.55) | 0.31 (t* 0.85) | 0.19 (t* 0.60) |
| desorption peak c/c0 | 2.11 (t* 15.0) | 1.95 (t* 15.2) | 3.50 (t* 15.2) |
| salt removed, integral of (c/c0 - 1) dt* | 3.59 | 3.10 | 4.30 |
| salt released | 2.85 + a tail still at 1.04 | 3.16 | 4.33 |

`Sigma(14.4)` = 21.8 C/g and `Gamma` = 15.6 mg/g are those of the closure at equilibrium (22.2, 15.9), the salt balance is
1e-8 mg/g or better in the discharge, and the fields at the switch to the discharge are continuous. The offset is therefore
not numerical: the equilibrium parameters of Table 1 give `Sigma(V)` of Fig. 6 but too much adsorption, `Gamma` at 0.4, 0.6, 0.8,
1 V = 3.5, 6.6, 10.5, 15.9 mg/g against 2.9, 5.6, 10.3, 13.7 for the dots of that figure (charge efficiency
0.93 against 0.80 at 1 V), and more stored salt gives a lower minimum and a higher, narrower peak. The paper
also needs `pm` near 0.5 to match the lowest effluent concentration (its Fig. 5A: the model at `pm` 0.3 is below the experiment).
`./fitEquilibrium.py --pm 0.55` fits `E`, `Cm0` and `alpha` to equilibrium data (default: the digitised dots of Fig. 6,
`reference/nordstrand2021_fig6_dots.csv`; `--data` for your own) and prints the entries for the dictionaries; the
results for the dots are preliminary (the charge efficiency of the dots is not monotone, the 1 V point is probably not at
equilibrium); the sets that go with `pm` 0.55 are in "Model and parameters" above.

The current of the late charge showed a period-2 oscillation (7 % at t* = 14, outer iterations 3, 4, 3, 4 ...) from
`outerTol` 1e-4 measured against `V_T`. The remedy is the refinement of `system/fvSolution` (`stepTol`, `nRefine`:
`doc/formulation.md`, convergence of the outer iterations). A first version of it, a stopping criterion relative to
the change of the time step, made 75 % of the steps of a run reach `nOuter` 50 (43 iterations per step on average
against 11: 7.7 h for 18.8 % of the charge instead of about 2.3 h) and was replaced.

## Second run: the refit for pm = 0.3

`Cm0` 1.422e8, `E` 40.41, `alpha` 269.4, `pm` 0.3, run with the stopping criterion above (interrupted at t* = 2.7):

| | experiment | Table 1 | refit, pm 0.3 |
|---|---|---|---|
| lowest effluent c/c0 (1 V) | 0.372 (t* 0.55) | 0.186 (t* 0.60) | 0.213 (t* 0.65) |
| c/c0 at t* = 1.5 | about 0.45 | 0.409 | 0.425 |
| Gamma at t* = 1 [mg/g] | | 4.02 | 3.87 |

The refit of the equilibrium moves the lowest concentration only from 0.19 to 0.21: with `pm` = 0.3 it is the early
transient, not the equilibrium adsorption, that is too fast (at t* = 0.25 the effluent is 0.58 against 0.49 for Table 1,
the experiment is above both). The paper needs a larger `pm` for it (its Fig. 5A).

## Third run: Table 1, interrupted at 51.5 % of the charge, and what it shows

`pm` 0.3 with Table 1 (1 V), stopped at t* = 7.4 (3610 s). `plotResults.py` before this change printed two failures,
`Gamma_vol / Gamma_eq` = 0.78 and `Sigma / Sigma_eq` = 0.80 "at the end of the charge". They are not a defect of the
solver: the script judged any run that had passed half of the charge as a finished charge, and a cell that is half way
through its charge is below equilibrium (the salt balance, the current and the iteration counts passed). It now reports
a run that stopped early as such and does not compare it with the equilibrium.

What the run does show, against the measured second cycle of the supplementary information (the experimental `Gamma` is
computed from the effluent, so the model counterpart is `Gamma_out`, not `Gamma_vol`):

| t* | 0.6 | 1.2 | 2.5 | 3.7 | 4.9 | 6.2 | 7.4 |
|---|---|---|---|---|---|---|---|
| `Gamma_out` model / experiment | 1.81 | 1.32 | 1.22 | 1.16 | 1.15 | 1.16 | 1.16 |
| `Sigma` model / experiment | 1.05 | 0.93 | 0.89 | 0.90 | 0.94 | 0.97 | 1.01 |

and the lowest effluent concentration 0.186 c0 at t* = 0.60 against 0.369 at 0.61 (`Gamma_vol` is 12.5 mg/g, `Gamma_out`
11.5 and the experiment 9.9 at the end). The charge follows the experiment within 10 %. The adsorption is 16 %
above it from t* = 2 on, which is the excess of the Table 1 equilibrium (15.9 against 13.6 mg/g, 17 %), and the early
dip goes down to half the experimental concentration: the micropores take up the salt too fast with `pm` = 0.3 (pM = 0.4, so `pm/pM` = 0.75 against 3.7 for
`pm` = 0.55, and the diffusivity `pM De` of the electrode is 2.7 times larger). Both are what the change of parameter set
addresses (the full cycles below).

## Full cycles at 1 V: Table 1, an earlier refit, and the delivered set

Three full runs (charge 14.4 tau = 7010 s, discharge to 28 tau, 8 cores, 8 GB, 1.9 h for the last one: charge 1.53 h at 0.81 s per
step, discharge 0.37 h), against the measured second cycle and, for the effluent, the COMSOL solution of the supplementary
information (S-10, the last evaluation of the `pm` search, taken as `pm` = 0.575):

| | A: Table 1, `pm` 0.3 | B: refit, `pm` 0.55 (`Cm0` 7.32e7, `E` 9.6, `alpha` 528) | C: delivered, `pm` 0.55 | COMSOL (`pm` 0.575) | experiment |
|---|---|---|---|---|---|
| lowest `c_out/c0` (t*) | 0.186 (0.60) | 0.415 (0.54) | 0.428 (0.55) | 0.470 (0.53) | 0.369 (0.61) |
| `Gamma_out` at 0.5 h, 1 h, 2 h [mg/g] | 7.1, 11.5, 15.5 | 4.7, 7.3, 10.9 | 4.7, 7.3, 11.0 | 4.4, 6.9, 10.4 | 6.1, 9.9, 13.2 |
| `Sigma` at 0.5 h, 1 h, 2 h [C/g] | 12.4, 17.7, 21.8 | 9.7, 13.0, 17.5 | 10.0, 13.3, 17.8 | | 13.8, 17.6, 21.4 |
| `c_out/c0` at 7000 s | 0.953 | 0.876 | 0.875 | 0.879 | 0.933 |
| discharge maximum (s after the switch) | 3.50 (373) | 2.37 (261) | 2.39 (260) | 2.31 (267) | 2.11 (241) |

(`Gamma_out` and the experiment are effluent based; the 2 h column is at 7010 s for the runs and the end of the cumulative data,
7200 s, for the experiment.)

- **The code reproduces the COMSOL solution.** Run C against their effluent concentration: rms difference 0.014 over the charge
  (largest -0.043 at 460 s, where the dip is) and 0.022 over the discharge (largest +0.080 at 250 s, at the peak), with `pm` 0.55 against 0.575:
  the difference in `pm` alone moves the dip in this direction (Fig. 5A of the paper). `PARAMS=supp0575` removes it (below).
- **`pm` decides the dynamics, the equilibrium parameters hardly.** B and C differ in `E`, `Cm0` and `alpha` by up to 45 %
  and in no number of the table by more than 3 %, because at 1 V the cell is still far from equilibrium after 2 h
  (Gamma_vol/Gamma_eq 0.76, Sigma/Sigma_eq 0.79, and the COMSOL solution is at about 0.70): the charge is limited by the
  diffusion into the electrode and the filling of the micropores (`pM De` of the electrode is 1.4e-10 m2/s), not by the closure.
- **What neither `pm` reproduces is the experiment.** `pm` 0.3 has the right charge and a too large `Gamma`, a dip that goes down to half the
  experimental concentration and a discharge peak 1.7 times too high; `pm` 0.55 has the right peak (+13 %) and a dip 16 % too shallow, but the charge and the
  adsorption are 17 % below the experiment at 2 h and 25 % at 1 h. The COMSOL solution has the same shortfall (its
  `Gamma_out` at 2 h is 10.4 against 13.2), so it is a property of the model with these parameters and not of this
  implementation. At the equilibrium the closure is 10 % above the measured `Gamma` (15.0 against 13.6) while the cell
  reaches 76 % of it: both are in the delivered numbers, not defects of the run.
- **The plot of a run that is still in its discharge showed the equilibrium at 0 and no experiment.** `constant/circuitProperties`
  holds `Vext = 0` while the discharge runs, and `plotResults.py` took it as the voltage of the charge. It now takes the voltage
  of the charge from `log.cdiFoam.adsorption` (or `--log`, or `--VE`) when the dictionary holds 0.

### The same protocol as the supplementary information

Their charge lasts 7500 s (the voltage of `fitData.csv` switches at 7500 s), not the 14.4 tau of the case, and the
data end at 14400 s. For a comparison on the same terms, the parameters of `PARAMS=supp0575` (their `pm`) and their
protocol, one case copy per voltage:

    PARAMS=supp0575 T_CHARGE=7500 T_DISCHARGE=14400 V_CHARGE=1.0 ./Allrun -parallel      # also 0.4, 0.6, 0.8
    ./plotResults.py --log log.cdiFoam.adsorption --log log.cdiFoam.desorption

`plotResults.py` then prints the rms difference of the effluent concentration from their solution (`reference/
nordstrand2021_supp_model.csv`, the four voltages) over the charge and over the discharge, and the lowest value and the
discharge maximum of both, as `[INFO]`.

## Checking the results

```
./plotResults.py                                    # figure + checks; compares with the measured effluent, Gamma(t), Sigma(t)
./plotResults.py --log log.cdiFoam.adsorption --log log.cdiFoam.desorption
./plotResults.py --ref reference/hemmatifar2015_fig4_experiment.csv --save results.png --no-show
```

`plotResults.py` compares the end of the charge with the equilibrium of the closure only when the charge was run
to its end (`--t-charge`, 14.4 tau by default); a run that was stopped earlier is reported with the fraction of the charge it
reached and compared with the experiment instead (`[INFO]` lines: `Gamma_out`, `Sigma`, lowest effluent concentration; they
do not decide the `Overall` line). At the end of the charge the closure's equilibrium is a limit and a direction, not a target: a
cell must not be above it, and it is either at it or still charging (the last 5 % of the charge rise by more than 0.5 %); how far it has
got in 14.4 tau is kinetics. The experiment is `reference/nordstrand2021_supp_experiment.csv` (`--exp`, `--no-exp`):
effluent concentration, `Gamma(t)` and `Sigma(t)` of the second cycle at 0.4, 0.6, 0.8 and 1 V from the supplementary
information of the paper, every 20 s. The 2 h values of this cycle are close to, not equal to, the equilibrium dots of Fig. 6
(`Gamma` 13.2 against 13.6 mg/g at 1 V, 8.8 against 10.2 at 0.8 V).

`reference/hemmatifar2015_fig4_experiment.csv`: normalised effluent concentration of the experiment
(digitised from Hemmatifar et al., Fig. 4a; the data that Nordstrand & Dutta fit in their Figs. 7-8) against
t* = t De/Le^2, one column per cell voltage.

During the ion-starved period of the charge (`c` down to about 1e-3 `c0` near the collector) the outer iteration needs more
iterations than later in the charge; `nOuter 50` and `andersonDepth 5` are those of `../hemmatifar2015`. Check the number of
steps that reach `nOuter` in the log (`plotResults.py --log`).
