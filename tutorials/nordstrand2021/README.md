# nordstrand2021

Flow-between CDI cell of Hemmatifar, Stadermann & Santiago, J. Phys. Chem. C **119** (2015) 24681
(100 x 20 mm electrodes, 0.68 mm thick, 0.8 mm gap, 20 mM KCl, 0.42 mL/min, `Rc` = 4.7 ohm), with the
**improved modified Donnan** micropores and the charge-dependent capacitance (SmD) of
J. Nordstrand, J. Dutta, *A new automated model brings stability to finite-element simulations of
capacitive deionization*, Nano Select **3** (2022) 1021. Mesh, flow, zones, circuit and scripts are those of
`../hemmatifar2015`; what differs is `constant/edlProperties` (`doubleLayerModel improvedModifiedDonnan`)
and the microporosity entries of `constant/transportProperties`.

```
./Allrun              # mesh, init, charge (14.4 tau = 7010 s), discharge (until 28 tau)
./Allrun -parallel    # same, decomposed
V_CHARGE=0.6 ./Allrun # other cell voltage (0.4, 0.6, 0.8, 1.0 V in the paper); use one case copy per voltage
FLOW=porousElectrode ./Allrun -parallel   # background flow from a porous flow solve (below)
./Allclean
```

## Model and parameters

    w = c exp(E/w) cosh(x),   q = -w tanh(x),   x = dphi_D/V_T
    phi_S - V = V_T x + (2F/C_m)(-q),   C_m = Cm0 + alpha q^2

| entry (`edlProperties`) | value | paper |
|---|---|---|
| `Cm0` | 146e6 F/m3 | Table 1, SmD |
| `E` | 10 mol/m3 | Table 1, SmD (image-force energy) |
| `alpha` | 278 F m3/mol2 (= F/(m3 mM2)) | Table 1, SmD; `alpha 0` is the imD model with a constant capacitance |
| `pm` (`transportProperties`) | 0.3 | Table 1, SmD |

Two things to know about `pm`:

- Table 1 lists `pm` = 0.3 for SmD, and these three numbers belong to it: the equilibrium charge and adsorption
  fix `Cm0`, `E`, `alpha` for a given `pm` (the charge per micropore volume scales with 1/`pm`). They reproduce
  Fig. 6 of the paper (see the check values below).
- The time-series fits of the paper use another `pm` (0.55 in its Fig. 7, from the 0.4 V effluent only; the value of the
  multi-data fit of Fig. 8 is not given in the text). The matching `Cm0`, `E`, `alpha` for that `pm` are
  not in the paper (supplementary S2 describes the fitting). If you change `pm`, fit them again;
  `pM = pTot - pm` follows automatically (`pTot` = 0.7).

With `pm` = 0.3 the transport parameters equal those of `../hemmatifar2015`, so the run is the Hemmatifar cell with the
imD/SmD double layer: compare it with `../hemmatifar2015` (mD) and with the experiment.

## Equilibrium check values (20 mM KCl, uniform `c` = `c0`, `phi_S - V` = Vext/2)

Solved with the equations above, independently of the C++ code (`plotResults.py`):

| Vext [V] | Sigma_eq [C/g] | Gamma_eq [mg/g] |
|---|---|---|
| 0.4 | 6.0 | 3.5 |
| 0.6 | 10.1 | 6.6 |
| 0.8 | 15.1 | 10.5 |
| 1.0 | 22.2 | 15.9 |

At 1 V: `dphi_D` = 94.7 mV, micropore charge `q` = -400 mol/m3, charge efficiency 0.93. `Sigma_eq` agrees with the
charge curve of Fig. 6. The experimental charge of Fig. 7B at 120 min is about 21.5 C/g at 1 V, so the charge
of 2 h is not quite at equilibrium.

The closure is monotone for micropore charges below sqrt(`Cm0`/`alpha`) = 725 mol/m3 (about 1.2 V cell voltage with these
parameters); the solver warns once if a cell needs more.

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
equilibrium) and are listed in `constant/edlProperties`.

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

## Checking the results

```
./plotResults.py                                    # figure + checks against the equilibrium above
./plotResults.py --log log.cdiFoam.adsorption --log log.cdiFoam.desorption
./plotResults.py --ref reference/hemmatifar2015_fig4_experiment.csv --save results.png --no-show
```

`reference/hemmatifar2015_fig4_experiment.csv`: normalised effluent concentration of the experiment
(digitised from Hemmatifar et al., Fig. 4a; the data that Nordstrand & Dutta fit in their Figs. 7-8) against
t* = t De/Le^2, one column per cell voltage.

During the ion-starved period of the charge (`c` down to about 1e-3 `c0` near the collector) the outer iteration needs more
iterations than later in the charge; `nOuter 50` and `andersonDepth 5` are those of `../hemmatifar2015`. Check the number of
steps that reach `nOuter` in the log (`plotResults.py --log`).
