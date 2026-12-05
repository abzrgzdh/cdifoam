# cdifoam

OpenFOAM code for **capacitive deionization (CDI)**: a macroscopic porous-electrode model with
run-time selectable electric-double-layer (EDL) model and external circuit. The reference case is a
flow-between cell with modified-Donnan (mD) micropores, after

- A. Hemmatifar, M. Stadermann, J. G. Santiago, *Two-Dimensional Porous Electrode Model for Capacitive
  Deionization*, J. Phys. Chem. C **119** (2015) 24681. (reference model and validation data)
- J. Nordstrand, J. Dutta, *A new automated model brings stability to finite-element simulations of capacitive
  deionization*, Nano Select **3** (2022) 1021. (improved mD and the charge-dependent capacitance, `nordstrand2021`)
- P. M. Biesheuvel, M. Z. Bazant, *Nonlinear dynamics of capacitive charging and desalination by porous
  electrodes*, Phys. Rev. E **81** (2010) 031502. (theory, linear transmission-line test)

> Status: work in progress.
> The solver runs on the tutorial case and produce _good_ results;
> validation against the paper is under way.

## Model in short

Per cell of the top half of the cell (symmetry plane at `y = 0`):

| field | meaning |
|-------|---------|
| `c`   | salt concentration in the gap and electrode macropores [mol/m3] |
| `V`   | ionic potential of the solution [V] |
| `VD`  | state of the `modifiedDonnan` and `improvedModifiedDonnan` models: Donnan potential drop of the micropores [V] (electrode only) |

- The solver solves two unified equations, zone by zone (see [`doc/formulation.md`](doc/formulation.md)):
  salt `eps dc/dt + div(u c) - div(Deff grad c) = -mic dw/dt`, charge `div(Deff c grad V) = V_T mic dq/dt`
  (porosity-weighted, conservative zone interfaces). `eps`, `Deff`, `mic` come from `zones` in `constant/transportProperties`.
- The EDL closure (`q`, `w`, `dq/dV`, `dw/dc` from `c`, `V` and the electrode potential) is a run-time selectable `edlModel`
  (`constant/edlProperties`): `modifiedDonnan` (`phi_e - V = dphi_D + (2F/C_m) c e^mu sinh(dphi_D/V_T)`) and
  `improvedModifiedDonnan` (the attraction `mu = E/w` depends on the salt in the micropores, optionally `C_m = Cm0 + alpha q^2`).
- The external circuit is a run-time selectable `externalCircuit` (`constant/circuitProperties`; now `voltageSource`:
  `V_cell = Vext - Rc I`), one scalar equation `R(phiE, I, t) = 0` solved inside the outer iteration.
- Time stepping: fully coupled outer iteration per time step, no under-relaxation (see `CDI` in `fvSolution`).

Post-processing is done by function objects (library `cdiFunctionObjects`, called from `controlDict`):
`cdiDiagnostics` (flux-weighted outlet concentration, `Gamma(t)` [mg/g] from the micropore volume and from the outflow balance, `Sigma(t)` [C/g], current, global salt balance) and `cdiFields` (micropore counterion concentration).
The solver itself only solves the equations.

## Requirements

OpenFOAM **v2606** (openfoam.com), environment sourced.
Developed on macOS (Apple clang).

## Build

```sh
./Allwmake
```

builds the model library `cdiModels` and the function-object library into `$FOAM_USER_LIBBIN` and `initializeVelocity` and `cdiFoam` into `$FOAM_USER_APPBIN`.

## Run

```sh
cd tutorials/hemmatifar2015
./Allrun  # mesh, initialise, charge, discharge
./Allrun -parallel
./Allclean
```

See `tutorials/hemmatifar2015/README.md` for the settings.

## Layout

```
applications/
  solvers/cdiFoam/                        solver
  utilities/initializeVelocity/           plane-Poiseuille velocity + phi
src/cdiModels/                            library: transportCoefficients, edlModel (modifiedDonnan,
                                          improvedModifiedDonnan),
                                          externalCircuit (voltageSource)
src/functionObjects/cdiFunctionObjects/   cdiDiagnostics, cdiFields
doc/formulation.md                        the equations, the interfaces, the dictionaries
tutorials/hemmatifar2015/                 mD cell of Hemmatifar et al.: Allrun, Allrun.pre, Allrun.init, Allclean
tutorials/nordstrand2021/                 the same cell with the imD/SmD double layer
Allwmake
```

## Equilibrium check values (Hemmatifar Eqs. 18-20, 20 mM KCl, `Rc` irrelevant)

| VE [V] | V_cell [V] | Gamma_eq [mg/g] | Sigma_eq [C/g] |
|--------|------------|-----------------|----------------|
| 0.4    | 0.8        | about 8.4       | -              |
| 0.5    | 1.0        | about 11.5      | about 19       |

`Gamma` uses one electrode volume divided by the total dry mass of both electrodes (1.42 g), as in the paper.

## License

GPL-3.0-or-later, like OpenFOAM.
