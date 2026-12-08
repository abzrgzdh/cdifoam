# cdifoam

OpenFOAM code for **capacitive deionization (CDI)**: a macroscopic porous-electrode model with
run-time selectable electric-double-layer (EDL) model and external circuit. The reference case is a
flow-between cell with modified-Donnan (mD) micropores, after

- A. Hemmatifar, M. Stadermann, J. G. Santiago, *Two-Dimensional Porous Electrode Model for Capacitive
  Deionization*, J. Phys. Chem. C **119** (2015) 24681. (reference model and validation data)
- P. M. Biesheuvel, M. Z. Bazant, *Nonlinear dynamics of capacitive charging and desalination by porous
  electrodes*, Phys. Rev. E **81** (2010) 031502. (theory, linear transmission-line test)

> Status: work in progress.
> The solver runs on the tutorial case and produce _good_ results;
> validation against the paper is under way.

## Model in short

Several regions of three types (spacer, electrode, membrane), each its own mesh, coupled at their interfaces by the
boundary condition `cdiCoupled`. In every region and for every species `i` of the electrolyte:

| field | meaning |
|-------|---------|
| `c.<i>` | concentration of the species `i` in the gap and in the macropores [mol/m3] |
| `V`   | ionic potential of the solution [V] |
| `cm.<i>`, `VD`  | micropore concentrations and the state of the `modifiedDonnan` model (electrodes only) |

- The solver solves the unified equations (see [`doc/formulation.md`](doc/formulation.md)):
  ions `eps dc_i/dt + div(u c_i) - div(Deff,i (grad c_i + z_i c_i grad V/V_T)) = -mic dc_m,i/dt` for every species and the
  charge balance for `V` (any number of species, valences, diffusivities).
- The species are a run-time `electrolyte` (`constant/electrolyteProperties`), the regions are listed in
  `constant/regionProperties` with their coefficients in `constant/<region>/porousProperties`.
- The EDL closure (`c_m,i`, `dq_m/dV`, `dc_m,i/dc_i` from `c_i`, `V` and the electrode potential) is a run-time selectable `edlModel`
  of every electrode (`constant/<region>/edlProperties`; now `modifiedDonnan` for any valences and asymmetric electrolytes).
- The external circuit is a run-time selectable `externalCircuit` (`constant/circuitProperties`; now `voltageSource`
  between two electrodes: `V_cell = Vext - Rc I`, isolated cell) solved inside the outer iteration by Newton steps.
- Time stepping: fully coupled outer iteration per time step, no under-relaxation (see `CDI` in the global `system/fvSolution`).
- The flow is not solved: `phi` is read from the time directories (`initializeVelocity` writes a Poiseuille flow).

Post-processing is done by the function object `cdiDiagnostics` (library `cdiFunctionObjects`, called from `controlDict`):
flux-weighted outlet concentration, `Gamma(t)` [mg/g] from the micropore volume and from the outflow balance, `Sigma(t)` [C/g], current, global salt balance.
The solver itself only solves the equations.

Not modelled: surface conduction / electro-osmotic flow in the pores, Faradaic reactions, flow electrodes (FCDI).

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
  utilities/initializeVelocity/           plane-Poiseuille velocity + phi of the gap region
src/cdiModels/                            library: electrolyte, regionCoefficients, cdiCoupled (boundary condition),
                                          edlModel (modifiedDonnan), externalCircuit (voltageSource)
src/functionObjects/cdiFunctionObjects/   cdiDiagnostics
doc/formulation.md                        the equations, the interfaces, the dictionaries
tutorials/hemmatifar2015/                 Allrun, Allrun.pre, Allrun.init, Allclean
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
