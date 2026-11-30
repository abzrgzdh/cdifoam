# cdifoam

OpenFOAM code for **capacitive deionization (CDI)** in a flow-between cell:
a two-dimensional macroscopic porous-electrode model with modified-Donnan (mD) micropores, after

- A. Hemmatifar, M. Stadermann, J. G. Santiago, *Two-Dimensional Porous Electrode Model for Capacitive
  Deionization*, J. Phys. Chem. C **119** (2015) 24681. (reference model and validation data)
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
| `VD`  | Donnan potential drop of the micropores [V] (algebraic closure, in the electrode only) |

- Micropore closure: `phi_e - V = dphi_D + (2F/C_m) c e^mu sinh(dphi_D/V_T)`; stored charge `q = -c e^mu sinh(dphi_D/V_T)`, stored salt `w = c e^mu cosh(dphi_D/V_T)`.
- Charge balance `div(p_M De c grad V) = V_T p_m dq/dt`, salt balance `eps dc/dt + div(u c) - div(Deff grad c) = -p_m dw/dt` (porosity-weighted, conservative gap/electrode interface).
- Time stepping: fully coupled outer iteration per time step, no under-relaxation (see `CDI` in `fvSolution`).
- Optional external resistor `Rc` (`V_cell = V_ext - I Rc`).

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

builds the function-object library into `$FOAM_USER_LIBBIN` and `initializeVelocity` and `cdiFoam` into `$FOAM_USER_APPBIN`.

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
src/functionObjects/cdiFunctionObjects/   cdiDiagnostics, cdiFields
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
