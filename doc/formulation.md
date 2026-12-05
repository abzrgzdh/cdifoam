# Formulation of cdiFoam and its interfaces

cdiFoam solves **one** pair of transport equations, in all zones of the mesh. What
differs between models and cases is behind two run-time selectable interfaces:

| what varies | where | interface |
|-------------|-------|-----------|
| porosities, diffusivity of the zones (gap, electrode, porous spacer, ...) | `constant/transportProperties` (`zones`) | `transportCoefficients` (fields `eps`, `mic`, `Deff`, `maskE`) |
| how the micropores / double layers store charge and salt | `constant/edlProperties` | `edlModel` |
| how the electrode potential is set | `constant/circuitProperties` | `externalCircuit` |
| the flow | `U`, `phi` (read) | none: a background field |

Assumed throughout: symmetric, binary, univalent electrolyte with equal diffusivities
(one salt concentration `c`, one ionic potential `V`); no Faradaic reactions; electrodes are
equipotential (`phiS` is one number, `phiE`); the flow is not affected by the ions.
Another electrolyte would be another solver.

## 1. The unified equations

Salt (all zones):

    eps dc/dt + div(u c) - div(Deff grad c) = - mic dw/dt                    (S)

Charge / ionic potential (all zones):

    div(Deff c grad V) = V_T mic dq/dt                                       (P)

with `c` the salt concentration of the macropores and gap [mol/m3], `V` the ionic potential [V],
`V_T = kT/e`, `u` the superficial velocity, and `q`, `w` the charge and the salt (sum of both ions)
stored in the micropores [mol per m3 of micropore volume], provided by the `edlModel`.
Equation (P) is the conservation of ionic charge, `div(sigma grad V) = (stored charge rate)` with
`sigma = F^2 (D+ + D-) c / (RT)` written in molar units; it uses the same `Deff` as (S).

### Coefficients

Per cell, from the zone the cell belongs to:

| coefficient | symbol | gap (free liquid) | electrode | porous spacer (3D cases) |
|-------------|--------|-------------------|-----------|--------------------------|
| `eps`  | storage factor of the salt | 1 | `p_M` (macroporosity) | `p_S` |
| `Deff` | effective diffusivity | `D` | `p_M D_e` (= `p_M D / tau`) | `p_S D / tau_S` (as given) |
| `mic`  | micropore volume fraction | 0 | `p_m` | 0 |

`maskE` is 1 in the electrode zone (the zone of the double-layer closure) and 0 elsewhere.
The piecewise definition is the same as the blended form with the mask `chi = maskE`:

    eps  = p_S + (p_M - p_S) chi            (p_S = 1 for a non-porous spacer)
    mic  = p_m chi
    Deff = D_S (1 - chi) + D_E chi          (D_S = D, D_E = p_M D_e)

The user states the three numbers per zone; how they were obtained (tortuosity, Bruggeman, ...)
is the business of the dictionary (`${{ $pM * $De }}` etc.).

### The two limits

*Gap* (`maskE = 0`): `eps = 1`, `mic = 0`, `Deff = D`:

    dc/dt + div(u c) - div(D grad c) = 0,        div(D c grad V) = 0

*Electrode* (`maskE = 1`, `u = 0`, i.e. no flow in the electrode):

    p_M dc/dt - div(p_M D_e grad c) = - p_m dw/dt,     div(p_M D_e c grad V) = V_T p_m dq/dt

which is Eqs. (9)-(10) of Hemmatifar et al. (2015), and Eqs. 9-10 of Nordstrand & Dutta (2022)
with `u_sup = p_M u`.

### Zone interfaces

Face values of `Deff` are interpolated harmonically, so the fluxes are continuous across a zone
interface: `Deff,e dc/dy|e = Deff,s dc/dy|s` and the same for `c grad V`; this is Hemmatifar's
`p_M D_e dc/dy|e = D dc/dy|s`. The storage terms are weighted cell by cell with `eps` and `mic`.

### Flow

`u` (face flux `phi`) is a given background field: at the ion concentrations of CDI it does not
depend on the ions, and the surface conduction (electro-osmosis) in the macropores is neglected. It
is read from the time directory; today `initializeVelocity` writes the plane Poiseuille profile
in the gap and zero in the electrode. The planned step is a porous steady (later transient) flow
solve in all zones, with a large resistance in the electrode for the flow-between cells and the real
porosities for the flow-through cells. The salt equation needs only `phi`, and it is the superficial
(Darcy) flux that must be passed, since (S) is written in `u_sup`.

## 2. Time discretisation and the outer loop

Euler implicit, fully coupled by an outer loop per time step (Picard with Anderson acceleration,
`CDI` in `fvSolution`). Per outer iteration:

1. `edl.correct()`: `q, w, dqdV, dwdc` from `c, V, phiS`
2. potential equation, linearised in `V`:
   `-div(Deff c grad V) + a V = -V_T mic (q - qOld)/dt + a V_old`, `a = V_T mic dqdV/dt`
3. if the circuit is coupled to the current: one Newton step on `phiE` (section 4)
4. `edl.correct()`, salt equation, linearised in `c`:
   `(eps + mic dwdc) dc/dt + div(u c) - div(Deff grad c) = -mic ((w - wOld) - dwdc (c - c_old))/dt`

Storage terms are differences of the stored quantities, so charge and salt are conserved exactly.

## 3. `edlModel`: the double layer

`src/cdiModels/edlModel`, selected with `doubleLayerModel` in `constant/edlProperties`:

    electrodeZone       electrode;
    doubleLayerModel    modifiedDonnan;
    modifiedDonnanCoeffs { Cm 150e6; muAtt 1.5; }

### Contract

In every cell of the electrode zone, given `c`, `V`, the solid potential `phiS` (set by the
circuit) and the internal state of the model, `correct()` provides

| output | meaning |
|--------|---------|
| `q`    | net charge in the micropores [mol/m3] (negative while charging) |
| `w`    | salt in the micropores [mol/m3] |
| `dqdV` | `dq/dV` at fixed `c` [mol/(m3 V)] |
| `dwdc` | `dw/dc` at fixed `V` [-] |

and the model provides, for the solver and the diagnostics,

| function | use |
|----------|-----|
| `potentialDrop(i)` | `phiS - V` in equilibrium with the stored state of cell `i`: restart (`V = phiE - drop`) and the upper bound of `phiE` |
| `uncharged(c)` | `w` of the uncharged electrode at concentration `c`: the reference of the stored-salt diagnostic (`Gamma_vol = 2 mic (w - w0)`, `w0 = uncharged(c0)`) |

Requirements on a model: the closure depends on the potentials only through `phiS - V` (so the
circuit iteration can shift `V` and `phiS` together, `dq/dphiS = -dq/dV`); `dqdV >= 0`;
the state it needs for a restart is a registered field it reads from and writes to the time
directories (`VD` for `modifiedDonnan`).

Everything else (parameters, state, the algebraic or ODE closure) is private to the model. The
model registers `q, w, qOld, wOld, dqdV, dwdc, w0`; the function objects take `q, w, w0` from the
registry (with `eps, mic, maskE`), so they do not know the model.

### `modifiedDonnan` (Hemmatifar et al. 2015)

    c_m,i = c exp(-z_i x + mu),   x = dphi_D / V_T
    q = -c e^mu sinh x,  w = c e^mu cosh x
    (phiS - V)/V_T = x + (2F / (C_m V_T)) c e^mu sinh x                     (damped Newton in x per cell)

### How the planned models fit the same contract

* *improved mD* (Biesheuvel et al. 2014; Nordstrand & Dutta 2022), `mu = E/w`, and the *SmD*
  capacitance `C_m = C_m0 + alpha q^2`: per cell the unknowns are `(x, w)`,
  `w = c e^{E/w} cosh x`, `r = (phiS - V)/V_T = x - 2 F q / (C_m V_T)` with
  `q = -c e^{E/w} sinh x`. A 2x2 Newton per cell gives `q, w`; `dqdV = -(1/V_T) dq/dr` and
  `dwdc` follow by implicit differentiation. State: `VD` (and `w` as warm start).
* *Gouy-Chapman-Stern* (non-overlapping double layers): `q` and `w` as the diffuse-layer charge and
  salt excess of the surface, with the Stern drop in the closure; the same four outputs.
* *Rate-limited sorption* (Salamat & Hidrovo 2020): `q` and `w` are states advanced in time with
  the Butler-Volmer-like exchange between macro- and micropores, implicitly per cell; `dqdV`
  and `dwdc` are then the derivatives of the implicit update (they contain `dt`).
  The state fields are the micropore concentrations.

## 4. `externalCircuit`: the circuit

`src/cdiModels/externalCircuit`, selected with `externalCircuit` in `constant/circuitProperties`.

The model is the half cell between the symmetry plane and one electrode: `V_cell = 2 phiE`, the
current `I` of the half cell is the cell current (`I = -W sum 2F mic dq/dt A`, positive while
charging). A circuit is one scalar equation

    R(phiE, I, t) = 0,        with dR/dphiE and dR/dI

solved with Newton's method inside the outer iteration. The sensitivity `dI/dphiE` is obtained from
the linearised potential equation (`(L + a) s = a`, `s = dV/dphiE`,
`dI/dphiE = W sum 2F mic dqdV (1 - s) A/dt`):

    dphiE = -R / (dR/dphiE + dR/dI dI/dphiE),     V += s dphiE

If the circuit does not depend on `I` (`coupled()` false) then `phiE(t)` is explicit and the
sensitivity is not computed.

| circuit | `R` | `dR/dphiE` | `dR/dI` | status |
|---------|-----|------------|---------|--------|
| `voltageSource`, `Rc > 0` | `phiE - (Vext - Rc I)/2` | 1 | `Rc/2` | implemented |
| `voltageSource`, `Rc = 0` | `phiE - Vext/2` | 1 | 0 (not coupled) | implemented |
| constant current `I0` | `I - I0` | 0 | 1 | planned |
| current source with resistance | `I - I0` with the voltage cut-off as stage logic | | | planned |

Stages (charge, discharge, cycles, pulsed operation) are time-dependent circuits: `phiE(t)` and
`residual(t, ...)` take the time for this reason.

### Where `Rc` lives

`Rc` is a parameter of the circuit, so it is in `voltageSourceCoeffs` of
`constant/circuitProperties`, next to `Vext` (the external **cell** voltage; the electrode
potential is `Vext/2`). The EDL model never sees the circuit and the circuit never sees the EDL
model: they meet only in the scalars `phiE` and `I`.

## 5. Dictionaries of the hemmatifar2015 case

| file | content |
|------|---------|
| `constant/transportProperties` | `VT`; `zones { gap {...} electrode {...} }` with `porosity`, `Deff`, `microporosity`; case options: `resetV`, `W`, `thickness`, `c0`, `mtot`, `Mw` |
| `constant/edlProperties` | `electrodeZone`, `doubleLayerModel`, `<model>Coeffs` |
| `constant/circuitProperties` | `externalCircuit`, `<circuit>Coeffs` |
| `system/fvSolution` | linear solvers, `CDI { nOuter outerTol andersonDepth ... }` |

Every cell must be in exactly one zone; the zone named in `edlProperties` must have a positive
`microporosity` and no other zone may have one.

## 6. Fields registered by the solver (read by the function objects)

`c`, `V`, `phi`, `phiS`, `eps`, `mic`, `Deff`, `maskE`, and from the EDL model `q`, `w`, `qOld`,
`wOld`, `dqdV`, `dwdc`, `w0`.
