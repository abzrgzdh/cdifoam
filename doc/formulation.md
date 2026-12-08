# Formulation of cdiFoam and its interfaces

cdiFoam solves the transport of **any number of ionic species** in **any number of coupled
regions** of three types (spacer, electrode; membrane is planned). What differs between
cases and models is behind run-time selectable interfaces or in dictionaries; the solver
itself does not know the species, their valences, the double layer or the circuit:

| what varies | where | interface |
|-------------|-------|-----------|
| species, valences `z_i`, diffusivities `D_i`, reference concentrations | `constant/electrolyteProperties` | `electrolyte` |
| regions and their type (`spacer`, `electrode`, `membrane`) | `constant/regionProperties`, meshes `constant/<region>/polyMesh` | `cdiRegion` (solver) |
| porosity, `D_e/D`, microporosity of a region | `constant/<region>/porousProperties` | `regionCoefficients` (fields `eps`, `mic`, `Df`) |
| how the micropores / double layers store ions and charge | `constant/<region>/edlProperties` | `edlModel` |
| how the potentials of the electrodes are set | `constant/circuitProperties` | `externalCircuit` |
| the coupling of two regions at their interface | `0/<region>/<field>`, patches `<region>_to_<region>` | boundary condition `cdiCoupled` |
| the flow | `0/<region>/phi` (read) | none: a background field |

Not modelled: surface conduction and electro-osmotic flow in the pores, Faradaic reactions,
flow electrodes (FCDI). The flow does not depend on the ions.

## 0. Notation

That of Hemmatifar, Stadermann & Santiago, J. Phys. Chem. C 119 (2015) 24681 (their
sections 2.1, 2.2 and Table 1), generalised from `i = +-1` to any species `i`. The potential
`phi` of the paper is called `V` here (`phi` is the face flux in OpenFOAM).

| paper | code | meaning |
|-------|------|---------|
| `c_i`, `c_M,i` | `c.<i>` | concentration of the species `i` in the gap and in the macropores [mol/m3] |
| `c_m,i` | `cm.<i>` | concentration in the micropores (per micropore volume) [mol/m3] |
| `z_i`, `D_i`, `V_T` | `z`, `D`, `VT` | valence, free-solution diffusion coefficient, `kT/e` |
| `p_M`, `p_m` | `eps`, `mic` | macropore and micropore volume fractions |
| `D_e,i/D_i` | `diffusionRatio` | effective over free diffusivity of the macropores (the same for all species) |
| `p_M D_e/D` | `Df` | diffusivity factor: `Deff,i = Df D_i` (1 in the gap) |
| `phi` | `V` | ionic potential of the solution in the macropores [V] |
| `phi_e` | `phiS` | potential of the solid matrix of an electrode [V] |
| `dphi_D`, `dphi_m` | `VD`, `phiS - V - VD` | Donnan and micropore (Stern) potential drops |
| `mu_att,i` | `muAtt` | non-electrostatic adsorption energy [kT] |
| `C_m` | `Cm` | volumetric capacitance of the micropores [F/m3] |
| `2 q_m = c_m+ - c_m-` | `2 qm`, `qm = (1/2) sum_i z_i c_m,i` | net charge density of the micropores |
| `V_cell = 2 phi_e`, `V_ext`, `R_c`, `I_ext` | `phiS` of the terminals, `Vext`, `Rc`, `I` | circuit |

## Region types

| type | what it is | models |
|------|------------|--------|
| `spacer` | free liquid between the electrodes; `eps = 1` if open, `eps < 1` and `D_e/D < 1` if porous | none (`mic = 0`) |
| `electrode` | porous conductor: macropores carry the ions, micropores store ions and charge | `edlModel`, a terminal of the circuit |
| `membrane` | ion-exchange membrane (*not implemented yet*) | fixed charge, Donnan interfaces |

**A spacer that is partly porous** is two spacer regions with different `porousProperties`
(split by cellZones); `cdiCoupled` couples them as any pair of regions (flux continuity with
the two `Df`), and `phi` (the superficial flux of the background flow) is continuous across
their interface.

**A membrane is not a spacer or an electrode with other numbers.** Inside it the same
transport equations hold (`(S_i)` with the porosity and diffusivity of the membrane, `mic = 0`,
no circuit), but (1) the fixed charge `X` of the membrane enters the electroneutrality,
`sum_i z_i c_i + X = 0` (so `neutralise` needs `X`, and the initial state is the Donnan
equilibrium), and (2) at an interface with a solution the concentrations and the potential
jump by the Donnan equilibrium, `c_i^mem = c_i^sol exp(-z_i dphi_D/V_T + mu_att,i)` with `dphi_D` from
the electroneutrality of the membrane: the continuity that `cdiCoupled` enforces is replaced by
a partition (concentration jump) and a potential jump, with the flux still continuous. The
micropore closure of an electrode is the same Donnan equilibrium, only inside one cell instead
of across an interface. The membrane will therefore be a region type with `fixedCharge` in its
`porousProperties` and a Donnan interface condition derived from `cdiCoupled`.

## 1. The equations

In every region (`eps = 1`, `mic = 0` in a free liquid; `u = 0` in the macropores of an
electrode unless a flow is read), for **every species `i`** (Hemmatifar Eq. 5)

```
eps dc_i/dt + div(u c_i) - div( Deff,i ( grad c_i + z_i c_i grad V / V_T ) ) = - mic dc_m,i/dt        (S_i)
```

with the micropore concentrations from the double-layer closure of the electrode
(section 3). The macropores and the gap are electroneutral, `sum_i z_i c_i = 0`; summing
`z_i (S_i)` gives the conservation of the ionic charge, which determines `V`
(Hemmatifar Eq. 7 generalised):

```
div( kappa grad V ) = V_T [ mic d(2 q_m)/dt - div( sum_i z_i Deff,i grad c_i ) ],   kappa = sum_i z_i^2 Deff,i c_i   (P)
```

For a binary symmetric electrolyte with equal diffusivities the second term vanishes and
`(P)` is Eq. 7 with `kappa = 2 Deff c`; `(S_+) + (S_-)` is the salt equation (Eq. 6). The
charge balance `(P)` of an electrolyte of unequal diffusivities contains the diffusion
potential (the divergence of the diffusion current). In the solver all `N` species equations
are solved (no species is eliminated by electroneutrality) and `(P)` gives `V`.

**Electroneutrality.** The species equations are solved one by one, so truncation errors
would let `sum_i z_i c_i` drift. After every solve, the concentrations of a cell are scaled
(`electrolyte::neutralise`): all cations by one factor, all anions by another, such that the
charge of the cations equals that of the anions (their mean). For a binary symmetric
electrolyte the correction is the average of the two concentrations; it is zero at
convergence up to the drift of the iteration.

### Interfaces of regions

At the interface of two regions the concentration of every species and the potential are
continuous, and the flux of every species and the current are continuous (Hemmatifar
BC (5), (6): `p_M D_e dc/dy|e = D dc/dy|s`). On a mapped patch pair the boundary condition
`cdiCoupled` sets, for `x = c_i, V` (and the sensitivities of `V`) with `K = Df delta` (`delta`
the inverse distance of the cell centre from the face),

```
x_f = (K x_P + K_nbr x_nbr) / (K + K_nbr)
```

as a mixed condition (reference value: the neighbour cell, value fraction `K_nbr/(K+K_nbr)`).
Because `Deff,i = Df D_i` has the same ratio between two regions for all species, the
diffusion, conduction and migration fluxes of both sides are proportional to the same
harmonic conductance `K K_nbr/(K+K_nbr)` and are continuous for every species (also the
migration flux `phiTot`, which is evaluated with the snGrad of the boundary condition).
The regions are coupled through the outer iteration (section 2). Ion-exchange membranes
(a Donnan jump of `c_i` and `V` at their interfaces) will be further boundary conditions of
this kind; the species of a membrane would carry the fixed charge in their electroneutrality.

### Flow

`phi` (superficial face flux) is read from `<time>/<region>/phi` if present, zero otherwise
(`initializeVelocity -region gap` writes the Poiseuille flow of a flow-between cell). It is
the only flow data: the flow of a flow-through cell comes from a porous incompressible
solver; `phi` of the two sides of an interface must be equal and opposite.

## 2. Time discretisation and the outer loop

Euler implicit, fully coupled over all regions: an outer (Picard) iteration inside each time
step with no under-relaxation (global `system/fvSolution`, `CDI { nOuter outerTol andersonDepth }`).
One outer iteration:

1. in every region: `edl.correct()`, then `(P)` linearised in `V`
   (`a = V_T mic d(2 q_m)/dV / dt`; `-div(kappa grad V) + a V = -V_T mic dSigma/dt + a V^k + V_T div(sum z_i Deff,i grad c_i)`);
2. the circuit (section 4): Newton step for the potentials of the electrodes;
3. in every region: `edl.correct()`, then `(S_i)` for every species, linearised in `c_i` with
   `dcmdc_i` (the derivative of `c_m,i` for a common scaling of all macropore
   concentrations, divided by `c_i`; it keeps the electroneutral direction):
   `(eps + mic dcmdc_i) dc_i/dt + div(phiTot_i c_i) - div(Deff,i grad c_i) = -mic ((c_m,i - c_m,i^old) - dcmdc_i (c_i - c_i^old))/dt`,
   where `phiTot_i = phi - (z_i Deff,i / V_T) snGrad(V) |S|` is the flux of the flow plus the
   migration flux; then the electroneutrality correction;
4. residual and Anderson acceleration of `(V, c_i)` of all regions.

The storage terms use differences of the stored quantities, so ions and charge are conserved
in the storage terms for any `dcmdc`. The coupling between the species through the double
layer (and of the regions through the interfaces) is lagged inside the loop.

## 3. `edlModel`: the double layer

Contract (see `src/cdiModels/edlModel/edlModel.H`): from the macropore concentrations `c_i`,
the ionic potential `V` and the potential `phiS` of the electrode, in all cells of the region,
`correct()` provides the fields (registered in the mesh of the region)

| field | meaning |
|-------|---------|
| `cm.<i>` (`cmOld.<i>`) | micropore concentrations (previous time level) |
| `dcmdc.<i>` | `dc_m,i/dc_i` for a common scaling of the concentrations, `/c_i` [-] |
| `qm` | `(1/2) sum_i z_i c_m,i` |
| `dqmdV` | `dq_m/dV` at fixed `c` [mol/(m3 V)] |
| `cm0.<i>` | micropore concentrations of the uncharged electrode at the reference concentrations (the zero of the stored-ion diagnostics) |

The closure may depend on `phiS` and `V` only through `phiS - V`. A model also provides
`potentialDrop(cell)` (`phiS - V` of the stored state, to rebuild `V` on restart) and
`uncharged()`.

### `modifiedDonnan` (Hemmatifar 2015, Biesheuvel 2012)

```
c_m,i = c_i exp(-z_i x + mu_att,i),   x = dphi_D / V_T
(phi_S - V) / V_T = x - kappa sum_i z_i c_m,i,       kappa = F / (C_m V_T)      (Hemmatifar Eqs. 1, 2, 8)
```

`g(x) = x - kappa sum_i z_i c_i exp(mu_i - z_i x) - (phi_S - V)/V_T` is strictly increasing,
so the root is unique (damped Newton per cell, warm-started from `VD`). With
`S2 = sum_i z_i^2 c_m,i` and `g' = 1 + kappa S2`:

```
dq_m/dV|c = S2 / (2 V_T g'),      dcmdc_i = (c_m,i / c_i) (1 - z_i kappa (2 q_m) / g')
```

(for `z = +-1`, equal `mu_att`: Eq. 13 and the `dw/dc` of the single-salt form;
`mu_att` is one value or one per species). Different valences, asymmetric electrolytes and
different `mu_att` need no change of the solver.

## 4. `externalCircuit`: the circuit

The electrodes are equipotential regions; the circuit connects some of them (its terminals)
and is one equation per terminal, `R_k(phi, I, t) = 0`, between the potentials `phi_k` of the
terminals and the currents `I_k` into them (`I_k = dQ_k/dt`, `Q_k = -F int mic sum_i z_i c_m,i dV`).
`voltageSource` (positive and negative electrode regions, `Vext`, `Rc`):

```
R_1 = phi_+ - phi_- - (Vext - Rc I_+)      V_cell = Vext - Rc I   (Hemmatifar Eq. 16)
R_2 = I_+ + I_-                            the cell is isolated: fixes phi_+ + phi_- relative to the ionic potential
```

so that the cell does not have to be symmetric. The solver iterates it with Newton's method
(`(dR/dphi + dR/dI dI/dphi) dphi = -R`); `dI_k/dphi_l = W F sum mic d(2 q_m)/dV (delta_kl - s_l) A/dt` with the
sensitivities `s_l = dV/dphi_l` of the linearised `(P)`, `(-div(kappa grad) + a) s_l = a 1_l`
(one field `sens.<terminal>` per terminal, in every region), and after the step `V += sum_l s_l dphi_l`.
A fixed-point update of `phi` diverges (`I ~ Q/dt`).

`V = 0` at the inlet and the outlet fixes the reference of the ionic potential; `R_2` makes the
net current through them zero.

## 5. Dictionaries of the hemmatifar2015 case

| file | contents |
|------|----------|
| `constant/regionProperties` | `regions ( spacer (gap) electrode (anode cathode) membrane () )` |
| `constant/electrolyteProperties` | `VT`, `species { K {z D c0} Cl {z D c0} }` |
| `constant/cdiProperties` | `W`, `thickness`, `mtot`, `salt { Mw ionsPerUnit }`, `resetV`, `cMin` |
| `constant/<region>/porousProperties` | `porosity`, `diffusionRatio`, `microporosity` (Table 1) |
| `constant/<electrode>/edlProperties` | `doubleLayerModel modifiedDonnan; modifiedDonnanCoeffs { Cm muAtt }` |
| `constant/circuitProperties` | `externalCircuit voltageSource; voltageSourceCoeffs { positive negative Vext Rc }` |
| `system/fvSolution` (global) | `CDI { nOuter outerTol andersonDepth deltaTSchedule outerVerbose }` |
| `system/fvSchemes` (global) | only so that pre-processing of the default region (`checkMesh`, ...) can proceed |
| `system/<region>/fvSchemes, fvSolution, changeDictionaryDict` | schemes and linear solvers (`"c\..*"`, `V`) of the region; its boundary conditions |
| `0.orig/c.<i>, V, VD, U` | global initial fields (`".*" calculated`); `splitMeshRegions` splits them into `0/<region>/`, `changeDictionary -region` sets the boundary conditions (`cdiCoupled` on the interface patches `<region>_to_<region>`) |

The meshes are made as in the cht tutorials of OpenFOAM: `blockMesh` (cellZones `gap`, `anode`,
`cathode`), `restore0Dir`, `splitMeshRegions -cellZones -overwrite` (splits the fields too and
creates the interface patches `<region>_to_<region>`, `mappedWall`), `changeDictionary -region`
for the boundary conditions of every region (`Allrun.pre`).

## 6. Fields registered by the solver (read by the function objects)

In every region: `c.<i>`, `V`, `phi`, `eps`, `mic`, `Df`; in the electrodes also `phiS`,
`VD` (modifiedDonnan) and the fields of section 3. `cdiDiagnostics` takes `c.<i>`, `eps`,
`phi` and, in the electrodes, `mic`, `cm.<i>`, `cm0.<i>` from the registries of the regions.

Diagnostics (per mass `m_tot` of both electrodes, Hemmatifar Eqs. 21-24, `nu` ions per salt unit,
`M_w` its molar mass): `Gamma_vol = W M_w/(nu m_tot) sum_electrodes int mic sum_i (c_m,i - c_m,i^0) dA`,
`Gamma_out = W M_w/(nu m_tot) int Q sum_i (c0_i - c_out,i) dt`, `Gamma_inv` the change of the salt in
the macropores and the gap, `balance = Gamma_vol + Gamma_inv - Gamma_out`, `Sigma` the charge of
an electrode, `I_ext = d|Q|/dt`.
