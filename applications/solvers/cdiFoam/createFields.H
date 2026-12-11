/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

    OpenFOAM is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    OpenFOAM is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Description
    Fields and case properties of cdiFoam, read from the time directory and
    from constant/transportProperties, constant/edlProperties,
    constant/circuitProperties and system/fvSolution.

\*---------------------------------------------------------------------------*/

Info<< "Reading the field c\n" << endl;

// Concentration of ions in the electrode
volScalarField c
(
    IOobject
    (
        "c",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);


Info<< "Reading the field V\n" << endl;

// Electrical potential of the macropore
volScalarField V
(
    IOobject
    (
        "V",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading velocity vector U\n" << endl;

volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading/calculating face flux field phi\n" << endl;

surfaceScalarField phi
(
    IOobject
    (
        "phi",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    fvc::flux(U)
);

Info<< "Reading transportProperties\n" << endl;

IOdictionary transportProperties
(
    IOobject
    (
        "transportProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

// Thermal voltage kT/e [V]
const dimensionedScalar VT
(
    "VT",
    dimElectricPotential,
    transportProperties
);

// Faraday constant [C/mol] (OpenFOAM physicoChemical constants)
const dimensionedScalar F(constant::physicoChemical::F);


// ---------------------------------------------------------------------------
// Optional entries (plain "key value;" in transportProperties)
// ---------------------------------------------------------------------------

// Electrode width [m]
const scalar Wdepth = transportProperties.lookupOrDefault<scalar>("W", 0.02);

// z-extent of the 2D mesh [m]
const scalar thickness
    = transportProperties.lookupOrDefault<scalar>("thickness", 2e-4);

// Inlet (reference) concentration [mol/m3]
const scalar c0 = transportProperties.lookupOrDefault<scalar>("c0", 20);

const bool resetV
    = transportProperties.lookupOrDefault<bool>("resetV", false);

// Lower bound of the concentration in the closure and after the c solve
const scalar cMin = 1e-9;

const scalarField cellArea(mesh.V()/thickness);  // m2 per 2D cell


// ---------------------------------------------------------------------------
// Coefficients of the unified equations, zone by zone
//
//   eps dc/dt + div(u c) - div(Deff grad c) = -mic dw/dt
//   div(Deff c grad V) = V_T mic dq/dt
//
// (doc/formulation.md). The zone in which the double-layer closure is solved
// is named in edlProperties.
// ---------------------------------------------------------------------------

Info<< "Reading edlProperties\n" << endl;

IOdictionary edlProperties
(
    IOobject
    (
        "edlProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

const word electrodeZoneName(edlProperties.get<word>("electrodeZone"));

const transportCoefficients coeffs
(
    mesh,
    transportProperties.subDict("zones"),
    electrodeZoneName
);

const volScalarField& eps = coeffs.eps();      // storage factor
const volScalarField& mic = coeffs.mic();      // micropore volume fraction
const volScalarField& Deff = coeffs.Deff();    // [m2/s]

// Electrode cells (the per-cell closure only loops over these)
const labelList& electrodeCells = coeffs.electrodeCells();


// ---------------------------------------------------------------------------
// External circuit and potential of the solid matrix
// ---------------------------------------------------------------------------

Info<< "Reading circuitProperties\n" << endl;

IOdictionary circuitProperties
(
    IOobject
    (
        "circuitProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

autoPtr<externalCircuit> circuitPtr(externalCircuit::New(circuitProperties));
const externalCircuit& circuit = circuitPtr();

// Potential of the (equipotential) electrode matrix, nonzero in the
// electrode cells only
volScalarField phiS
(
    IOobject
    (
        "phiS",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("phiS", dimElectricPotential, 0.0)
);

// Electrode potential [V]: changes only if the circuit is coupled to the
// current
scalar phiE = 0;

auto setPhiE = [&](const scalar value)
{
    phiE = value;

    for (const label celli : electrodeCells)
    {
        phiS[celli] = value;
    }
};

setPhiE(circuit.phiE(runTime.value()));


// ---------------------------------------------------------------------------
// Electric-double-layer closure: q, w, dq/dV, dw/dc from c, V and phiS
// ---------------------------------------------------------------------------

const edlContext edlCtx{mesh, c, V, phiS, electrodeCells, VT, c0, cMin};

autoPtr<edlModel> edlPtr(edlModel::New(edlProperties, edlCtx));
edlModel& edl = edlPtr();

const volScalarField& q = edl.q();        // micropore charge [mol/m3]
const volScalarField& w = edl.w();        // micropore salt [mol/m3]
const volScalarField& qOld = edl.qOld();
const volScalarField& wOld = edl.wOld();
const volScalarField& dqdV = edl.dqdV();  // dq/dV at fixed c
const volScalarField& dwdc = edl.dwdc();  // dw/dc at fixed V


// Restart-consistent potential: V from the stored double-layer state,
//   V = phiE - potentialDrop
// For a fresh charge (zero stored charge) this gives V = phiE in the
// electrode.
if (resetV)
{
    Info<< "Resetting V from the stored double-layer state, c and phiE"
        << endl;

    for (const label i : electrodeCells)
    {
        V[i] = phiE - edl.potentialDrop(i);
    }
    V.correctBoundaryConditions();
}

// Sensitivity s = dV/dphiE of the linearised charge equation (external
// circuit). Kept between outer iterations: it changes slowly, so it is only
// refined.
volScalarField s
(
    IOobject
    (
        "s",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    V
);
s.primitiveFieldRef() = 0;
