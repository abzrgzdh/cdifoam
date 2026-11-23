/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | www.openfoam.com
    \\  /    A nd           |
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
    from constant/transportProperties, constant/electrochemicalProperties and
    system/fvSolution.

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


Info<< "Reading the field p\n" << endl;

// Electrical potential of the macropore
volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading the field pD\n" << endl;

// Donnan layer potential
volScalarField pD
(
    IOobject
    (
        "pD",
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

Info<< "Reading transportProperties: De, Pmi, and Pma\n" << endl;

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

// Diffusivity in electrode
dimensionedScalar De
(
    "De",
    dimViscosity,
    transportProperties
);


// Micro- and macro-pore porosity of the electrode
dimensionedScalar Pmi
(
    "Pmi",
    dimless,
    transportProperties
);

dimensionedScalar Pma
(
    "Pma",
    dimless,
    transportProperties
);

Info<< "Reading Electro-Chemical Properties: CapSt, VT, F\n" << endl;

IOdictionary electrochemicalProperties
(
    IOobject
    (
        "electrochemicalProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);


// Electrode voltage
dimensionedScalar EV
(
    "EV",
    dimElectricPotential,
    electrochemicalProperties
);

// Thermal voltage [V]
dimensionedScalar VT
(
    "VT",
    dimElectricPotential,
    electrochemicalProperties
);

// Non-electrostatic adsorption parameter [1]
dimensionedScalar Mu
(
    "Mu",
    dimless,
    electrochemicalProperties
);

// Stern layer (or microscopic) Capacitance  [F/m^3]
dimensionedScalar CapSt
(
    "CapSt",
    dimCapacitance / dimVolume,
    electrochemicalProperties
);

// TODO: use the one defined in src/physicoChemicalConstants.H
// Faraday Constant  [C/mol]
const dimensionedScalar F
(
    "F",
    dimElectricCharge / dimMoles,
    96485
);


// ---------------------------------------------------------------------------
// Optional entries (plain "key value;" in transportProperties)
// ---------------------------------------------------------------------------

// External (contact) resistance [ohm]
const scalar Rc = transportProperties.lookupOrDefault<scalar>("Rc", 0);

// Electrode width [m]
const scalar Wdepth = transportProperties.lookupOrDefault<scalar>("W", 0.02);

// z-extent of the 2D mesh [m]
const scalar thickness
    = transportProperties.lookupOrDefault<scalar>("thickness", 2e-4);

// Inlet concentration [mol/m3]
const scalar c0 = transportProperties.lookupOrDefault<scalar>("c0", 20);

const bool resetP
    = transportProperties.lookupOrDefault<bool>("resetP", false);

// TODO: derive from solutionControl class (similar to simpleControl)
const dictionary& cdiDict
    = mesh.solutionDict().subOrEmptyDict("CDI");
const label nOuter
    = cdiDict.lookupOrDefault<label>("nOuter", 30);
const scalar outerTol = cdiDict.lookupOrDefault<scalar>("outerTol", 1e-6);

// Time-step indices (runTime.timeIndex()) of which every outer iteration is
// printed to the log: diagnostics of the outer-loop convergence (empty = off)
const labelList outerVerbose
(
    cdiDict.lookupOrDefault<labelList>("outerVerbose", labelList())
);
const scalar cMin = 1e-9;

// beta = 2 F exp(Mu) / (C_m V_T)   [m3/mol]
const dimensionedScalar beta("beta", 2*F*Foam::exp(Mu)/(CapSt*VT));

// ---------------------------------------------------------------------------
// Regions from the cellZones created by blockMesh ("gap" and "electrode")
//
// Conservative form of the model equations:
//   eps dc/dt + conv - div(Deff grad c) = - p_m dw/dt
//   gap: eps = 1, Deff = D ;  electrode: eps = p_M, Deff = p_M De
// ---------------------------------------------------------------------------
const word electrodeZoneName
(
    transportProperties.lookupOrDefault<word>("electrodeZone", "electrode")
);

const label electrodeZoneID = mesh.cellZones().findZoneID(electrodeZoneName);

if (electrodeZoneID < 0)
{
    FatalErrorInFunction
        << "cellZone '" << electrodeZoneName << "' not found. Name the "
        << "electrode block in blockMeshDict, e.g." << nl
        << "    hex (...) electrode (nx ny nz) simpleGrading (1 1 1)" << nl
        << "Available zones: " << mesh.cellZones().names() << nl
        << exit(FatalError);
}

// Electrode cells (the per-cell closure only loops over these)
const labelList& electrodeCells = mesh.cellZones()[electrodeZoneID];

// 1 in the electrode, 0 in the gap; zeroGradient on all boundaries
volScalarField maskE
(
    IOobject
    (
        "maskE",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    mesh,
    dimensionedScalar("maskE", dimless, 0.0),
    zeroGradientFvPatchScalarField::typeName
);

for (const label celli : electrodeCells)
{
    maskE[celli] = 1;
}
maskE.correctBoundaryConditions();

// Diffusivity of the free solution in the gap [m2/s]
// (default 2 De, Hemmatifar: De/D = 0.5)
const dimensionedScalar D
(
    "D",
    dimViscosity,
    transportProperties.lookupOrDefault<scalar>("D", 2*De.value())
);

const dimensionedScalar one("one", dimless, 1.0);

volScalarField mic("mic", Pmi*maskE);  // micropore volume fraction
volScalarField eps("eps", one + (Pma - one)*maskE);  // storage factor
volScalarField Deff("Deff", D*(one - maskE) + Pma*De*maskE);  // [m2/s]

const scalarField cellArea(mesh.V()/thickness);  // m2 per 2D cell

// Closure fields
const dimensionSet dimConc(dimMoles/dimVolume);

auto makeField = [&](const word& name, const dimensionSet& dims)
{
    return volScalarField
    (
        IOobject
        (
            name,
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(name, dims, 0.0)
    );
};

// Micropore charge  -c e^mu sinh(x)  [mol/m3]
volScalarField q(makeField("q", dimConc));

// Micropore salt     c e^mu cosh(x)  [mol/m3]
volScalarField w(makeField("w", dimConc));

volScalarField qOld(makeField("qOld", dimConc));
volScalarField wOld(makeField("wOld", dimConc));

// dq/dp at fixed c
volScalarField dqdp(makeField("dqdp", dimConc/dimElectricPotential));

// dw/dc through the closure
volScalarField dwdc(makeField("dwdc", dimless));

// Restart-consistent potential: p from the stored double-layer state
//   p = phi_e - dphi_D - (2F/C_m) c e^mu sinh(dphi_D/V_T)
// For a fresh charge (pD = 0) this gives p = EV in the electrode.
if (resetP)
{
    Info<< "Resetting p from pD, c and EV" << endl;

    const scalar EVv = EV.value();
    const scalar VTv = VT.value();
    const scalar kappa = (2*F/CapSt).value()*Foam::exp(Mu).value();

    for (const label i : electrodeCells)
    {
        p[i] = EVv - pD[i] - kappa*c[i]*Foam::sinh(pD[i]/VTv);
    }
    p.correctBoundaryConditions();
}

// Sensitivity s = dp/dphiE of the linearised charge equation (external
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
    p
);
s.primitiveFieldRef() = 0;
