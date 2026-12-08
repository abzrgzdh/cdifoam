/*---------------------------------------------------------------------------*\
  =========                 |
  \      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \    /   O peration     | www.openfoam.com
    \  /    A nd           |
     \/     M anipulation  |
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
    Case properties of cdiFoam, the regions with their fields, and the
    circuit. Read from constant/cdiProperties, constant/electrolyteProperties,
    constant/regionProperties, constant/<region>/..., constant/circuitProperties
    and the time directories.

\*---------------------------------------------------------------------------*/

Info<< "Reading cdiProperties\n" << endl;

IOdictionary cdiProperties
(
    IOobject
    (
        "cdiProperties",
        runTime.constant(),
        runTime,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

// Electrode width [m]
const scalar Wdepth = cdiProperties.getOrDefault<scalar>("W", 0.02);

// z-extent of the 2D meshes [m]
const scalar thickness = cdiProperties.getOrDefault<scalar>("thickness", 2e-4);

// Restart: V from the stored double-layer state, c and the potentials
const bool resetV = cdiProperties.getOrDefault<bool>("resetV", false);

// Lower bound of the concentrations in the closure and after the c solve
const scalar cMin = cdiProperties.getOrDefault<scalar>("cMin", 1e-9);


Info<< "Reading electrolyteProperties\n" << endl;

IOdictionary electrolyteProperties
(
    IOobject
    (
        "electrolyteProperties",
        runTime.constant(),
        runTime,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

const electrolyte elec(electrolyteProperties);


Info<< "Reading circuitProperties\n" << endl;

IOdictionary circuitProperties
(
    IOobject
    (
        "circuitProperties",
        runTime.constant(),
        runTime,
        IOobject::MUST_READ_IF_MODIFIED,
        IOobject::NO_WRITE
    )
);

autoPtr<externalCircuit> circuitPtr(externalCircuit::New(circuitProperties));
const externalCircuit& circuit = circuitPtr();


// ---------------------------------------------------------------------------
// Regions: constant/regionProperties, by type (as chtMultiRegionFoam: fluid
// and solid regions)
//
//     regions
//     (
//         spacer     (gap)               free liquid, porous or not
//         electrode  (anode cathode)     porous, micropores, double layer
//         membrane   ()                  ion-exchange membranes (not yet)
//     );
//
// A spacer that is partly porous is two spacer regions with different
// porousProperties.
// ---------------------------------------------------------------------------

Info<< "Reading regionProperties\n" << endl;

PtrList<cdiRegion> regions;
{
    const regionProperties rp(runTime);

    const wordList spacerNames(rp.found("spacer") ? rp["spacer"] : wordList());
    const wordList membraneNames
    (
        rp.found("membrane") ? rp["membrane"] : wordList()
    );
    const wordList electrodeNames
    (
        rp.found("electrode") ? rp["electrode"] : wordList()
    );

    if (electrodeNames.empty())
    {
        FatalErrorInFunction
            << "constant/regionProperties has no electrode regions"
            << exit(FatalError);
    }

    if (!membraneNames.empty())
    {
        FatalErrorInFunction
            << "Membrane regions " << membraneNames << " are not "
            << "implemented yet: they need the fixed charge in the "
            << "electroneutrality and the Donnan jumps of c_i and V at "
            << "their interfaces (a boundary condition derived from "
            << "cdiCoupled). Use spacer and electrode regions."
            << exit(FatalError);
    }

    regions.setSize(spacerNames.size() + electrodeNames.size());

    Info<< "Transport coefficients (region: eps, D_e/D, Df, mic):" << endl;

    label regioni = 0;

    for (const word& name : spacerNames)
    {
        regions.set
        (
            regioni++,
            new cdiRegion(runTime, name, false, elec, thickness, cMin)
        );
    }

    for (const word& name : electrodeNames)
    {
        regions.set
        (
            regioni++,
            new cdiRegion(runTime, name, true, elec, thickness, cMin)
        );
    }
}

// Models and sensitivities, once all regions (and so all neighbours of the
// coupled boundary conditions) exist
for (cdiRegion& r : regions)
{
    r.createModel(elec, circuit.terminals(), cMin);
}

forAll(circuit.terminals(), k)
{
    label n = 0;
    for (const cdiRegion& r : regions)
    {
        if (r.terminal == k)
        {
            ++n;
        }
    }

    if (n != 1)
    {
        FatalIOErrorInFunction(circuitProperties)
            << "The terminal " << circuit.terminals()[k] << " of the circuit "
            << "is not one of the electrode regions "
            << (n ? "" : "(none of the regions has that name)")
            << exit(FatalIOError);
    }
}


// ---------------------------------------------------------------------------
// Potentials of the electrodes (terminals of the circuit): they change
// during the iteration, the circuit is coupled to the currents
// ---------------------------------------------------------------------------

List<scalar> phiT;
circuit.potentials(runTime.value(), phiT);

auto setPhiT = [&](const List<scalar>& phi)
{
    phiT = phi;

    for (cdiRegion& r : regions)
    {
        if (r.terminal >= 0)
        {
            r.setPhiS(phiT[r.terminal]);
        }
    }
};

setPhiT(phiT);

// Restart-consistent potential: V from the stored double-layer state,
//   V = phiS - potentialDrop
// For a fresh charge (zero stored charge) this gives V = phiS in the
// electrode.
if (resetV)
{
    Info<< "Resetting V from the stored double-layer state, c and the "
        << "electrode potentials" << endl;

    for (cdiRegion& r : regions)
    {
        if (r.electrode)
        {
            forAll(r.cellArea, celli)
            {
                r.V()[celli] =
                    r.phiS()[celli] - r.edl().potentialDrop(celli);
            }
            r.V().correctBoundaryConditions();
        }
    }
}


// ---------------------------------------------------------------------------
// Coefficient fields of the equations of a region
// ---------------------------------------------------------------------------

//- kappa = sum_i z_i^2 Deff,i c_i [mol/(m s)]
auto kappaOf = [&](const cdiRegion& r) -> tmp<volScalarField>
{
    const scalar Df = r.coeff->Df();

    tmp<volScalarField> tkappa
    (
        new volScalarField
        (
            IOobject
            (
                "kappa",
                runTime.timeName(),
                r.mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            r.mesh(),
            dimensionedScalar
            (
                "kappa",
                dimViscosity*dimMoles/dimVolume,
                0.0
            )
        )
    );

    forAll(elec.names(), i)
    {
        tkappa.ref() +=
            dimensionedScalar
            (
                "zzD",
                dimViscosity,
                sqr(elec.z(i))*elec.D(i)*Df
            )*r.c[i];
    }

    return tkappa;
};

//- a = V_T mic dsigma/dV/dt  [mol/(m3 s)], dsigma/dV = 2 dq_m/dV; 0 outside
//  the electrodes
auto aOf = [&](const cdiRegion& r) -> tmp<volScalarField>
{
    tmp<volScalarField> ta
    (
        new volScalarField
        (
            IOobject
            (
                "a",
                runTime.timeName(),
                r.mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            r.mesh(),
            dimensionedScalar("a", dimMoles/dimVolume/dimTime, 0.0)
        )
    );

    if (r.electrode)
    {
        ta.ref() =
            2*r.coeff->mic()*elec.VT()*r.edl().dqmdV()/runTime.deltaT();
    }

    return ta;
};

//- Change of the net micropore charge sum_i z_i (c_m,i - c_m,i^old)
auto dSigmaOf = [&](const cdiRegion& r) -> tmp<volScalarField>
{
    tmp<volScalarField> tds
    (
        new volScalarField
        (
            IOobject
            (
                "dSigma",
                runTime.timeName(),
                r.mesh(),
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            r.mesh(),
            dimensionedScalar("dSigma", dimMoles/dimVolume, 0.0)
        )
    );

    if (r.electrode)
    {
        forAll(elec.names(), i)
        {
            tds.ref() += elec.z(i)*(r.edl().cm(i) - r.edl().cmOld(i));
        }
    }

    return tds;
};
