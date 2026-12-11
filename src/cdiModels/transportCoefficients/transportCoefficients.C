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

\*---------------------------------------------------------------------------*/

#include "transportCoefficients.H"
#include "zeroGradientFvPatchFields.H"
#include "dimensionedScalar.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::volScalarField Foam::transportCoefficients::makeField
(
    const fvMesh& mesh,
    const word& name,
    const dimensionSet& dims
)
{
    return volScalarField
    (
        IOobject
        (
            name,
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(name, dims, 0.0),
        zeroGradientFvPatchScalarField::typeName
    );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::transportCoefficients::transportCoefficients
(
    const fvMesh& mesh,
    const dictionary& zones,
    const word& electrodeZone
)
:
    eps_(makeField(mesh, "eps", dimless)),
    mic_(makeField(mesh, "mic", dimless)),
    Deff_(makeField(mesh, "Deff", dimViscosity)),
    maskE_(makeField(mesh, "maskE", dimless)),
    electrodeCells_()
{
    const cellZoneMesh& cellZones = mesh.cellZones();

    // Name of the zone of every cell; empty = not assigned yet
    List<word> zoneOf(mesh.nCells());

    bool electrodeFound = false;

    Info<< "Transport coefficients (zone: cells, eps, Deff, mic):" << endl;

    for (const entry& e : zones)
    {
        if (!e.isDict())
        {
            FatalIOErrorInFunction(zones)
                << "Entry '" << e.keyword() << "' of the zones dictionary "
                << "is not a dictionary" << nl
                << exit(FatalIOError);
        }

        const word zoneName(e.keyword());
        const dictionary& zd = e.dict();

        const label zoneID = cellZones.findZoneID(zoneName);

        if (zoneID < 0)
        {
            FatalIOErrorInFunction(zd)
                << "cellZone '" << zoneName << "' does not exist" << nl
                << "Available cellZones: " << cellZones.names() << nl
                << exit(FatalIOError);
        }

        const scalar eps =
            dimensionedScalar("porosity", dimless, zd).value();
        const scalar Deff =
            dimensionedScalar("Deff", dimViscosity, zd).value();
        const scalar mic =
        (
            zd.found("microporosity")
          ? dimensionedScalar("microporosity", dimless, zd).value()
          : scalar(0)
        );

        if (eps <= 0 || eps > 1)
        {
            FatalIOErrorInFunction(zd)
                << "porosity of zone '" << zoneName << "' must be in (0, 1], "
                << "not " << eps
                << exit(FatalIOError);
        }
        if (Deff <= 0)
        {
            FatalIOErrorInFunction(zd)
                << "Deff of zone '" << zoneName << "' must be positive, not "
                << Deff
                << exit(FatalIOError);
        }
        if (mic < 0 || eps + mic > 1 + SMALL)
        {
            FatalIOErrorInFunction(zd)
                << "microporosity of zone '" << zoneName << "' (" << mic
                << ") must be in [0, 1 - porosity = " << 1 - eps << "]"
                << exit(FatalIOError);
        }

        const bool isElectrode = (zoneName == electrodeZone);

        if (isElectrode)
        {
            electrodeFound = true;

            if (mic <= 0)
            {
                FatalIOErrorInFunction(zd)
                    << "The electrode zone '" << zoneName << "' needs a "
                    << "positive microporosity"
                    << exit(FatalIOError);
            }
        }
        else if (mic > 0)
        {
            FatalIOErrorInFunction(zd)
                << "Zone '" << zoneName << "' has a microporosity but is "
                << "not the electrode zone '" << electrodeZone << "' of "
                << "edlProperties"
                << exit(FatalIOError);
        }

        const labelList& zoneCells = cellZones[zoneID];

        for (const label celli : zoneCells)
        {
            if (!zoneOf[celli].empty())
            {
                FatalIOErrorInFunction(zones)
                    << "Cell " << celli << " is in both zone '"
                    << zoneOf[celli] << "' and zone '" << zoneName << "'"
                    << exit(FatalIOError);
            }

            zoneOf[celli] = zoneName;
            eps_[celli] = eps;
            mic_[celli] = mic;
            Deff_[celli] = Deff;
            maskE_[celli] = (isElectrode ? 1 : 0);
        }

        if (isElectrode)
        {
            electrodeCells_ = zoneCells;
        }

        Info<< "    " << zoneName << ": "
            << returnReduce(zoneCells.size(), sumOp<label>())
            << ", " << eps << ", " << Deff << ", " << mic
            << (isElectrode ? "   <- double-layer closure" : "") << endl;
    }

    if (!electrodeFound)
    {
        FatalIOErrorInFunction(zones)
            << "The electrode zone '" << electrodeZone << "' of edlProperties "
            << "is not among the zones " << zones.toc()
            << exit(FatalIOError);
    }

    label nUnassigned = 0;
    for (const word& z : zoneOf)
    {
        if (z.empty())
        {
            ++nUnassigned;
        }
    }
    reduce(nUnassigned, sumOp<label>());

    if (nUnassigned)
    {
        FatalIOErrorInFunction(zones)
            << nUnassigned << " cells are in none of the zones "
            << zones.toc() << nl
            << "(cellZones of the mesh: " << cellZones.names() << ")"
            << exit(FatalIOError);
    }

    eps_.correctBoundaryConditions();
    mic_.correctBoundaryConditions();
    Deff_.correctBoundaryConditions();
    maskE_.correctBoundaryConditions();
}


// ************************************************************************* //
