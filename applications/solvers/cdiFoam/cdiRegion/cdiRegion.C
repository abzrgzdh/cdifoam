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

\*---------------------------------------------------------------------------*/

#include "cdiRegion.H"
#include "electrochemicalDimensions.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cdiRegion::cdiRegion
(
    Time& runTime,
    const word& regionName,
    const bool isElectrode,
    const electrolyte& elec,
    const scalar thick,
    const scalar cMin
)
:
    name(regionName),
    electrode(isElectrode),
    meshPtr
    (
        new fvMesh
        (
            IOobject
            (
                regionName,
                runTime.timeName(),
                runTime,
                IOobject::MUST_READ
            )
        )
    ),
    thickness(thick),
    c(elec.size()),
    cellArea(meshPtr->V()/thick),
    terminal(-1)
{
    fvMesh& mesh = meshPtr();

    Info<< "Region " << name << (electrode ? " (electrode)" : " (liquid)")
        << ": " << returnReduce(mesh.nCells(), sumOp<label>()) << " cells"
        << endl;

    // Coefficients of the transport equations
    {
        IOdictionary porousProperties
        (
            IOobject
            (
                "porousProperties",
                runTime.constant(),
                mesh,
                IOobject::MUST_READ_IF_MODIFIED,
                IOobject::NO_WRITE
            )
        );

        coeff.reset(new regionCoefficients(mesh, porousProperties, electrode));
    }

    // Species concentrations
    forAll(c, i)
    {
        c.set
        (
            i,
            new volScalarField
            (
                IOobject
                (
                    elec.cName(i),
                    runTime.timeName(),
                    mesh,
                    IOobject::MUST_READ,
                    IOobject::AUTO_WRITE
                ),
                mesh
            )
        );
    }

    // Ionic potential of the solution
    VPtr.reset
    (
        new volScalarField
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
        )
    );

    // Flow: the solution of a flow solver, if present
    phiPtr.reset
    (
        new surfaceScalarField
        (
            IOobject
            (
                "phi",
                runTime.timeName(),
                mesh,
                IOobject::READ_IF_PRESENT,
                IOobject::AUTO_WRITE
            ),
            mesh,
            dimensionedScalar("phi", dimVelocity*dimArea, 0.0)
        )
    );

    if (electrode)
    {
        phiSPtr.reset
        (
            new volScalarField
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
            )
        );
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::cdiRegion::createModel
(
    const electrolyte& elec,
    const wordList& terminals,
    const scalar cMin
)
{
    fvMesh& mesh = meshPtr();

    terminal = terminals.find(name);

    if (electrode)
    {
        IOdictionary edlProperties
        (
            IOobject
            (
                "edlProperties",
                mesh.time().constant(),
                mesh,
                IOobject::MUST_READ_IF_MODIFIED,
                IOobject::NO_WRITE
            )
        );

        edl = edlModel::New
        (
            edlProperties,
            edlContext{mesh, elec, c, VPtr(), phiSPtr(), cMin}
        );
    }
    else if (terminal >= 0)
    {
        FatalErrorInFunction
            << "Region " << name << " is a terminal of the circuit but not "
            << "an electrode" << nl
            << exit(FatalError);
    }

    // One sensitivity of V per terminal, with the boundary conditions of V
    sens.setSize(terminals.size());

    forAll(terminals, k)
    {
        sens.set
        (
            k,
            new volScalarField
            (
                IOobject
                (
                    "sens." + terminals[k],
                    mesh.time().timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                VPtr()
            )
        );

        sens[k].primitiveFieldRef() = 0;
    }
}


void Foam::cdiRegion::setPhiS(const scalar value)
{
    if (electrode)
    {
        phiSPtr() = dimensionedScalar("phiS", dimElectricPotential, value);
    }
}


// ************************************************************************* //
