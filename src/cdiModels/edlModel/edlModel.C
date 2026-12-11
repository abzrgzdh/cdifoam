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

#include "edlModel.H"
#include "electrochemicalDimensions.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(edlModel, 0);
    defineRunTimeSelectionTable(edlModel, dictionary);
}


// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

Foam::volScalarField Foam::edlModel::makeField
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
        dimensionedScalar(name, dims, 0.0)
    );
}


void Foam::edlModel::initialiseW0()
{
    for (const label celli : ctx_.cells)
    {
        w0_[celli] = uncharged(ctx_.cRef);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::edlModel::edlModel(const edlContext& ctx)
:
    ctx_(ctx),
    q_(makeField(ctx.mesh, "q", dimMoles/dimVolume)),
    w_(makeField(ctx.mesh, "w", dimMoles/dimVolume)),
    qOld_(makeField(ctx.mesh, "qOld", dimMoles/dimVolume)),
    wOld_(makeField(ctx.mesh, "wOld", dimMoles/dimVolume)),
    dqdV_
    (
        makeField(ctx.mesh, "dqdV", dimMoles/dimVolume/dimElectricPotential)
    ),
    dwdc_(makeField(ctx.mesh, "dwdc", dimless)),
    w0_(makeField(ctx.mesh, "w0", dimMoles/dimVolume))
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::edlModel::storeOldTimes()
{
    qOld_ = q_;
    wOld_ = w_;
}


// ************************************************************************* //
