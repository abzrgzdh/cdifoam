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


void Foam::edlModel::initialiseReference()
{
    const electrolyte& elec = ctx_.elec;

    List<scalar> cm(elec.size());
    uncharged(elec.c0(), cm);

    forAll(cm, i)
    {
        cm0_[i] = dimensionedScalar("cm0", cm0_[i].dimensions(), cm[i]);
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::edlModel::edlModel(const edlContext& ctx)
:
    ctx_(ctx),
    cm_(ctx.elec.size()),
    cmOld_(ctx.elec.size()),
    dcmdc_(ctx.elec.size()),
    cm0_(ctx.elec.size()),
    qm_(makeField(ctx.mesh, "qm", dimMoles/dimVolume)),
    dqmdV_
    (
        makeField(ctx.mesh, "dqmdV", dimMoles/dimVolume/dimElectricPotential)
    )
{
    const electrolyte& elec = ctx.elec;

    forAll(elec.names(), i)
    {
        const word& n = elec.names()[i];

        const dimensionSet conc(dimMoles/dimVolume);

        cm_.set(i, new volScalarField(makeField(ctx.mesh, "cm." + n, conc)));
        cmOld_.set
        (
            i,
            new volScalarField(makeField(ctx.mesh, "cmOld." + n, conc))
        );
        dcmdc_.set
        (
            i,
            new volScalarField(makeField(ctx.mesh, "dcmdc." + n, dimless))
        );
        cm0_.set
        (
            i,
            new volScalarField(makeField(ctx.mesh, "cm0." + n, conc))
        );
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::edlModel::storeOldTimes()
{
    forAll(cm_, i)
    {
        cmOld_[i] = cm_[i];
    }
}


// ************************************************************************* //
