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

#include "cdiFields.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(cdiFields, 0);
    addToRunTimeSelectionTable(functionObject, cdiFields, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::functionObjects::cdiFields::cdiFields
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    fvMeshFunctionObject(name, runTime, dict),
    writeField_(false)
{
    read(dict);
}



// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

bool Foam::functionObjects::cdiFields::read(const dictionary& dict)
{
    fvMeshFunctionObject::read(dict);

    writeField_ = dict.getOrDefault<bool>("writeField", false);

    // The electrode indicator is registered by cdiFoam
    const volScalarField& maskE = lookupObject<volScalarField>("maskE");

    DynamicList<label> cells;
    forAll(maskE, celli)
    {
        if (maskE[celli] > 0.5)
        {
            cells.append(celli);
        }
    }
    electrodeCells_ = cells;

    if (!cmPtr_)
    {
        cmPtr_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "cmCounter",
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("cmCounter", dimMoles/dimVolume, 0.0),
                // Boundary = adjacent cell (no pull to 0 when interpolating)
                zeroGradientFvPatchScalarField::typeName
            )
        );
    }

    return true;
}


void Foam::functionObjects::cdiFields::update()
{
    const volScalarField& q = lookupObject<volScalarField>("q");
    const volScalarField& w = lookupObject<volScalarField>("w");

    volScalarField& cm = cmPtr_.ref();

    for (const label i : electrodeCells_)
    {
        cm[i] = w[i] - q[i];
    }
    cm.correctBoundaryConditions();
}


bool Foam::functionObjects::cdiFields::execute()
{
    update();
    return true;
}


bool Foam::functionObjects::cdiFields::write()
{
    update();

    if (writeField_)
    {
        volScalarField& cm = cmPtr_.ref();
        cm.instance() = mesh_.time().timeName();

        Log << type() << " " << name() << " writing field " << cm.name()
            << endl;

        cm.write();
    }

    return true;
}

// ************************************************************************* //
