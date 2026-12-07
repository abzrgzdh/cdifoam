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

#include "cdiCoupledFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "mappedPatchBase.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cdiCoupledFvPatchScalarField::cdiCoupledFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(p, iF),
    nbrFieldName_(iF.name())
{
    refValue() = Zero;
    refGrad() = Zero;
    valueFraction() = 1.0;
}


Foam::cdiCoupledFvPatchScalarField::cdiCoupledFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    mixedFvPatchScalarField(p, iF),
    nbrFieldName_(dict.getOrDefault<word>("nbrField", iF.name()))
{
    if (!isA<mappedPatchBase>(p.patch()))
    {
        FatalIOErrorInFunction(dict)
            << "Patch " << p.name() << " of field " << iF.name()
            << " is not a mappedPatch or mappedWall: the cdiCoupled "
            << "condition couples two regions" << nl
            << exit(FatalIOError);
    }

    this->readValueEntry(dict, IOobjectOption::MUST_READ);

    if (!this->readMixedEntries(dict))
    {
        // Start as fixed value
        refValue() = *this;
        refGrad() = Zero;
        valueFraction() = 1.0;
    }
}


Foam::cdiCoupledFvPatchScalarField::cdiCoupledFvPatchScalarField
(
    const cdiCoupledFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    mixedFvPatchScalarField(ptf, p, iF, mapper),
    nbrFieldName_(ptf.nbrFieldName_)
{}


Foam::cdiCoupledFvPatchScalarField::cdiCoupledFvPatchScalarField
(
    const cdiCoupledFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    mixedFvPatchScalarField(ptf, iF),
    nbrFieldName_
    (
        // A copy under another name (a sensitivity of V made from V) couples
        // the field of that name, unless the neighbour field was chosen
        (ptf.nbrFieldName_ == ptf.internalField().name())
      ? iF.name()
      : ptf.nbrFieldName_
    )
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::cdiCoupledFvPatchScalarField::updateCoeffs()
{
    if (updated())
    {
        return;
    }

    // Inside evaluate there might be processor communication underway
    const int oldTag = UPstream::incrMsgType();

    const mappedPatchBase& mpp = refCast<const mappedPatchBase>(patch().patch());

    const fvMesh& mesh = patch().boundaryMesh().mesh();
    const fvMesh& nbrMesh = refCast<const fvMesh>(mpp.sampleMesh());
    const fvPatch& nbrPatch =
        nbrMesh.boundary()[mpp.samplePolyPatch().index()];

    // Neighbour values, in the order of the faces of the neighbour patch
    const auto& nbrField =
        nbrPatch.lookupPatchField<volScalarField, scalar>(nbrFieldName_);

    scalarField nbrIntFld(nbrField.patchInternalField());

    const label ownID = patch().index();
    const label nbrID = nbrPatch.index();

    const scalarField KOwn
    (
        mesh.lookupObject<volScalarField>("Df").boundaryField()[ownID]
       *patch().deltaCoeffs()
    );

    scalarField KNbr
    (
        nbrMesh.lookupObject<volScalarField>("Df").boundaryField()[nbrID]
       *nbrPatch.deltaCoeffs()
    );

    // Into the order of the faces of this patch
    mpp.distribute(nbrIntFld);
    mpp.distribute(KNbr);

    // Both sides agree on the value
    //     x_f = (K x_P + K_nbr x_nbr)/(K + K_nbr)
    // and on the flux K (x_nbr - x_P) K_nbr/(K + K_nbr). The same
    // equations on both sides: zero gradient, the value of the neighbour
    // cell and the mixing fraction K_nbr/(K + K_nbr)
    refValue() = nbrIntFld;
    refGrad() = Zero;
    valueFraction() = KNbr/(KNbr + KOwn);

    mixedFvPatchScalarField::updateCoeffs();

    UPstream::msgType(oldTag);  // Restore tag
}


void Foam::cdiCoupledFvPatchScalarField::write(Ostream& os) const
{
    mixedFvPatchScalarField::write(os);
    os.writeEntryIfDifferent<word>
    (
        "nbrField",
        this->internalField().name(),
        nbrFieldName_
    );
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        cdiCoupledFvPatchScalarField
    );
}

// ************************************************************************* //
