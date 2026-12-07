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

Class
    Foam::cdiCoupledFvPatchScalarField

Group
    grpCDIBoundaryConditions

Description
    Coupling of a field (a concentration c.<i>, the ionic potential V or a
    sensitivity of V) across an interface between two regions of cdiFoam,
    e.g. gap and electrode. The patch has to be a mappedPatch or mappedWall
    (as made by splitMeshRegions -cellZones). Both sides agree on the value
    and on the flux of the interface:

        x_f = (K x_P + K_nbr x_nbr)/(K + K_nbr),   K = Df delta

    where x_P and x_nbr are the values of the cells next to the interface,
    delta is the inverse of the distance of the cell centre from the
    interface and Df the diffusivity factor of the region (Deff,i = Df D_i:
    the porosity times D_e/D of Hemmatifar et al., 1 in the gap). The
    diffusive flux Deff,i dc_i/dn, the conduction flux kappa dV/dn and the
    migration flux of the species equations are all proportional to the same
    K, so the flux of every species and the current are continuous. This is
    the interface condition (6) of Hemmatifar et al. (2015),
    p_M D_e dc/dy|e = D dc/dy|s with continuous c and V.

    It is a mixed condition (refValue = value of the neighbour cell,
    refGradient = 0, valueFraction = K_nbr/(K + K_nbr)); the regions are
    coupled through the outer iteration of the solver.

    The diffusivity factor is the registered volScalarField "Df" of each
    region. Ion-exchange membranes (Donnan jumps of c and V at the
    interface) will be further derived or modified conditions.

Usage
    \verbatim
    <patchName>
    {
        type            cdiCoupled;
        nbrField        c.K;        // optional; default: this field's name
        value           $internalField;
    }
    \endverbatim

SourceFiles
    cdiCoupledFvPatchScalarField.C

\*---------------------------------------------------------------------------*/

#ifndef cdiCoupledFvPatchScalarField_H
#define cdiCoupledFvPatchScalarField_H

#include "mixedFvPatchFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
               Class cdiCoupledFvPatchScalarField Declaration
\*---------------------------------------------------------------------------*/

class cdiCoupledFvPatchScalarField
:
    public mixedFvPatchScalarField
{
    // Private Data

        //- Name of the field in the neighbour region
        word nbrFieldName_;


public:

    //- Runtime type information
    TypeName("cdiCoupled");


    // Constructors

        //- Construct from patch and internal field
        cdiCoupledFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&
        );

        //- Construct from patch, internal field and dictionary
        cdiCoupledFvPatchScalarField
        (
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const dictionary&
        );

        //- Construct by mapping given patch field onto a new patch
        cdiCoupledFvPatchScalarField
        (
            const cdiCoupledFvPatchScalarField&,
            const fvPatch&,
            const DimensionedField<scalar, volMesh>&,
            const fvPatchFieldMapper&
        );

        //- Construct as copy setting internal field reference
        cdiCoupledFvPatchScalarField
        (
            const cdiCoupledFvPatchScalarField&,
            const DimensionedField<scalar, volMesh>&
        );

        //- No copy without an internal field
        cdiCoupledFvPatchScalarField
        (
            const cdiCoupledFvPatchScalarField&
        ) = delete;

        //- Clone with an internal field reference
        virtual tmp<fvPatchField<scalar>> clone
        (
            const DimensionedField<scalar, volMesh>& iF
        ) const
        {
            return fvPatchField<scalar>::Clone(*this, iF);
        }


    // Member Functions

        //- Update the coefficients: refValue, refGradient, valueFraction
        virtual void updateCoeffs();

        //- Write
        virtual void write(Ostream&) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
