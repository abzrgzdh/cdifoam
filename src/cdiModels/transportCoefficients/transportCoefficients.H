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

Class
    Foam::transportCoefficients

Group
    grpCDIModels

Description
    Coefficient fields of the unified salt and potential equations of cdiFoam,
    assembled zone by zone from the zones dictionary of
    constant/transportProperties:

        eps dc/dt + div(u c) - div(Deff grad c) = -mic dw/dt
        div(Deff c grad V) = V_T mic dq/dt

    The fields are registered (unwritten) as eps, mic, Deff and maskE:

        eps     storage factor of the salt: porosity of the zone (1 in a
                free-liquid gap, p_M in an electrode macropore space)
        mic     micropore volume fraction p_m (0 outside the electrode)
        Deff    effective diffusivity of salt and charge [m2/s]
                (D in a gap, p_M D_e in an electrode; p_S D/tau of a porous
                spacer, whatever the user prescribes)
        maskE   1 in the electrode zone, where the double-layer closure is
                solved, 0 elsewhere

    This is the piecewise form of the blended coefficients
    eps = p_S + (p_M - p_S) maskE, mic = p_m maskE,
    Deff = D_S (1 - maskE) + D_E maskE. Every cell must belong to exactly one
    of the listed zones, the zone named electrodeZone must have a positive
    microporosity and no other zone may have one.

Usage
    \verbatim
    zones
    {
        gap
        {
            porosity        1;
            Deff            1.9e-9;
        }
        electrode
        {
            porosity        0.4;                // p_M
            Deff            3.8e-10;            // p_M De
            microporosity   0.3;                // p_m
        }
    }
    \endverbatim

SourceFiles
    transportCoefficients.C

\*---------------------------------------------------------------------------*/

#ifndef transportCoefficients_H
#define transportCoefficients_H

#include "fvMesh.H"
#include "volFields.H"
#include "dictionary.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class transportCoefficients Declaration
\*---------------------------------------------------------------------------*/

class transportCoefficients
{
    // Private Data

        //- Storage factor of the salt [-]
        volScalarField eps_;

        //- Micropore volume fraction [-]
        volScalarField mic_;

        //- Effective diffusivity [m2/s]
        volScalarField Deff_;

        //- Electrode indicator [-]
        volScalarField maskE_;

        //- Cells of the electrode zone
        labelList electrodeCells_;


    // Private Member Functions

        //- A registered, unwritten field with zero-gradient patches
        static volScalarField makeField
        (
            const fvMesh& mesh,
            const word& name,
            const dimensionSet& dims
        );

        //- No copy construct
        transportCoefficients(const transportCoefficients&) = delete;

        //- No copy assignment
        void operator=(const transportCoefficients&) = delete;


public:

    // Constructors

        //- Construct from the zones dictionary and the name of the zone in
        //  which the double-layer closure is solved
        transportCoefficients
        (
            const fvMesh& mesh,
            const dictionary& zones,
            const word& electrodeZone
        );


    // Member Functions

        const volScalarField& eps() const { return eps_; }
        const volScalarField& mic() const { return mic_; }
        const volScalarField& Deff() const { return Deff_; }
        const volScalarField& maskE() const { return maskE_; }

        //- Cells of the electrode zone
        const labelList& electrodeCells() const { return electrodeCells_; }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
