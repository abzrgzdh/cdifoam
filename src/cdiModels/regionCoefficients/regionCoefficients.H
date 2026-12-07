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
    Foam::regionCoefficients

Group
    grpCDIModels

Description
    Coefficients of the transport equations in one region of cdiFoam, read
    from constant/<region>/porousProperties. The region is uniform: one value
    of each coefficient (in Hemmatifar et al., J. Phys. Chem. C 119 (2015)
    24681, p_M, D_e/D and p_m, Table 1; porosity 1 and D_e/D = 1 in a free
    liquid gap, p_S and D/tau of a porous spacer):

        porosity         eps = p_M   volume fraction of the macropores
                                     (storage factor of the ions)
        diffusionRatio   D_e,i/D_i   effective over free-solution
                                     diffusivity: tortuosity of the
                                     macropores; the same for all species
        microporosity    mic = p_m   volume fraction of the micropores
                                     (0 outside the electrodes)

    The effective diffusivity of the species i is Deff,i = Df D_i with the
    diffusivity factor Df = p_M D_e/D (the macropore flux of Hemmatifar et
    al., Eq. 5). The same factor of all species is what makes the fluxes of
    all species and the current continuous across the interface of two
    regions (cdiCoupled).

    The fields eps, mic and Df are registered (unwritten, zero gradient) in
    the mesh of the region; cdiCoupled looks Df up.

Usage
    constant/<region>/porousProperties
    \verbatim
    porosity        0.4;
    diffusionRatio  0.5;
    microporosity   0.3;    // only for the electrode regions
    \endverbatim

SourceFiles
    regionCoefficients.C

\*---------------------------------------------------------------------------*/

#ifndef regionCoefficients_H
#define regionCoefficients_H

#include "fvMesh.H"
#include "volFields.H"
#include "dictionary.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Class regionCoefficients Declaration
\*---------------------------------------------------------------------------*/

class regionCoefficients
{
    // Private Data

        //- Macroporosity p_M
        const scalar eps_;

        //- Ratio of the effective to the free-solution diffusivity D_e/D
        const scalar diffusionRatio_;

        //- Microporosity p_m
        const scalar mic_;

        //- Registered fields
        volScalarField epsField_;
        volScalarField micField_;
        volScalarField DfField_;


    // Private Member Functions

        //- A registered, unwritten field with zero-gradient patches
        static volScalarField makeField
        (
            const fvMesh& mesh,
            const word& name,
            const scalar value
        );

        //- No copy construct
        regionCoefficients(const regionCoefficients&) = delete;

        //- No copy assignment
        void operator=(const regionCoefficients&) = delete;


public:

    // Constructors

        //- Construct from the porousProperties dictionary of the region;
        //  an electrode needs a positive microporosity, any other region
        //  none
        regionCoefficients
        (
            const fvMesh& mesh,
            const dictionary& dict,
            const bool electrode
        );


    // Member Functions

        //- Macroporosity p_M
        scalar eps() const { return eps_; }

        //- Microporosity p_m
        scalar mic() const { return mic_; }

        //- Diffusivity factor Df = p_M D_e/D
        scalar Df() const { return eps_*diffusionRatio_; }

        const volScalarField& epsField() const { return epsField_; }
        const volScalarField& micField() const { return micField_; }
        const volScalarField& DfField() const { return DfField_; }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
