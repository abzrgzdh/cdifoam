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
    Foam::edlModels::modifiedDonnan

Group
    grpCDIModels

Description
    Modified-Donnan (mD) micropores with a Stern layer and a constant
    non-electrostatic adsorption energy (Hemmatifar, Stadermann & Santiago,
    J. Phys. Chem. C 119 (2015) 24681, Eqs. 1-2 and 11-13):

        c_m,i = c exp(-z_i dphi_D/V_T + mu_att)
        phi_S - V = dphi_m + dphi_D,    2 F q = -C_m dphi_m

    which gives, with x = dphi_D/V_T,

        q = -c e^mu sinh(x),   w = c e^mu cosh(x)
        phi_S - V = V_T x + (2F/C_m) c e^mu sinh(x)

    The last equation is solved per cell with a damped Newton iteration for
    the Donnan potential. VD = dphi_D [V] is the state of the model: it is
    read from and written to the time directories (it also warm-starts the
    Newton iteration and, with potentialDrop(), rebuilds V on restart).

Usage
    constant/edlProperties
    \verbatim
    doubleLayerModel    modifiedDonnan;

    modifiedDonnanCoeffs
    {
        Cm      150e6;      // micropore volumetric capacitance [F/m3]
        muAtt   1.5;        // non-electrostatic adsorption energy [kT]
    }
    \endverbatim

SourceFiles
    modifiedDonnan.C

\*---------------------------------------------------------------------------*/

#ifndef edlModels_modifiedDonnan_H
#define edlModels_modifiedDonnan_H

#include "edlModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace edlModels
{

/*---------------------------------------------------------------------------*\
                         Class modifiedDonnan Declaration
\*---------------------------------------------------------------------------*/

class modifiedDonnan
:
    public edlModel
{
    // Private Data

        //- Micropore volumetric capacitance C_m [F/m3]
        const dimensionedScalar Cm_;

        //- Non-electrostatic adsorption energy mu_att [kT]
        const scalar muAtt_;

        //- exp(mu_att)
        const scalar eMu_;

        //- beta = 2 F exp(mu_att)/(C_m V_T) [m3/mol]
        const scalar beta_;

        //- 2 F exp(mu_att)/C_m [V m3/mol]
        const scalar kappa_;

        //- Donnan potential drop of the micropores [V]
        volScalarField VD_;


public:

    //- Runtime type information
    TypeName("modifiedDonnan");


    // Constructors

        //- Construct from the edlProperties dictionary
        modifiedDonnan(const dictionary& dict, const edlContext& ctx);


    //- Destructor
    virtual ~modifiedDonnan() = default;


    // Member Functions

        //- Newton solution for dphi_D in every electrode cell; q, w, dqdV, dwdc
        virtual void correct();

        //- V_T x + (2F/C_m) c e^mu sinh(x)
        virtual scalar potentialDrop(const label celli) const;

        //- c e^mu
        virtual scalar uncharged(const scalar c) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace edlModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
