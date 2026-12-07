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
    Foam::edlModels::modifiedDonnan

Group
    grpCDIModels

Description
    Modified-Donnan (mD) micropores with a Stern layer and a non-electrostatic
    adsorption energy, for any number of species of any valence
    (Hemmatifar, Stadermann & Santiago, J. Phys. Chem. C 119 (2015) 24681,
    Eqs. 1-2 and 8; Biesheuvel, Fu & Bazant, Russ. J. Electrochem. 48 (2012)
    580, Eqs. 5-8):

        c_m,i = c_i exp(-z_i dphi_D/V_T + mu_att,i)
        phi_S - V = dphi_m + dphi_D,    2 F q_m = F sum_i z_i c_m,i = -C_m dphi_m

    With x = dphi_D/V_T and kappa = F/(C_m V_T) the unknown x of a cell is
    the root of the monotonic function

        g(x) = x - kappa sum_i z_i c_i exp(mu_i - z_i x) - (phi_S - V)/V_T

    (a damped Newton iteration per cell). For a binary electrolyte with
    z = +-1 and equal mu_att it is Eq. 13 of Hemmatifar et al.,
    (phi_S - V)/V_T = x + (2F/(C_m V_T)) c e^mu sinh(x). With S2 =
    sum_i z_i^2 c_m,i and g' = 1 + kappa S2

        dq_m/dV|c   = S2/(2 V_T g')
        dc_m,i/dlambda/c_i = (c_m,i/c_i)(1 - z_i kappa 2 q_m/g')

    VD = dphi_D [V] is the state of the model: it is read from and written to
    the time directories (it also warm-starts the Newton iteration and, with
    potentialDrop(), rebuilds V on restart).

Usage
    constant/<region>/edlProperties
    \verbatim
    doubleLayerModel    modifiedDonnan;

    modifiedDonnanCoeffs
    {
        Cm      150e6;      // micropore volumetric capacitance [F/m3]
        muAtt   1.5;        // non-electrostatic adsorption energy [kT] of
                            // all species, or one value per species:
                            // muAtt { K 1.5; Cl 1.5; }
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

        //- Non-electrostatic adsorption energies mu_att,i [kT]
        scalarList muAtt_;

        //- exp(mu_att,i)
        scalarList eMu_;

        //- kappa = F/(C_m V_T) [m3/mol]
        const scalar kappa_;

        //- Donnan potential drop of the micropores [V]
        volScalarField VD_;


    // Private Member Functions

        //- Root x of g(x) for the macropore concentrations ci (>= cMin) and
        //  r = (phi_S - V)/V_T, from the starting value x
        scalar solveX
        (
            const UList<scalar>& ci,
            const scalar r,
            scalar x
        ) const;

        //- sum_i z_i c_i exp(mu_i - z_i x)
        scalar charge(const UList<scalar>& ci, const scalar x) const;


public:

    //- Runtime type information
    TypeName("modifiedDonnan");


    // Constructors

        //- Construct from the edlProperties dictionary
        modifiedDonnan(const dictionary& dict, const edlContext& ctx);


    //- Destructor
    virtual ~modifiedDonnan() = default;


    // Member Functions

        //- Newton solution for dphi_D in every cell; c_m,i, q_m, dq_m/dV,
        //  dc_m,i/dc_i
        virtual void correct();

        //- V_T (x - kappa sum_i z_i c_i exp(mu_i - z_i x))
        virtual scalar potentialDrop(const label celli) const;

        //- c_m,i of the root x of g at phi_S - V = 0
        virtual void uncharged
        (
            const UList<scalar>& c,
            List<scalar>& cm
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace edlModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
