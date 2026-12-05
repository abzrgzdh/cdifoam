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
    Foam::edlModels::improvedModifiedDonnan

Group
    grpCDIModels

Description
    Improved modified-Donnan (imD) micropores with a Stern layer and,
    optionally, the charge-dependent capacitance of the stabilised model
    (SmD) of Nordstrand & Dutta, Nano Select 3 (2022) 1021, Eqs. 2-5, 13
    and 14. The micropore attraction is not a constant (as in modifiedDonnan)
    but depends on the salt stored in the micropores through the image-charge
    energy E (Biesheuvel, Porada, Levi & Bazant, J. Solid State Electrochem.
    18 (2014) 1365):

        c_m,i = c exp(-z_i dphi_D/V_T + mu_att),      mu_att = E/w
        phi_S - V = dphi_m + dphi_D,                  2 F q = -C_m dphi_m
        C_m = C_m0 + alpha q^2

    which gives, with x = dphi_D/V_T and Q = -q,

        w = c exp(E/w) cosh(x),        q = -w tanh(x)
        phi_S - V = V_T x + (2F/C_m) Q,         C_m = C_m0 + alpha Q^2

    alpha = 0 is the imD model with a constant Stern capacitance, E = 0 is
    the SmD capacitance with a constant attraction (mu_att = 0), and both
    zero is modifiedDonnan with mu_att = 0.

    Solution per electrode cell
      * w(c, x) is explicit: w exp(-E/w) = c cosh(x) is solved by
        w = E/W(E/(c cosh x)) with the Lambert W function, evaluated by a
        Newton iteration of u + ln u = ln(E/(c cosh x)) (convex in ln u, so
        the iteration is globally convergent, from the right of the root).
      * x is the root of x + (2F/V_T) Q/C_m(Q) = (phi_S - V)/V_T with
        Q = w(c, x) tanh(x): a Newton iteration safeguarded by the bracket
        between 0 and (phi_S - V)/V_T, which always contains the root.
      * The derivatives dq/dV at fixed c and dw/dc at fixed V follow from
        implicit differentiation of the two equations (exact tangent of the
        closure, no finite differences).

    The only state is VD = dphi_D [V], read from and written to the time
    directories like in modifiedDonnan (it warm-starts the Newton iteration
    and, with potentialDrop(), rebuilds V on restart); w is recomputed
    from c and VD.

    With alpha > 0 the Stern potential drop (2F/V_T) Q/(C_m0 + alpha Q^2)
    has its maximum at Q = sqrt(C_m0/alpha) and the equation for x has a
    second, unphysical root of huge Q beyond it. The model keeps to the
    physical branch |q| <= sqrt(C_m0/alpha), on which dq/dV > 0; a
    potential drop phi_S - V that this branch cannot hold (the capacitance
    correction was fitted for lower voltages) leaves the state at its edge,
    with a warning once.

Usage
    constant/edlProperties
    \verbatim
    doubleLayerModel    improvedModifiedDonnan;

    improvedModifiedDonnanCoeffs
    {
        Cm0     146e6;      // micropore volumetric capacitance [F/m3]
        E       10;         // image-force energy [mol/m3] (= mM)
        alpha   278;        // optional (default 0): C_m = Cm0 + alpha q^2
                            // [F m3/mol2] = [F/(m3 mM2)]
    }
    \endverbatim

SourceFiles
    improvedModifiedDonnan.C

\*---------------------------------------------------------------------------*/

#ifndef edlModels_improvedModifiedDonnan_H
#define edlModels_improvedModifiedDonnan_H

#include "edlModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace edlModels
{

/*---------------------------------------------------------------------------*\
                  Class improvedModifiedDonnan Declaration
\*---------------------------------------------------------------------------*/

class improvedModifiedDonnan
:
    public edlModel
{
    // Private Data

        //- Micropore volumetric capacitance C_m0 [F/m3]
        const dimensionedScalar Cm0_;

        //- Image-force energy E [mol/m3]
        const scalar E_;

        //- Capacitance correction alpha [F m3/mol2]
        const scalar alpha_;

        //- 2 F/V_T [C/(mol V)]
        const scalar gFac_;

        //- Largest micropore charge sqrt(C_m0/alpha) [mol/m3] for which the
        //  Stern potential drop still increases with the charge (physical
        //  branch of the closure; GREAT for alpha = 0)
        const scalar qLimit_;

        //- Warning about qLimit_ already issued
        bool warned_;

        //- Donnan potential drop of the micropores [V]
        volScalarField VD_;


    // Private Member Functions

        //- ln cosh(x) without overflow
        static scalar lnCosh(const scalar x);

        //- w solving w exp(-E/w) = exp(lnK)
        scalar salt(const scalar lnK) const;

        //- Stern potential drop in units of V_T for the micropore charge Q,
        //  (2F/V_T) Q/(C_m0 + alpha Q^2), and its derivative with respect
        //  to Q
        scalar sternDrop(const scalar Q) const;
        scalar dSternDrop(const scalar Q) const;


public:

    //- Runtime type information
    TypeName("improvedModifiedDonnan");


    // Constructors

        //- Construct from the edlProperties dictionary
        improvedModifiedDonnan(const dictionary& dict, const edlContext& ctx);


    //- Destructor
    virtual ~improvedModifiedDonnan() = default;


    // Member Functions

        //- Solve for dphi_D in every electrode cell; q, w, dqdV, dwdc
        virtual void correct();

        //- V_T (x + (2F/V_T) Q/C_m(Q)) with w from c and VD
        virtual scalar potentialDrop(const label celli) const;

        //- w of the uncharged electrode: w exp(-E/w) = c
        virtual scalar uncharged(const scalar c) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace edlModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
