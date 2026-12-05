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

#include "improvedModifiedDonnan.H"
#include "addToRunTimeSelectionTable.H"
#include "physicoChemicalConstants.H"
#include "electrochemicalDimensions.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace edlModels
{
    defineTypeNameAndDebug(improvedModifiedDonnan, 0);
    addToRunTimeSelectionTable(edlModel, improvedModifiedDonnan, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::edlModels::improvedModifiedDonnan::improvedModifiedDonnan
(
    const dictionary& dict,
    const edlContext& ctx
)
:
    edlModel(ctx),
    Cm0_
    (
        "Cm0",
        dimCapacitance/dimVolume,
        dict.subDict(typeName + "Coeffs")
    ),
    E_
    (
        dimensionedScalar
        (
            "E",
            dimMoles/dimVolume,
            dict.subDict(typeName + "Coeffs")
        ).value()
    ),
    alpha_
    (
        dict.subDict(typeName + "Coeffs").getOrDefault<scalar>("alpha", 0)
    ),
    gFac_
    (
        (2*constant::physicoChemical::F/ctx.VT).value()
    ),
    qLimit_
    (
        alpha_ > 0 ? Foam::sqrt(Cm0_.value()/alpha_) : GREAT
    ),
    warned_(false),
    VD_
    (
        IOobject
        (
            "VD",
            ctx.mesh.time().timeName(),
            ctx.mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        ctx.mesh
    )
{
    const dictionary& coeffs = dict.subDict(typeName + "Coeffs");

    if (Cm0_.value() <= 0)
    {
        FatalIOErrorInFunction(coeffs)
            << "Cm0 must be positive, not " << Cm0_.value() << " F/m3"
            << exit(FatalIOError);
    }

    if (E_ < 0)
    {
        FatalIOErrorInFunction(coeffs)
            << "E must not be negative, not " << E_ << " mol/m3"
            << exit(FatalIOError);
    }

    if (alpha_ < 0)
    {
        FatalIOErrorInFunction(coeffs)
            << "alpha must not be negative, not " << alpha_ << " F m3/mol2"
            << exit(FatalIOError);
    }

    // Gap cells carry no micropores: VD, q, w and their derivatives stay 0
    boolList isElectrode(ctx.mesh.nCells(), false);
    for (const label celli : ctx.cells)
    {
        isElectrode[celli] = true;
    }

    forAll(isElectrode, celli)
    {
        if (!isElectrode[celli])
        {
            VD_[celli] = 0;
        }
    }

    Info<< "    Cm0 = " << Cm0_.value() << " F/m3, E = " << E_
        << " mol/m3, alpha = " << alpha_ << " F m3/mol2";
    if (alpha_ > 0)
    {
        Info<< " (the closure is monotone for |q| < " << qLimit_
            << " mol/m3)";
    }
    Info<< endl;

    initialiseW0();
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::edlModels::improvedModifiedDonnan::lnCosh(const scalar x)
{
    const scalar ax = mag(x);

    return ax + std::log1p(Foam::exp(-2*ax)) - Foam::log(scalar(2));
}


Foam::scalar Foam::edlModels::improvedModifiedDonnan::salt
(
    const scalar lnK
) const
{
    // Without the image-force energy the attraction is constant (0)
    if (E_ <= 0)
    {
        return Foam::exp(lnK);
    }

    // w exp(-E/w) = K with u = E/w: u + ln u = M, M = ln(E/K). With
    // z = ln u the function e^z + z - M is increasing and convex, and the
    // starting value is to the right of the root for every M, so the Newton
    // iteration decreases monotonically to it.
    const scalar M = Foam::log(E_) - lnK;
    scalar z = (M > 1) ? Foam::log(M) : M;

    for (label it = 0; it < 100; ++it)
    {
        const scalar ez = Foam::exp(z);
        const scalar dz = -(ez + z - M)/(ez + 1);
        z += dz;

        if (mag(dz) < 1e-14*(1 + mag(z)))
        {
            break;
        }
    }

    return E_*Foam::exp(-z);
}


Foam::scalar Foam::edlModels::improvedModifiedDonnan::sternDrop
(
    const scalar Q
) const
{
    return gFac_*Q/(Cm0_.value() + alpha_*sqr(Q));
}


Foam::scalar Foam::edlModels::improvedModifiedDonnan::dSternDrop
(
    const scalar Q
) const
{
    const scalar C = Cm0_.value() + alpha_*sqr(Q);

    return gFac_*(Cm0_.value() - alpha_*sqr(Q))/sqr(C);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::edlModels::improvedModifiedDonnan::correct()
{
    const scalar VTv = ctx_.VT.value();

    for (const label i : ctx_.cells)
    {
        const scalar ci = max(ctx_.c[i], ctx_.cMin);
        const scalar lnc = Foam::log(ci);
        const scalar r = (ctx_.phiS[i] - ctx_.V[i])/VTv;

        // The root of G(x) = x + Stern(Q(x)) - r lies between 0 and r:
        // G(0) = -r and G(r) = Stern(Q) has the sign of r (Q has that of x).
        // With alpha > 0 the Stern drop Q/(C_m0 + alpha Q^2) decreases again
        // beyond Q = qLimit_, and G has a second, unphysical root there
        // (huge Q, vanishing Stern drop). The physical state is the root on
        // the branch |Q| <= qLimit_, on which G is increasing: a trial x
        // beyond it counts as "too far" like G > 0. If the potential drop is
        // larger than the closure can hold, the iteration ends at the edge
        // of the branch.
        scalar lo = min(scalar(0), r);
        scalar hi = max(scalar(0), r);
        scalar x = max(lo, min(hi, VD_[i]/VTv));

        for (label it = 0; it < 200; ++it)
        {
            const scalar w = salt(lnc + lnCosh(x));
            const scalar em = Foam::exp(-2*mag(x));
            const scalar T = sign(x)*(1 - em)/(1 + em);        // tanh(x)
            const scalar sech2 = 4*em/sqr(1 + em);             // 1 - T^2
            const scalar Q = w*T;
            const bool beyond = mag(Q) > qLimit_;

            const scalar G = x + sternDrop(Q) - r;

            // dQ/dx = (dw/dx) T + w (1 - T^2), dw/dx = w^2 T/(w + E)
            const scalar dQdx = sqr(w)*sqr(T)/(w + E_) + w*sech2;
            const scalar dG = 1 + dSternDrop(Q)*dQdx;

            if (beyond ? (x > 0) : (G > 0))
            {
                hi = x;
            }
            else
            {
                lo = x;
            }

            scalar xNew = x - G/dG;

            // Beyond the branch, Newton step outside the bracket, or no
            // usable slope: bisect
            if (beyond || !(dG > 0) || !(xNew > lo) || !(xNew < hi))
            {
                xNew = 0.5*(lo + hi);
            }

            const scalar dx = xNew - x;
            x = xNew;

            if (mag(dx) < 1e-13*(1 + mag(x)) || hi - lo < 1e-14*(1 + mag(x)))
            {
                break;
            }
        }

        // State at the converged x
        const scalar w = salt(lnc + lnCosh(x));
        const scalar em = Foam::exp(-2*mag(x));
        const scalar T = sign(x)*(1 - em)/(1 + em);
        const scalar sech2 = 4*em/sqr(1 + em);
        const scalar Q = w*T;

        if (!warned_ && mag(Q) > 0.999*qLimit_ && x + sternDrop(Q) < r - 1e-6)
        {
            warned_ = true;

            WarningInFunction
                << "phiS - V = " << ctx_.phiS[i] - ctx_.V[i] << " V in cell "
                << i << " is larger than the closure can hold: the micropore "
                << "charge is limited to sqrt(Cm0/alpha) = " << qLimit_
                << " mol/m3 (the Stern drop Q/(Cm0 + alpha Q^2) has its "
                << "maximum there), the state is kept at that limit" << nl
                << "    (further cells are not reported)" << endl;
        }

        // Implicit differentiation of
        //   G1 = ln w - E/w - ln c - ln cosh x = 0
        //   G2 = x + Stern(w tanh x) - r = 0
        // in (x, ln w) with respect to r = (phi_S - V)/V_T and ln c
        const scalar A = 1 + E_/w;                       // dG1/d ln w
        const scalar gp = max(dSternDrop(Q), scalar(0));
        const scalar B = 1 + gp*w*sech2;                 // dG2/dx
        const scalar C = gp*w*T;                         // dG2/d ln w
        const scalar den = T*C + A*B;                    // > 0

        // dx/dr = A/den, d ln w/dr = T/den
        const scalar dQdr = (w*sech2*A + Q*T)/den;

        VD_[i] = VTv*x;
        q_[i] = -Q;
        w_[i] = w;
        dqdV_[i] = dQdr/VTv;
        dwdc_[i] = w*B/(ci*den);
    }

    VD_.correctBoundaryConditions();
}


Foam::scalar Foam::edlModels::improvedModifiedDonnan::potentialDrop
(
    const label celli
) const
{
    const scalar ci = max(ctx_.c[celli], ctx_.cMin);
    const scalar VTv = ctx_.VT.value();
    const scalar x = VD_[celli]/VTv;

    const scalar w = salt(Foam::log(ci) + lnCosh(x));

    return VTv*(x + sternDrop(w*Foam::tanh(x)));
}


Foam::scalar Foam::edlModels::improvedModifiedDonnan::uncharged
(
    const scalar c
) const
{
    return salt(Foam::log(max(c, ctx_.cMin)));
}


// ************************************************************************* //
