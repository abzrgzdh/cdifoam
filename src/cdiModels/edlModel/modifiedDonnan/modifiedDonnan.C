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

#include "modifiedDonnan.H"
#include "addToRunTimeSelectionTable.H"
#include "physicoChemicalConstants.H"
#include "electrochemicalDimensions.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace edlModels
{
    defineTypeNameAndDebug(modifiedDonnan, 0);
    addToRunTimeSelectionTable(edlModel, modifiedDonnan, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::edlModels::modifiedDonnan::modifiedDonnan
(
    const dictionary& dict,
    const edlContext& ctx
)
:
    edlModel(ctx),
    Cm_
    (
        "Cm",
        dimCapacitance/dimVolume,
        dict.subDict(typeName + "Coeffs")
    ),
    muAtt_
    (
        dimensionedScalar
        (
            "muAtt",
            dimless,
            dict.subDict(typeName + "Coeffs")
        ).value()
    ),
    eMu_(Foam::exp(muAtt_)),
    beta_
    (
        dimensionedScalar
        (
            "beta",
            2*constant::physicoChemical::F*Foam::exp(muAtt_)/(Cm_*ctx.VT)
        ).value()
    ),
    kappa_
    (
        (2*constant::physicoChemical::F/Cm_).value()*eMu_
    ),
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

    Info<< "    Cm = " << Cm_.value() << " F/m3, muAtt = " << muAtt_
        << ", beta = " << beta_ << " m3/mol" << endl;

    initialiseW0();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::edlModels::modifiedDonnan::correct()
{
    const scalar VTv = ctx_.VT.value();

    for (const label i : ctx_.cells)
    {
        const scalar ci = max(ctx_.c[i], ctx_.cMin);
        const scalar r  = (ctx_.phiS[i] - ctx_.V[i])/VTv;
        scalar x = VD_[i]/VTv;

        for (label it = 0; it < 100; ++it)
        {
            const scalar g  = x + beta_*ci*Foam::sinh(x) - r;
            const scalar gp = 1 + beta_*ci*Foam::cosh(x);
            scalar dx = -g/gp;
            dx = max(min(dx, scalar(2)), scalar(-2));  // damp huge steps
            x += dx;

            if (mag(dx) < 1e-13*(1 + mag(x)))
            {
                break;
            }
        }

        const scalar sh = Foam::sinh(x);
        const scalar ch = Foam::cosh(x);
        const scalar gp = 1 + beta_*ci*ch;

        VD_[i] = VTv*x;
        q_[i] = -ci*eMu_*sh;
        w_[i] =  ci*eMu_*ch;
        dqdV_[i] =  ci*eMu_*ch/(VTv*gp);
        dwdc_[i] =  eMu_*(ch + beta_*ci)/gp;
    }

    VD_.correctBoundaryConditions();
}


Foam::scalar Foam::edlModels::modifiedDonnan::potentialDrop
(
    const label celli
) const
{
    const scalar ci = max(ctx_.c[celli], ctx_.cMin);

    return VD_[celli] + kappa_*ci*Foam::sinh(VD_[celli]/ctx_.VT.value());
}


Foam::scalar Foam::edlModels::modifiedDonnan::uncharged(const scalar c) const
{
    return c*eMu_;
}


// ************************************************************************* //
