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


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::edlModels::modifiedDonnan::charge
(
    const UList<scalar>& ci,
    const scalar x
) const
{
    const electrolyte& elec = ctx_.elec;

    scalar sigma = 0;

    forAll(ci, j)
    {
        sigma += elec.z(j)*ci[j]*eMu_[j]*Foam::exp(-elec.z(j)*x);
    }

    return sigma;
}


Foam::scalar Foam::edlModels::modifiedDonnan::solveX
(
    const UList<scalar>& ci,
    const scalar r,
    scalar x
) const
{
    const electrolyte& elec = ctx_.elec;

    for (label it = 0; it < 100; ++it)
    {
        scalar sigma = 0, S2 = 0;

        forAll(ci, j)
        {
            const scalar cmj =
                ci[j]*eMu_[j]*Foam::exp(-elec.z(j)*x);

            sigma += elec.z(j)*cmj;
            S2 += sqr(elec.z(j))*cmj;
        }

        const scalar g = x - kappa_*sigma - r;
        const scalar gp = 1 + kappa_*S2;

        // Damp huge steps
        const scalar dx = max(min(-g/gp, scalar(2)), scalar(-2));
        x += dx;

        if (mag(dx) < 1e-13*(1 + mag(x)))
        {
            break;
        }
    }

    return x;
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
    muAtt_(ctx.elec.size()),
    eMu_(ctx.elec.size()),
    kappa_
    (
        constant::physicoChemical::F.value()
       /(Cm_.value()*ctx.elec.VT().value())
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
    const dictionary& coeffs = dict.subDict(typeName + "Coeffs");
    const electrolyte& elec = ctx.elec;

    if (Cm_.value() <= 0)
    {
        FatalIOErrorInFunction(coeffs)
            << "Cm must be positive" << nl << exit(FatalIOError);
    }

    if (coeffs.isDict("muAtt"))
    {
        const dictionary& md = coeffs.subDict("muAtt");

        forAll(elec.names(), i)
        {
            muAtt_[i] = md.get<scalar>(elec.names()[i]);
        }
    }
    else
    {
        muAtt_ = coeffs.get<scalar>("muAtt");
    }

    forAll(muAtt_, i)
    {
        eMu_[i] = Foam::exp(muAtt_[i]);
    }

    Info<< "    Cm = " << Cm_.value() << " F/m3, muAtt = " << muAtt_
        << ", kappa = " << kappa_ << " m3/mol" << endl;

    initialiseReference();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::edlModels::modifiedDonnan::correct()
{
    const electrolyte& elec = ctx_.elec;
    const label nSpecies = elec.size();
    const scalar VTv = elec.VT().value();

    List<scalar> ci(nSpecies);

    forAll(VD_, i)
    {
        for (label j = 0; j < nSpecies; ++j)
        {
            ci[j] = max(ctx_.c[j][i], ctx_.cMin);
        }

        const scalar r = (ctx_.phiS[i] - ctx_.V[i])/VTv;
        const scalar x = solveX(ci, r, VD_[i]/VTv);

        scalar sigma = 0, S2 = 0;

        for (label j = 0; j < nSpecies; ++j)
        {
            const scalar cmj = ci[j]*eMu_[j]*Foam::exp(-elec.z(j)*x);

            cm_[j][i] = cmj;
            sigma += elec.z(j)*cmj;
            S2 += sqr(elec.z(j))*cmj;
        }

        const scalar gp = 1 + kappa_*S2;

        for (label j = 0; j < nSpecies; ++j)
        {
            dcmdc_[j][i] =
                cm_[j][i]/ci[j]*(1 - elec.z(j)*kappa_*sigma/gp);
        }

        VD_[i] = VTv*x;
        qm_[i] = 0.5*sigma;
        dqmdV_[i] = 0.5*S2/(VTv*gp);
    }

    VD_.correctBoundaryConditions();
}


Foam::scalar Foam::edlModels::modifiedDonnan::potentialDrop
(
    const label celli
) const
{
    const electrolyte& elec = ctx_.elec;

    List<scalar> ci(elec.size());

    forAll(ci, j)
    {
        ci[j] = max(ctx_.c[j][celli], ctx_.cMin);
    }

    const scalar VTv = elec.VT().value();
    const scalar x = VD_[celli]/VTv;

    return VTv*(x - kappa_*charge(ci, x));
}


void Foam::edlModels::modifiedDonnan::uncharged
(
    const UList<scalar>& c,
    List<scalar>& cm
) const
{
    const electrolyte& elec = ctx_.elec;

    List<scalar> ci(c);

    forAll(ci, j)
    {
        ci[j] = max(ci[j], ctx_.cMin);
    }

    const scalar x = solveX(ci, 0, 0);

    forAll(cm, j)
    {
        cm[j] = ci[j]*eMu_[j]*Foam::exp(-elec.z(j)*x);
    }
}


// ************************************************************************* //
