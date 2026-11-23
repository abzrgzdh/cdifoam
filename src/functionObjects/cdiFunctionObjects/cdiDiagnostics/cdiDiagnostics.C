/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | www.openfoam.com
    \\  /    A nd           |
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

#include "cdiDiagnostics.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "surfaceFields.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(cdiDiagnostics, 0);
    addToRunTimeSelectionTable(functionObject, cdiDiagnostics, dictionary);
}
}

static const Foam::scalar cMin = 1e-9;

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::functionObjects::cdiDiagnostics::cdiDiagnostics
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    fvMeshFunctionObject(name, runTime, dict),
    writeFile(obr_, name, typeName, dict),
    electrodeZoneName_("electrode"),
    outletName_("outlet"),
    lastIndex_(-1),
    GammaOut_(0),
    cOutFlux_(0),
    cOutArea_(0),
    GammaVol_(0),
    GammaInv_(0),
    Sigma_(0),
    I_(0)
{
    read(dict);
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

bool Foam::functionObjects::cdiDiagnostics::read(const dictionary& dict)
{
    fvMeshFunctionObject::read(dict);
    writeFile::read(dict);

    electrodeZoneName_ = dict.getOrDefault<word>("electrodeZone", "electrode");
    outletName_ = dict.getOrDefault<word>("outletPatch", "outlet");

    p_.read(mesh_, dict);

    const label zoneID = mesh_.cellZones().findZoneID(electrodeZoneName_);
    if (zoneID < 0)
    {
        FatalErrorInFunction
            << "cellZone '" << electrodeZoneName_ << "' not found. Available: "
            << mesh_.cellZones().names() << nl
            << exit(FatalError);
    }
    electrodeCells_ = mesh_.cellZones()[zoneID];

    if (mesh_.boundaryMesh().findPatchID(outletName_) < 0)
    {
        FatalErrorInFunction
            << "patch '" << outletName_ << "' not found" << nl
            << exit(FatalError);
    }

    eps_.setSize(mesh_.nCells());
    eps_ = 1.0;
    for (const label celli : electrodeCells_)
    {
        eps_[celli] = p_.Pma;
    }

    if (Pstream::master())
    {
        writeFileHeader(file());
    }

    // fields exist when the function objects are created inside the time loop
    initialise();

    return true;
}


void Foam::functionObjects::cdiDiagnostics::writeFileHeader(Ostream& os)
{
    writeHeader
    (
        os,
        "CDI diagnostics (per total electrode mass, both electrodes)"
    );
    writeCommented(os, "Time");
    writeTabbed(os, "c_out_flux/c0");
    writeTabbed(os, "c_out_area/c0");
    writeTabbed(os, "Gamma_vol[mg/g]");
    writeTabbed(os, "Gamma_out[mg/g]");
    writeTabbed(os, "Gamma_inv[mg/g]");
    writeTabbed(os, "Sigma[C/g]");
    writeTabbed(os, "I_ext[A]");
    writeTabbed(os, "balance[mg/g]");
    os << endl;

    writtenHeader_ = true;
}


void Foam::functionObjects::cdiDiagnostics::state
(
    scalarField& q,
    scalar& GammaVol,
    scalar& GammaInv,
    scalar& Sigma
) const
{
    const volScalarField& c = lookupObject<volScalarField>("c");
    const volScalarField& pD = lookupObject<volScalarField>("pD");

    const scalar eMu = Foam::exp(p_.Mu);
    const scalar w0 = p_.c0*eMu;
    const scalarField& V = mesh_.V();

    q.setSize(mesh_.nCells());
    q = 0.0;

    scalar sumVol = 0, sumQ = 0, sumInv = 0;

    for (const label i : electrodeCells_)
    {
        const scalar ci = max(c[i], cMin);
        const scalar x = pD[i]/p_.VT;
        const scalar area = V[i]/p_.thickness;

        q[i] = -ci*eMu*Foam::sinh(x);
        const scalar w = ci*eMu*Foam::cosh(x);

        sumVol += 2*p_.Pmi*(w - w0)*area;
        sumQ += 2*p_.F*p_.Pmi*q[i]*area;
    }

    forAll(c, i)
    {
        sumInv += eps_[i]*(c[i] - p_.c0)*V[i]/p_.thickness;
    }

    reduce(sumVol, sumOp<scalar>());
    reduce(sumQ, sumOp<scalar>());
    reduce(sumInv, sumOp<scalar>());

    // [mol] -> [mg/g]; the model is the half cell: x2 for both half cells
    const scalar toMgPerG = p_.W*p_.Mw/p_.mtot*1e3;

    GammaVol = toMgPerG*sumVol;            // "2 p_m" = the two electrodes
    GammaInv = 2*toMgPerG*sumInv;
    Sigma = mag(p_.W*sumQ)/(p_.mtot*1e3);  // C/g
}


bool Foam::functionObjects::cdiDiagnostics::initialise()
{
    if (!foundObject<volScalarField>("c") || !foundObject<volScalarField>("pD"))
    {
        return false;       // retry on the first update
    }

    state(qPrev_, GammaVol_, GammaInv_, Sigma_);

    // The balance starts at zero (also after a restart)
    GammaOut_ = GammaVol_ + GammaInv_;
    I_ = 0;
    lastIndex_ = mesh_.time().timeIndex();
    return true;
}


void Foam::functionObjects::cdiDiagnostics::update()
{
    if (lastIndex_ == mesh_.time().timeIndex())
    {
        return;
    }

    if (lastIndex_ < 0 && !initialise())
    {
        return;
    }

    const volScalarField& c = lookupObject<volScalarField>("c");
    const surfaceScalarField& phi = lookupObject<surfaceScalarField>("phi");

    const scalar dt = mesh_.time().deltaTValue();

    scalarField q;
    state(q, GammaVol_, GammaInv_, Sigma_);

    // External current = -d/dt of the charge stored in the electrode
    // (one half cell)
    {
        const scalarField& V = mesh_.V();
        scalar dQ = 0;
        for (const label i : electrodeCells_)
        {
            dQ += 2*p_.F*p_.Pmi*(q[i] - qPrev_[i])/dt*V[i]/p_.thickness;
        }
        reduce(dQ, sumOp<scalar>());
        I_ = -p_.W*dQ;
    }
    qPrev_ = q;

    // outlet: flux-weighted and area-weighted concentration
    const label patchi = mesh_.boundaryMesh().findPatchID(outletName_);
    const scalarField phiO(phi.boundaryField()[patchi]);
    const scalarField cO(c.boundaryField()[patchi]);
    const scalarField magSf(mesh_.boundary()[patchi].magSf());

    scalar fluxSum = sum(phiO);
    scalar fluxC = sum(phiO*cO);
    scalar areaSum = sum(magSf);
    scalar areaC = sum(magSf*cO);
    reduce(fluxSum, sumOp<scalar>());
    reduce(fluxC, sumOp<scalar>());
    reduce(areaSum, sumOp<scalar>());
    reduce(areaC, sumOp<scalar>());

    cOutFlux_ = fluxC/max(mag(fluxSum), SMALL);
    cOutArea_ = areaC/max(areaSum, SMALL);

    // salt removed from the stream; Q_total = 2 Q_half
    const scalar Qhalf = p_.W/p_.thickness*fluxSum;
    GammaOut_ += 2*Qhalf*(p_.c0 - cOutFlux_)*dt*p_.Mw/p_.mtot*1e3;

    lastIndex_ = mesh_.time().timeIndex();
}


bool Foam::functionObjects::cdiDiagnostics::execute()
{
    update();
    return true;
}


bool Foam::functionObjects::cdiDiagnostics::write()
{
    update();

    const scalar balance = GammaVol_ + GammaInv_ - GammaOut_;

    Log << type() << " " << name() << " write:" << nl
        << "    Gamma_vol = " << GammaVol_ << " mg/g, balance = " << balance
        << " mg/g, I = " << I_ << " A" << endl;

    if (Pstream::master())
    {
        writeCurrentTime(file());
        file()
            << tab << cOutFlux_/p_.c0
            << tab << cOutArea_/p_.c0
            << tab << GammaVol_
            << tab << GammaOut_
            << tab << GammaInv_
            << tab << Sigma_
            << tab << I_
            << tab << balance
            << endl;
    }

    return true;
}

// ************************************************************************* //
