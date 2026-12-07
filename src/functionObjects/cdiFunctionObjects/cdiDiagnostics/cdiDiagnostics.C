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

#include "cdiDiagnostics.H"
#include "addToRunTimeSelectionTable.H"
#include "IOdictionary.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "physicoChemicalConstants.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(cdiDiagnostics, 0);
    addToRunTimeSelectionTable(functionObject, cdiDiagnostics, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::functionObjects::cdiDiagnostics::cdiDiagnostics
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    timeFunctionObject(name, runTime),
    writeFile(runTime, name, typeName, dict),
    outletRegion_("gap"),
    outletPatch_("outlet"),
    W_(0.02),
    thickness_(2e-4),
    mtot_(1.42e-3),
    Mw_(74.55e-3),
    nu_(2),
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


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

const Foam::fvMesh& Foam::functionObjects::cdiDiagnostics::region
(
    const word& name
) const
{
    return time_.lookupObject<fvMesh>(name);
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

bool Foam::functionObjects::cdiDiagnostics::read(const dictionary& dict)
{
    timeFunctionObject::read(dict);
    writeFile::read(dict);

    electrodes_ = dict.get<wordList>("electrodeRegions");
    outletRegion_ = dict.getOrDefault<word>("outletRegion", "gap");
    outletPatch_ = dict.getOrDefault<word>("outletPatch", "outlet");

    // Case parameters: function-object dictionary, constant/cdiProperties,
    // default
    IOdictionary cdiProperties
    (
        IOobject
        (
            "cdiProperties",
            time_.constant(),
            time_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    auto optional = [&](const word& key, const scalar def) -> scalar
    {
        if (dict.found(key))
        {
            return dict.get<scalar>(key);
        }
        return cdiProperties.getOrDefault<scalar>(key, def);
    };

    W_ = optional("W", W_);
    thickness_ = optional("thickness", thickness_);
    mtot_ = optional("mtot", mtot_);

    {
        const dictionary& salt =
        (
            dict.found("salt")
          ? dict.subDict("salt")
          : cdiProperties.subOrEmptyDict("salt")
        );
        Mw_ = salt.getOrDefault<scalar>("Mw", Mw_);
        nu_ = salt.getOrDefault<scalar>("ionsPerUnit", nu_);
    }

    IOdictionary electrolyteProperties
    (
        IOobject
        (
            "electrolyteProperties",
            time_.constant(),
            time_,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    elec_.reset(new electrolyte(electrolyteProperties));

    cOutFluxI_.setSize(elec_->size(), 0.0);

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

    forAll(elec_->names(), i)
    {
        writeTabbed(os, "c_out_flux." + elec_->names()[i] + "/c0");
    }

    os << endl;

    writtenHeader_ = true;
}


void Foam::functionObjects::cdiDiagnostics::state
(
    scalar& GammaVol,
    scalar& GammaInv,
    scalarField& Q
) const
{
    const electrolyte& elec = elec_();
    const scalar F = constant::physicoChemical::F.value();

    Q.setSize(electrodes_.size());
    Q = 0.0;

    scalar sumVol = 0, sumInv = 0;

    // Stored ions of the electrodes and their charge
    forAll(electrodes_, k)
    {
        const fvMesh& mesh = region(electrodes_[k]);
        const scalarField& Vc = mesh.V();
        const scalarField& mic =
            mesh.lookupObject<volScalarField>("mic").primitiveField();

        scalar charge = 0;

        forAll(Vc, celli)
        {
            const scalar area = Vc[celli]/thickness_;

            for (label i = 0; i < elec.size(); ++i)
            {
                const scalar cm =
                    mesh.lookupObject<volScalarField>("cm." + elec.names()[i])
                       [celli];
                const scalar cm0 =
                    mesh.lookupObject<volScalarField>("cm0." + elec.names()[i])
                       [celli];

                sumVol += mic[celli]*(cm - cm0)*area;
                charge += F*mic[celli]*elec.z(i)*cm*area;
            }
        }

        reduce(charge, sumOp<scalar>());
        Q[k] = W_*charge;
    }

    // Salt of the macropores and of the gap, in all regions
    for (const word& name : time_.names<fvMesh>())
    {
        const fvMesh& mesh = region(name);
        const scalarField& Vc = mesh.V();
        const scalarField& eps =
            mesh.lookupObject<volScalarField>("eps").primitiveField();

        for (label i = 0; i < elec.size(); ++i)
        {
            const scalarField& ci =
                mesh.lookupObject<volScalarField>(elec.cName(i))
                   .primitiveField();

            forAll(Vc, celli)
            {
                sumInv += eps[celli]*(ci[celli] - elec.c0(i))
                         *Vc[celli]/thickness_;
            }
        }
    }

    reduce(sumVol, sumOp<scalar>());
    reduce(sumInv, sumOp<scalar>());

    // [mol] -> [mg/g]
    const scalar toMgPerG = W_*Mw_/(nu_*mtot_)*1e3;

    GammaVol = toMgPerG*sumVol;
    GammaInv = toMgPerG*sumInv;
}


bool Foam::functionObjects::cdiDiagnostics::initialise()
{
    // Fields registered by cdiFoam
    for (const word& name : electrodes_)
    {
        if (!time_.foundObject<fvMesh>(name))
        {
            return false;       // retry on the first update
        }

        const fvMesh& mesh = region(name);

        for (const word& species : elec_->names())
        {
            if
            (
                !mesh.foundObject<volScalarField>("cm." + species)
             || !mesh.foundObject<volScalarField>("cm0." + species)
            )
            {
                return false;
            }
        }
    }

    if
    (
        !time_.foundObject<fvMesh>(outletRegion_)
     || !region(outletRegion_).foundObject<surfaceScalarField>("phi")
    )
    {
        return false;
    }

    state(GammaVol_, GammaInv_, QPrev_);

    // The balance starts at zero (also after a restart)
    GammaOut_ = GammaVol_ + GammaInv_;
    I_ = 0;
    lastIndex_ = time_.timeIndex();

    return true;
}


void Foam::functionObjects::cdiDiagnostics::update()
{
    if (lastIndex_ == time_.timeIndex())
    {
        return;
    }

    if (lastIndex_ < 0 && !initialise())
    {
        return;
    }

    const electrolyte& elec = elec_();
    const scalar dt = time_.deltaTValue();

    scalarField Q;
    state(GammaVol_, GammaInv_, Q);

    // Charge stored in an electrode (averaged over the electrodes) and its
    // rate: the external current of a cell without Faradaic reactions
    {
        scalar sumQ = 0, dQ = 0;

        forAll(Q, k)
        {
            sumQ += mag(Q[k]);
            dQ += mag(Q[k]) - mag(QPrev_[k]);
        }

        Sigma_ = 0.5*sumQ/(mtot_*1e3);    // C/g
        I_ = 0.5*dQ/dt;
    }

    QPrev_ = Q;

    // Outlet: flux-weighted and area-weighted concentrations
    const fvMesh& mesh = region(outletRegion_);
    const label patchi = mesh.boundaryMesh().findPatchID(outletPatch_);

    if (patchi < 0)
    {
        FatalErrorInFunction
            << "patch '" << outletPatch_ << "' not found in region "
            << outletRegion_ << nl << exit(FatalError);
    }

    const scalarField phiO
    (
        mesh.lookupObject<surfaceScalarField>("phi").boundaryField()[patchi]
    );
    const scalarField magSf(mesh.boundary()[patchi].magSf());

    scalar fluxSum = sum(phiO);
    scalar areaSum = sum(magSf);
    reduce(fluxSum, sumOp<scalar>());
    reduce(areaSum, sumOp<scalar>());

    scalar cOutFluxSum = 0, cOutAreaSum = 0, c0Sum = 0, removed = 0;

    for (label i = 0; i < elec.size(); ++i)
    {
        const scalarField cO
        (
            mesh.lookupObject<volScalarField>(elec.cName(i))
               .boundaryField()[patchi]
        );

        scalar fluxC = sum(phiO*cO);
        scalar areaC = sum(magSf*cO);
        reduce(fluxC, sumOp<scalar>());
        reduce(areaC, sumOp<scalar>());

        cOutFluxI_[i] = fluxC/max(mag(fluxSum), SMALL);

        cOutFluxSum += cOutFluxI_[i];
        cOutAreaSum += areaC/max(areaSum, SMALL);
        c0Sum += elec.c0(i);
        removed += elec.c0(i) - cOutFluxI_[i];
    }

    cOutFlux_ = cOutFluxSum/max(c0Sum, SMALL);
    cOutArea_ = cOutAreaSum/max(c0Sum, SMALL);

    // Salt removed from the stream; Q = flow rate of the cell
    const scalar Qflow = W_/thickness_*fluxSum;
    GammaOut_ += Qflow*removed/nu_*dt*Mw_/mtot_*1e3;

    lastIndex_ = time_.timeIndex();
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
            << tab << cOutFlux_
            << tab << cOutArea_
            << tab << GammaVol_
            << tab << GammaOut_
            << tab << GammaInv_
            << tab << Sigma_
            << tab << I_
            << tab << balance;

        forAll(cOutFluxI_, i)
        {
            file() << tab << cOutFluxI_[i]/max(elec_->c0(i), SMALL);
        }

        file() << endl;
    }

    return true;
}


// ************************************************************************* //
