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

#include "electrolyte.H"
#include "electrochemicalDimensions.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::electrolyte::electrolyte(const dictionary& dict)
:
    VT_("VT", dimElectricPotential, dict)
{
    const dictionary& species = dict.subDict("species");

    for (const entry& e : species)
    {
        if (!e.isDict())
        {
            FatalIOErrorInFunction(species)
                << "Entry '" << e.keyword() << "' of 'species' is not a "
                << "dictionary" << nl
                << exit(FatalIOError);
        }

        const dictionary& sd = e.dict();

        names_.append(word(e.keyword()));
        z_.append(sd.get<scalar>("z"));
        D_.append(dimensionedScalar("D", dimViscosity, sd).value());
        c0_.append(dimensionedScalar("c0", dimMoles/dimVolume, sd).value());

        const label i = names_.size() - 1;

        if (mag(z_[i]) < SMALL)
        {
            FatalIOErrorInFunction(sd)
                << "Species " << names_[i] << " has no charge: the "
                << "electrolyte holds ions only" << nl
                << exit(FatalIOError);
        }
        if (D_[i] <= 0)
        {
            FatalIOErrorInFunction(sd)
                << "D of species " << names_[i] << " must be positive"
                << nl << exit(FatalIOError);
        }
        if (c0_[i] < 0)
        {
            FatalIOErrorInFunction(sd)
                << "c0 of species " << names_[i] << " must not be negative"
                << nl << exit(FatalIOError);
        }
    }

    if (names_.size() < 2)
    {
        FatalIOErrorInFunction(dict)
            << "An electrolyte needs at least two species (a cation and an "
            << "anion), not " << names_.size() << nl
            << exit(FatalIOError);
    }

    if (mag(charge(c0_)) > 1e-8*max(c0Sum(), SMALL))
    {
        FatalIOErrorInFunction(dict)
            << "The reference concentrations c0 are not electroneutral: "
            << "sum z_i c0_i = " << charge(c0_) << " mol/m3" << nl
            << exit(FatalIOError);
    }

    Info<< "Electrolyte: V_T = " << VT_.value() << " V, species (z, D, c0):"
        << endl;

    forAll(names_, i)
    {
        Info<< "    " << names_[i] << ": " << z_[i] << ", " << D_[i]
            << " m2/s, " << c0_[i] << " mol/m3" << endl;
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::electrolyte::c0Sum() const
{
    return sum(c0_);
}


Foam::scalar Foam::electrolyte::c0Max() const
{
    return max(c0_);
}


Foam::label Foam::electrolyte::find(const word& name) const
{
    return names_.find(name);
}


Foam::scalar Foam::electrolyte::charge(const UList<scalar>& ci) const
{
    scalar rho = 0;

    forAll(z_, i)
    {
        rho += z_[i]*ci[i];
    }

    return rho;
}


void Foam::electrolyte::neutralise
(
    List<scalar>& ci,
    const scalar cMin
) const
{
    scalar qPlus = 0, qMinus = 0;

    forAll(z_, i)
    {
        ci[i] = max(ci[i], cMin);

        if (z_[i] > 0)
        {
            qPlus += z_[i]*ci[i];
        }
        else
        {
            qMinus -= z_[i]*ci[i];
        }
    }

    const scalar qMean = 0.5*(qPlus + qMinus);

    const scalar fPlus = qMean/max(qPlus, SMALL);
    const scalar fMinus = qMean/max(qMinus, SMALL);

    forAll(z_, i)
    {
        ci[i] = max(ci[i]*(z_[i] > 0 ? fPlus : fMinus), cMin);
    }
}


// ************************************************************************* //
