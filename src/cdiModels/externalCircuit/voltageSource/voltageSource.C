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

#include "voltageSource.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace externalCircuits
{
    defineTypeNameAndDebug(voltageSource, 0);
    addToRunTimeSelectionTable(externalCircuit, voltageSource, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::externalCircuits::voltageSource::voltageSource(const dictionary& dict)
:
    externalCircuit(),
    Vext_(dict.subDict(typeName + "Coeffs").get<scalar>("Vext")),
    Rc_(dict.subDict(typeName + "Coeffs").getOrDefault<scalar>("Rc", 0))
{
    if (Rc_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "Rc must not be negative, not " << Rc_ << " ohm"
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::externalCircuits::voltageSource::coupled() const
{
    return Rc_ > 0;
}


Foam::scalar Foam::externalCircuits::voltageSource::phiE(const scalar t) const
{
    return 0.5*Vext_;
}


void Foam::externalCircuits::voltageSource::residual
(
    const scalar t,
    const scalar phiE,
    const scalar I,
    scalar& R,
    scalar& dRdPhiE,
    scalar& dRdI
) const
{
    R = phiE - (0.5*Vext_ - 0.5*Rc_*I);
    dRdPhiE = 1;
    dRdI = 0.5*Rc_;
}


void Foam::externalCircuits::voltageSource::bounds
(
    const scalar t,
    scalar& phiLo,
    scalar& phiHi
) const
{
    phiLo = min(scalar(0), 0.5*Vext_);
    phiHi = max(scalar(0), 0.5*Vext_);
}


void Foam::externalCircuits::voltageSource::describe
(
    Ostream& os,
    const scalar t
) const
{
    os  << "voltageSource: Vext = " << Vext_ << " V (phiE = " << 0.5*Vext_
        << " V), Rc = " << Rc_ << " ohm";

    if (mag(Vext_) < SMALL)
    {
        os  << nl << "    Vext = 0: discharge / short circuit (nothing is "
            << "driven from a fresh, uncharged state)";
    }
}


// ************************************************************************* //
