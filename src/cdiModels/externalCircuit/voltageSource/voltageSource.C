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
    terminals_(2),
    Vext_(dict.subDict(typeName + "Coeffs").get<scalar>("Vext")),
    Rc_(dict.subDict(typeName + "Coeffs").getOrDefault<scalar>("Rc", 0))
{
    const dictionary& coeffs = dict.subDict(typeName + "Coeffs");

    terminals_[0] = coeffs.get<word>("positive");
    terminals_[1] = coeffs.get<word>("negative");

    if (terminals_[0] == terminals_[1])
    {
        FatalIOErrorInFunction(coeffs)
            << "positive and negative must be different electrodes, not "
            << "both " << terminals_[0] << nl
            << exit(FatalIOError);
    }

    if (Rc_ < 0)
    {
        FatalIOErrorInFunction(coeffs)
            << "Rc must not be negative, not " << Rc_ << " ohm"
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::externalCircuits::voltageSource::potentials
(
    const scalar t,
    List<scalar>& phi
) const
{
    phi.setSize(2);
    phi[0] = 0.5*Vext_;
    phi[1] = -0.5*Vext_;
}


void Foam::externalCircuits::voltageSource::residual
(
    const scalar t,
    const UList<scalar>& phi,
    const UList<scalar>& I,
    List<scalar>& R,
    scalarSquareMatrix& dRdPhi,
    scalarSquareMatrix& dRdI
) const
{
    R.setSize(2);
    dRdPhi.setSize(2);
    dRdI.setSize(2);
    dRdPhi = Zero;
    dRdI = Zero;

    // cell voltage
    R[0] = phi[0] - phi[1] - (Vext_ - Rc_*I[0]);
    dRdPhi(0, 0) = 1;
    dRdPhi(0, 1) = -1;
    dRdI(0, 0) = Rc_;

    // isolated cell
    R[1] = I[0] + I[1];
    dRdI(1, 0) = 1;
    dRdI(1, 1) = 1;
}


void Foam::externalCircuits::voltageSource::bounds
(
    const scalar t,
    scalar& phiLo,
    scalar& phiHi
) const
{
    phiLo = -mag(Vext_);
    phiHi = mag(Vext_);
}


void Foam::externalCircuits::voltageSource::describe
(
    Ostream& os,
    const scalar t
) const
{
    os  << "voltageSource: Vext = " << Vext_ << " V, Rc = " << Rc_
        << " ohm, positive terminal " << terminals_[0]
        << ", negative terminal " << terminals_[1];

    if (mag(Vext_) < SMALL)
    {
        os  << nl << "    Vext = 0: discharge / short circuit (nothing is "
            << "driven from a fresh, uncharged state)";
    }
}


// ************************************************************************* //
