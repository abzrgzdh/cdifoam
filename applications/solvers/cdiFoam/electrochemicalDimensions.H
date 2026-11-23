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

Description
    Dimension sets of the electrochemical quantities used by cdiFoam.

\*---------------------------------------------------------------------------*/

#ifndef electrochemicalDimensions_H
#define electrochemicalDimensions_H

// TODO: Move to src/dimensions/

#include "dimensionSet.H"

// dimensionSet
// (
//     mass, length, time, temperature, moles, current, luminousIntensity
// )
//
// i.e.
//
// [kg m s K mol A cd]

namespace Foam
{
    // Electric charge: C = A*s
    const dimensionSet dimElectricCharge(dimCurrent*dimTime);

    // Electric potential: V = E/C = kg m^2 s^-3 A^-1
    const dimensionSet dimElectricPotential(dimEnergy/dimElectricCharge);

    // Capacitance: Farad = F = C/V = kg^-1 m^-2 s^4 A^2
    const dimensionSet dimCapacitance(dimElectricCharge/dimElectricPotential);
}

#endif
