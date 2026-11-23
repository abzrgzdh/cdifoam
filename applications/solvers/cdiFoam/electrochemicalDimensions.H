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
    const dimensionSet dimCapacitance( dimElectricCharge/dimElectricPotential);
}

#endif
