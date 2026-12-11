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

Class
    Foam::externalCircuits::voltageSource

Group
    grpCDIModels

Description
    Voltage source Vext with a series (contact) resistance Rc:

        V_cell = Vext - Rc I,     V_cell = 2 phiE

    (Hemmatifar et al. 2015, Eq. 16). Vext = 0 is the short circuit of the
    discharge, Rc = 0 the ideal source (then phiE = Vext/2 and the circuit
    is not coupled to the current). Vext may be negative.

Usage
    constant/circuitProperties
    \verbatim
    externalCircuit     voltageSource;

    voltageSourceCoeffs
    {
        Vext    1.0;        // external (cell) voltage [V]
        Rc      4.7;        // series resistance [ohm]; 0 = ideal source
    }
    \endverbatim

SourceFiles
    voltageSource.C

\*---------------------------------------------------------------------------*/

#ifndef externalCircuits_voltageSource_H
#define externalCircuits_voltageSource_H

#include "externalCircuit.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace externalCircuits
{

/*---------------------------------------------------------------------------*\
                        Class voltageSource Declaration
\*---------------------------------------------------------------------------*/

class voltageSource
:
    public externalCircuit
{
    // Private Data

        //- External (cell) voltage [V]
        const scalar Vext_;

        //- Series resistance [ohm]
        const scalar Rc_;


public:

    //- Runtime type information
    TypeName("voltageSource");


    // Constructors

        //- Construct from the circuitProperties dictionary
        explicit voltageSource(const dictionary& dict);


    //- Destructor
    virtual ~voltageSource() = default;


    // Member Functions

        //- Coupled to the current if Rc > 0
        virtual bool coupled() const;

        //- Vext/2
        virtual scalar phiE(const scalar t) const;

        //- R = phiE - (Vext - Rc I)/2
        virtual void residual
        (
            const scalar t,
            const scalar phiE,
            const scalar I,
            scalar& R,
            scalar& dRdPhiE,
            scalar& dRdI
        ) const;

        //- Between 0 and Vext/2
        virtual void bounds
        (
            const scalar t,
            scalar& phiLo,
            scalar& phiHi
        ) const;

        //- Vext, Rc and the electrode potential
        virtual void describe(Ostream& os, const scalar t) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace externalCircuits
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
