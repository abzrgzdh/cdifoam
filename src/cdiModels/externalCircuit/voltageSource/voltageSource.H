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

Class
    Foam::externalCircuits::voltageSource

Group
    grpCDIModels

Description
    Voltage source Vext with a series (contact) resistance Rc between two
    electrodes, the positive and the negative terminal:

        V_cell = phi_+ - phi_- = Vext - Rc I_+

    (Hemmatifar et al. 2015, Eq. 16; I_+ is the current into the positive
    electrode, the one that adsorbs anions). The second equation is the one
    of an isolated cell, I_+ + I_- = 0: it fixes the common potential of the
    electrodes relative to the ionic potential of the electrolyte, which is
    what makes the model valid for cells with different electrodes (for a
    symmetric cell it gives phi_+ = -phi_- = V_cell/2). Vext = 0 is the
    short circuit of the discharge, Rc = 0 the ideal source; Vext may be
    negative.

Usage
    constant/circuitProperties
    \verbatim
    externalCircuit     voltageSource;

    voltageSourceCoeffs
    {
        positive    anode;      // electrode regions of the two terminals
        negative    cathode;
        Vext        1.0;        // external (cell) voltage [V]
        Rc          4.7;        // series resistance [ohm]; 0 = ideal source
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

        //- The positive and the negative terminal
        wordList terminals_;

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

        virtual const wordList& terminals() const { return terminals_; }

        //- +-Vext/2
        virtual void potentials(const scalar t, List<scalar>& phi) const;

        virtual void residual
        (
            const scalar t,
            const UList<scalar>& phi,
            const UList<scalar>& I,
            List<scalar>& R,
            scalarSquareMatrix& dRdPhi,
            scalarSquareMatrix& dRdI
        ) const;

        //- +-|Vext|
        virtual void bounds
        (
            const scalar t,
            scalar& phiLo,
            scalar& phiHi
        ) const;

        virtual void describe(Ostream& os, const scalar t) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace externalCircuits
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
