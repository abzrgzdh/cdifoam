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
    Foam::externalCircuit

Group
    grpCDIModels

Description
    Abstract base class of the external circuits of cdiFoam.

    The electrodes are equipotential (ideal conductors); the circuit fixes
    their potential phiE. The model is solved on the half cell between the
    symmetry plane and one electrode, so the cell voltage is V_cell = 2 phiE
    and the current I of the half cell is the current of the whole cell.

    A circuit is one scalar equation

        R(phiE, I, t) = 0

    between the electrode potential, the cell current (positive while
    charging, I = -dQ/dt of the charge Q stored in the electrode) and the
    time. The solver iterates it with Newton's method inside the outer loop
    of every time step. The current depends on phiE through the discretised
    cell, with the sensitivity dI/dphiE that the solver obtains from the
    linearised potential equation, so the Newton step is

        dphiE = -R/(dR/dphiE + dR/dI dI/dphiE)

    A circuit has to provide R, dR/dphiE and dR/dI. If R does not involve I
    (coupled() is false) phiE is an explicit function of the time, the solver
    does not compute the current inside the iteration and does not need the
    sensitivity.

    Examples (the sign convention of I is that of the solver)
    \verbatim
        voltage source, series resistance Rc:
            R = phiE - (Vext - Rc I)/2       dR/dphiE = 1,  dR/dI = Rc/2
        ideal voltage source:
            R = phiE - Vext/2                dR/dphiE = 1,  dR/dI = 0
        constant current I0:
            R = I - I0                       dR/dphiE = 0,  dR/dI = 1
    \endverbatim

    Adding a circuit
    \verbatim
        1. derive from externalCircuit, TypeName("myCircuit")
        2. constructor (const dictionary&); read dict.subDict("myCircuitCoeffs")
        3. implement coupled(), phiE(), residual(), bounds(), describe()
        4. defineTypeNameAndDebug + addToRunTimeSelectionTable
           (externalCircuit, myCircuit, dictionary) in myCircuit.C and add
           the file to Make/files
        5. externalCircuit myCircuit;  in constant/circuitProperties
    \endverbatim

SourceFiles
    externalCircuit.C
    externalCircuitNew.C

\*---------------------------------------------------------------------------*/

#ifndef externalCircuit_H
#define externalCircuit_H

#include "dictionary.H"
#include "scalar.H"
#include "Ostream.H"
#include "runTimeSelectionTables.H"
#include "autoPtr.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class externalCircuit Declaration
\*---------------------------------------------------------------------------*/

class externalCircuit
{
    // Private Member Functions

        //- No copy construct
        externalCircuit(const externalCircuit&) = delete;

        //- No copy assignment
        void operator=(const externalCircuit&) = delete;


public:

    //- Runtime type information
    TypeName("externalCircuit");


    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            externalCircuit,
            dictionary,
            (
                const dictionary& dict
            ),
            (dict)
        );


    // Selectors

        //- Select the circuit named by externalCircuit in dict
        static autoPtr<externalCircuit> New(const dictionary& dict);


    // Constructors

        //- Default construct
        externalCircuit() = default;


    //- Destructor
    virtual ~externalCircuit() = default;


    // Member Functions

        //- Does the circuit equation involve the current? If so, phiE is
        //  solved with the sensitivity dI/dphiE in every outer iteration
        virtual bool coupled() const = 0;

        //- Electrode potential at time t [V]: its value if the circuit is
        //  not coupled, the starting value of the iteration otherwise
        virtual scalar phiE(const scalar t) const = 0;

        //- The circuit equation R(phiE, I, t) and its partial derivatives
        virtual void residual
        (
            const scalar t,
            const scalar phiE,
            const scalar I,
            scalar& R,
            scalar& dRdPhiE,
            scalar& dRdI
        ) const = 0;

        //- Bounds of phiE during the Newton iteration [V]; the solver widens
        //  the upper bound to the potential stored in the double layers
        virtual void bounds
        (
            const scalar t,
            scalar& phiLo,
            scalar& phiHi
        ) const = 0;

        //- One-line description for the solver log
        virtual void describe(Ostream& os, const scalar t) const = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
