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
    Foam::externalCircuit

Group
    grpCDIModels

Description
    Abstract base class of the external circuits of cdiFoam.

    The electrodes are equipotential (ideal conductors) regions of the mesh;
    the circuit connects some of them, its terminals, and fixes their
    potentials phi_k [V] (phiS of the region k, relative to the ionic
    potential reference V = 0 of the solution at the inlet and outlet). With
    I_k the current that flows from the circuit into the electrode k
    (I_k = dQ_k/dt of the charge Q_k stored in the electrode matrix,
    Q_k = -F int p_m sum_i z_i c_m,i dV, positive while the electrode
    charges positively), a circuit is one equation per terminal

        R_k(phi, I, t) = 0,    k = 1 .. number of terminals

    between the potentials, the currents and the time. The solver iterates
    it with Newton's method inside the outer loop of every time step. The
    currents depend on the potentials through the discretised cell, with the
    sensitivities dI_k/dphi_l that the solver obtains from the linearised
    potential equations (one per terminal), so the Newton step is

        (dR/dphi + dR/dI dI/dphi) dphi = -R

    A circuit has to provide R, dR/dphi (matrix) and dR/dI (matrix). It also
    has to state that the cell as a whole does not exchange charge with its
    surroundings, e.g. I_1 + I_2 = 0 for the two terminals of a cell: this
    equation is what fixes the potential of an asymmetric cell relative to
    the ionic potential of the electrolyte.

    Examples (sign convention of I as above)
    \verbatim
        voltage source of two terminals, series resistance Rc:
            R_1 = phi_+ - phi_- - (Vext - Rc I_+)     cell voltage
            R_2 = I_+ + I_-                           isolated cell
    \endverbatim

    Adding a circuit
    \verbatim
        1. derive from externalCircuit, TypeName("myCircuit")
        2. constructor (const dictionary&); read dict.subDict("myCircuitCoeffs")
        3. implement terminals(), potentials(), residual(), bounds(),
           describe()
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
#include "scalarMatrices.H"
#include "wordList.H"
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

        //- Names of the electrode regions connected by the circuit: the
        //  terminals, in the order of the vectors phi, I and R
        virtual const wordList& terminals() const = 0;

        //- Potentials of the terminals at time t [V]: the starting values of
        //  the iteration
        virtual void potentials(const scalar t, List<scalar>& phi) const = 0;

        //- The circuit equations R(phi, I, t) and their partial derivatives
        //  dR_k/dphi_l and dR_k/dI_l
        virtual void residual
        (
            const scalar t,
            const UList<scalar>& phi,
            const UList<scalar>& I,
            List<scalar>& R,
            scalarSquareMatrix& dRdPhi,
            scalarSquareMatrix& dRdI
        ) const = 0;

        //- Bounds of the potentials during the Newton iteration [V]; the
        //  solver widens them to the potential stored in the double layers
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
