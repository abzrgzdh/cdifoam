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
    Foam::edlModel

Group
    grpCDIModels

Description
    Abstract base class of the electric-double-layer (EDL) closures of cdiFoam.

    The solver does not know how the micropores (or the diffuse layer) store
    charge and salt. It only needs, in every electrode cell, the stored charge
    q and salt w [mol/m3 of micropore volume] and two derivatives that
    linearise them:

        q(c, phiS - V)   net charge in the micropores
                         (the sign is that of the stored counter-ions of a
                         positive phiS - V, i.e. q < 0 while charging)
        w(c, phiS - V)   salt (sum of both ions) in the micropores
        dqdV  = dq/dV|c,   dwdc = dw/dc|V      [mol/(m3 V)] and [-]

    where phiS is the potential of the solid (electrode) matrix and V the
    ionic potential of the solution in the macropores. The closure depends on
    the two potentials only through the difference phiS - V, so the solver
    can shift V and phiS together (dq/dphiS = -dq/dV); this is what the
    external-circuit iteration relies on.

    Everything else is the business of the model: its parameters
    (<model>Coeffs of constant/edlProperties), its internal state fields,
    which are read from and written to the time directories (e.g. VD of
    modifiedDonnan), and the algebraic or ODE closure that gives q and w.

    A model creates and registers the fields q, w, qOld, wOld, dqdV, dwdc and
    w0 (w of the uncharged electrode in equilibrium with the reference
    concentration cRef: the reference of the stored-salt diagnostics). The
    function objects take q, w and w0 from the registry and know nothing else
    about the model.

    Adding a model
    \verbatim
        1. derive from edlModel, TypeName("myModel")
        2. constructor (const dictionary&, const edlContext&); read
           dict.subDict("myModelCoeffs"); call initialiseW0() at its end
        3. implement correct(), potentialDrop(), uncharged()
        4. defineTypeNameAndDebug + addToRunTimeSelectionTable
           (edlModel, myModel, dictionary) in myModel.C and add the file to
           Make/files
        5. doubleLayerModel myModel;  in constant/edlProperties
    \endverbatim

SourceFiles
    edlModel.C
    edlModelNew.C

\*---------------------------------------------------------------------------*/

#ifndef edlModel_H
#define edlModel_H

#include "fvMesh.H"
#include "volFields.H"
#include "dictionary.H"
#include "dimensionedScalar.H"
#include "runTimeSelectionTables.H"
#include "autoPtr.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                          Struct edlContext Declaration
\*---------------------------------------------------------------------------*/

//- What the solver hands to an EDL model: the fields it reads (never owned
//  by the model) and the constants of the transport equations
struct edlContext
{
    //- The mesh
    const fvMesh& mesh;

    //- Salt concentration in the macropores [mol/m3]
    const volScalarField& c;

    //- Ionic potential of the solution in the macropores [V]
    const volScalarField& V;

    //- Potential of the solid (electrode) matrix [V], set by the circuit
    const volScalarField& phiS;

    //- Cells where the closure is solved (the electrode cellZone)
    const labelList& cells;

    //- Thermal voltage kT/e [V]
    const dimensionedScalar& VT;

    //- Reference (inlet) concentration [mol/m3]
    const scalar cRef;

    //- Lower bound of c inside the closure [mol/m3]
    const scalar cMin;
};


/*---------------------------------------------------------------------------*\
                           Class edlModel Declaration
\*---------------------------------------------------------------------------*/

class edlModel
{
    // Private Member Functions

        //- No copy construct
        edlModel(const edlModel&) = delete;

        //- No copy assignment
        void operator=(const edlModel&) = delete;


protected:

    // Protected Data

        //- Solver data
        const edlContext ctx_;

        //- Micropore charge [mol/m3]
        volScalarField q_;

        //- Micropore salt [mol/m3]
        volScalarField w_;

        //- Previous time level of q and w
        volScalarField qOld_;
        volScalarField wOld_;

        //- dq/dV at fixed c [mol/(m3 V)]
        volScalarField dqdV_;

        //- dw/dc at fixed V [-]
        volScalarField dwdc_;

        //- Salt of the uncharged electrode at cRef [mol/m3]
        volScalarField w0_;


    // Protected Member Functions

        //- A registered, unwritten, zero-initialised field
        static volScalarField makeField
        (
            const fvMesh& mesh,
            const word& name,
            const dimensionSet& dims
        );

        //- Fill w0 with uncharged(cRef); call at the end of the constructor
        //  of the derived class
        void initialiseW0();


public:

    //- Runtime type information
    TypeName("edlModel");


    // Declare run-time constructor selection table

        declareRunTimeSelectionTable
        (
            autoPtr,
            edlModel,
            dictionary,
            (
                const dictionary& dict,
                const edlContext& ctx
            ),
            (dict, ctx)
        );


    // Selectors

        //- Select the model named by doubleLayerModel in dict
        static autoPtr<edlModel> New
        (
            const dictionary& dict,
            const edlContext& ctx
        );


    // Constructors

        //- Construct, creating the fields shared by all models
        edlModel(const edlContext& ctx);


    //- Destructor
    virtual ~edlModel() = default;


    // Member Functions

        // Access

            const volScalarField& q() const { return q_; }
            const volScalarField& w() const { return w_; }
            const volScalarField& qOld() const { return qOld_; }
            const volScalarField& wOld() const { return wOld_; }
            const volScalarField& dqdV() const { return dqdV_; }
            const volScalarField& dwdc() const { return dwdc_; }
            const volScalarField& w0() const { return w0_; }

        // Closure

            //- Evaluate the closure for the current c, V and phiS: update the
            //  internal state, q, w, dqdV and dwdc in the electrode cells
            virtual void correct() = 0;

            //- phiS - V in cell celli that is in equilibrium with the stored
            //  state (internal state and c) of that cell [V]. Restart: V is
            //  rebuilt as phiS minus this
            virtual scalar potentialDrop(const label celli) const = 0;

            //- Salt in the micropores of the uncharged electrode in
            //  equilibrium with the concentration c [mol/m3]
            virtual scalar uncharged(const scalar c) const = 0;

            //- Start of a time step: remember q and w of the previous level
            void storeOldTimes();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
