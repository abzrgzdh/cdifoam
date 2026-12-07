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
    Foam::edlModel

Group
    grpCDIModels

Description
    Abstract base class of the electric-double-layer (EDL) closures of
    cdiFoam, for any number of ionic species of any valence.

    The solver does not know how the micropores (or the diffuse layer) store
    ions and charge. In every cell of an electrode region it needs, for each
    species i, the micropore concentration c_m,i, and the linearisation of
    the closure:

        c_m,i(c, V, phiS)   micropore concentration of the species i
        q_m = (1/2) sum_i z_i c_m,i
                            net charge density of the micropores: the q_m of
                            Hemmatifar et al. (2015), 2 q_m = c_m+ - c_m-
        dqmdV  = dq_m/dV|c      [mol/(m3 V)]
        dcmdc_i                 derivative of c_m,i with respect to c_i when
                                all macropore concentrations are scaled
                                together, c_j -> lambda c_j (a direction in
                                which the electroneutrality of the
                                macropores is kept), divided by c_i [-]

    where c_i are the macropore concentrations (c_M,i), V the ionic potential
    of the solution in the macropores and phiS the potential of the solid
    (electrode) matrix, set by the circuit. All concentrations are per
    volume of micropores. The closure depends on the two potentials only
    through the difference phiS - V, so the solver can shift V and phiS
    together (dq_m/dphiS = -dq_m/dV); the external-circuit iteration relies
    on it.

    Everything else is the business of the model: its parameters
    (<model>Coeffs of constant/<region>/edlProperties), its internal state
    fields, which are read from and written to the time directories (e.g. VD
    of modifiedDonnan), and the algebraic or ODE closure.

    A model creates and registers (in the mesh of its region) the fields
    cm.<i>, cmOld.<i>, dcmdc.<i>, cm0.<i> (micropore concentration of the
    uncharged electrode in equilibrium with the reference concentration
    c0_i of the electrolyte: the reference of the stored-ion diagnostics),
    qm and dqmdV. The function objects take them from the registry and know
    nothing about the model.

    Adding a model
    \verbatim
        1. derive from edlModel, TypeName("myModel")
        2. constructor (const dictionary&, const edlContext&); read
           dict.subDict("myModelCoeffs"); call initialiseReference() at its
           end
        3. implement correct(), potentialDrop(), uncharged()
        4. defineTypeNameAndDebug + addToRunTimeSelectionTable
           (edlModel, myModel, dictionary) in myModel.C and add the file to
           Make/files
        5. doubleLayerModel myModel;  in constant/<region>/edlProperties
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
#include "PtrList.H"
#include "electrolyte.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                          Struct edlContext Declaration
\*---------------------------------------------------------------------------*/

//- What the solver hands to an EDL model: the fields it reads (never owned
//  by the model) and the electrolyte
struct edlContext
{
    //- The mesh of the electrode region
    const fvMesh& mesh;

    //- The electrolyte: species, valences, reference concentrations
    const electrolyte& elec;

    //- Macropore concentrations c_i of the species [mol/m3]
    const PtrList<volScalarField>& c;

    //- Ionic potential of the solution in the macropores [V]
    const volScalarField& V;

    //- Potential of the solid (electrode) matrix [V], set by the circuit
    const volScalarField& phiS;

    //- Lower bound of the concentrations inside the closure [mol/m3]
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

        //- Micropore concentrations c_m,i [mol/m3] and the previous time
        //  level
        PtrList<volScalarField> cm_;
        PtrList<volScalarField> cmOld_;

        //- dc_m,i/dc_i for a common scaling of the macropore
        //  concentrations, divided by c_i [-]
        PtrList<volScalarField> dcmdc_;

        //- Micropore concentrations of the uncharged electrode at the
        //  reference concentrations [mol/m3]
        PtrList<volScalarField> cm0_;

        //- Net micropore charge density q_m [mol/m3]
        volScalarField qm_;

        //- dq_m/dV at fixed c [mol/(m3 V)]
        volScalarField dqmdV_;


    // Protected Member Functions

        //- A registered, unwritten, zero-initialised field
        static volScalarField makeField
        (
            const fvMesh& mesh,
            const word& name,
            const dimensionSet& dims
        );

        //- Fill cm0 with uncharged(c0); call at the end of the constructor
        //  of the derived class
        void initialiseReference();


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

            const volScalarField& cm(const label i) const { return cm_[i]; }
            const volScalarField& cmOld(const label i) const
            {
                return cmOld_[i];
            }
            const volScalarField& dcmdc(const label i) const
            {
                return dcmdc_[i];
            }
            const volScalarField& cm0(const label i) const { return cm0_[i]; }
            const volScalarField& qm() const { return qm_; }
            const volScalarField& dqmdV() const { return dqmdV_; }

        // Closure

            //- Evaluate the closure for the current c, V and phiS: update the
            //  internal state, c_m,i, q_m, dq_m/dV and dc_m,i/dc_i in all
            //  cells of the region
            virtual void correct() = 0;

            //- phiS - V in cell celli that is in equilibrium with the stored
            //  state (internal state and c) of that cell [V]. Restart: V is
            //  rebuilt as phiS minus this
            virtual scalar potentialDrop(const label celli) const = 0;

            //- Micropore concentrations cm (one per species) of the
            //  uncharged electrode, phiS - V = 0, in equilibrium with the
            //  macropore concentrations c [mol/m3]
            virtual void uncharged
            (
                const UList<scalar>& c,
                List<scalar>& cm
            ) const = 0;

            //- Start of a time step: remember c_m,i of the previous level
            void storeOldTimes();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
