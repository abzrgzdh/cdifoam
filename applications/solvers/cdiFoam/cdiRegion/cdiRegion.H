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
    Foam::cdiRegion

Group
    grpCDISolvers

Description
    One region of cdiFoam: its mesh, the coefficients of the transport
    equations, the fields and, for an electrode, the double-layer model.

    The solver is written for a set of regions that are coupled at their
    interfaces by the cdiCoupled boundary condition: a free liquid (gap,
    porous spacer), electrodes (porous, with micropores) and, in the future,
    membranes. In every region

        eps dc_i/dt + div(u c_i) - div(Deff,i (grad c_i + z_i c_i grad V/V_T))
            = -mic dc_m,i/dt                                      (Hemmatifar
                                                               et al., Eq. 5)

    for every species i of the electrolyte; mic = 0 and no double-layer model
    outside the electrodes.

    Fields (registered in the mesh of the region, read from <time>/<region>)
        c.<i>      concentration of the species i in the gap and in the
                   macropores [mol/m3], MUST_READ
        V          ionic potential of the solution [V], MUST_READ
        phi        face flux of the flow (read from the time directory, if
                   present: the solution of a flow solver; zero otherwise),
                   superficial in a porous region
        phiS       potential of the solid matrix [V] (electrodes)
        sens.<t>   sensitivity of V to the potential of the terminal t of the
                   circuit [V/V]

SourceFiles
    cdiRegion.C

\*---------------------------------------------------------------------------*/

#ifndef cdiRegion_H
#define cdiRegion_H

#include "fvCFD.H"
#include "electrolyte.H"
#include "regionCoefficients.H"
#include "edlModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                          Class cdiRegion Declaration
\*---------------------------------------------------------------------------*/

class cdiRegion
{
public:

    // Public Data

        //- Name of the region
        const word name;

        //- Electrode (double-layer model) or free liquid?
        const bool electrode;

        //- The mesh
        autoPtr<fvMesh> meshPtr;

        //- z-extent of the 2D mesh [m]
        const scalar thickness;

        //- Coefficients: eps, mic, Df
        autoPtr<regionCoefficients> coeff;

        //- Concentrations of the species
        PtrList<volScalarField> c;

        //- Ionic potential
        autoPtr<volScalarField> VPtr;

        //- Face flux of the flow
        autoPtr<surfaceScalarField> phiPtr;

        //- Potential of the solid matrix (electrodes)
        autoPtr<volScalarField> phiSPtr;

        //- Double-layer model (electrodes)
        autoPtr<edlModel> edl;

        //- Sensitivities of V to the potentials of the terminals
        PtrList<volScalarField> sens;

        //- Area of a 2D cell [m2]
        scalarField cellArea;

        //- Index of the region among the terminals of the circuit (-1)
        label terminal;


    // Constructors

        //- Create the mesh and read the fields; the double-layer model is
        //  created by createModel() once all regions exist
        cdiRegion
        (
            Time& runTime,
            const word& regionName,
            const bool isElectrode,
            const electrolyte& elec,
            const scalar thickness,
            const scalar cMin
        );


    // Member Functions

        const fvMesh& mesh() const { return meshPtr(); }
        fvMesh& mesh() { return meshPtr(); }

        volScalarField& V() { return VPtr(); }
        const volScalarField& V() const { return VPtr(); }

        surfaceScalarField& phi() { return phiPtr(); }

        volScalarField& phiS() { return phiSPtr(); }

        //- Create the double-layer model of an electrode and the
        //  sensitivity fields, after all regions exist
        void createModel
        (
            const electrolyte& elec,
            const wordList& terminals,
            const scalar cMin
        );

        //- Set the potential of the solid matrix [V]
        void setPhiS(const scalar value);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
