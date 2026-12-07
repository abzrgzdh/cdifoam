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
    Foam::functionObjects::cdiDiagnostics

Group
    grpCDIFunctionObjects

Description
    Integral diagnostics of a cdiFoam run, every time step, over all regions
    of the cell (per mass of both electrodes, as in Hemmatifar et al., J.
    Phys. Chem. C 119 (2015) 24681, Eqs. 21-24):

      * c_out_flux/c0, c_out_area/c0: flux- and area-weighted outlet
        concentration of the ions, sum_i c_out,i/sum_i c0_i (and, from the
        last columns, c_out,i/c0_i of every species);
      * Gamma_vol: salt stored in the micropores of the electrodes,
        (1/m_tot) int p_m sum_i (c_m,i - c_m,i^0) dV / nu M_w, with nu the
        number of ions of a salt unit (2 for KCl) and M_w its molar mass;
      * Gamma_inv: change of the salt in the macropores and the gap;
      * Gamma_out: salt removed from the stream, int Q sum_i (c0_i -
        c_out,i) dt / nu M_w / m_tot;
      * Sigma: charge stored in an electrode, F int p_m sum_i z_i c_m,i dV,
        averaged over the electrodes, per mass [C/g];
      * I_ext: its time derivative [A];
      * balance = Gamma_vol + Gamma_inv - Gamma_out (zero for a conservative
        solution).

    The stored quantities are taken from the registry of the electrode
    regions (cm.<i>, cm0.<i>, c.<i>, eps, mic), so the function object does
    not know the double-layer model.

Usage
    system/cdiDiagnostics
    \verbatim
    cdiDiagnostics
    {
        type            cdiDiagnostics;
        libs            (cdiFunctionObjects);
        electrodeRegions (anode cathode);
        outletRegion    gap;
        outletPatch     outlet;
        writeControl    timeStep;
        writeInterval   1;

        // optional, default constant/cdiProperties
        // W 0.02; thickness 2e-4; mtot 1.42e-3;
        // salt { Mw 74.55e-3; ionsPerUnit 2; }
    }
    \endverbatim
    Output: postProcessing/cdiDiagnostics/<startTime>/cdiDiagnostics.dat

SourceFiles
    cdiDiagnostics.C

\*---------------------------------------------------------------------------*/

#ifndef functionObjects_cdiDiagnostics_H
#define functionObjects_cdiDiagnostics_H

#include "timeFunctionObject.H"
#include "writeFile.H"
#include "electrolyte.H"
#include "fvMesh.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace functionObjects
{

/*---------------------------------------------------------------------------*\
                       Class cdiDiagnostics Declaration
\*---------------------------------------------------------------------------*/

class cdiDiagnostics
:
    public timeFunctionObject,
    public writeFile
{
    // Private Data

        //- Names of the electrode regions
        wordList electrodes_;

        //- Region and patch of the outlet
        word outletRegion_;
        word outletPatch_;

        //- Electrolyte (species, reference concentrations)
        autoPtr<electrolyte> elec_;

        //- Electrode width [m], z-extent of the 2D mesh [m], dry mass of
        //  both electrodes [kg]
        scalar W_, thickness_, mtot_;

        //- Molar mass of the salt unit [kg/mol], ions per salt unit
        scalar Mw_, nu_;

        //- Charge of the electrodes at the previous time step [C]
        scalarField QPrev_;

        label lastIndex_;
        scalar GammaOut_;

        // Latest results
        scalar cOutFlux_, cOutArea_;
        scalar GammaVol_, GammaInv_, Sigma_, I_;
        scalarField cOutFluxI_;


    // Private Member Functions

        const fvMesh& region(const word& name) const;

        //- Stored salt, charge of every electrode [C] of the current fields
        void state
        (
            scalar& GammaVol,
            scalar& GammaInv,
            scalarField& Q
        ) const;

        //- Initialise from the current fields (start / restart)
        bool initialise();

        //- Evaluate the current time step (once per time index)
        void update();

        //- Write the header of the output file
        void writeFileHeader(Ostream& os);


public:

    //- Runtime type information
    TypeName("cdiDiagnostics");


    // Constructors

        //- Construct from Time and dictionary
        cdiDiagnostics
        (
            const word& name,
            const Time& runTime,
            const dictionary& dict
        );


    //- Destructor
    virtual ~cdiDiagnostics() = default;


    // Member Functions

        //- Read the controls
        virtual bool read(const dictionary& dict);

        //- Evaluate the diagnostics
        virtual bool execute();

        //- Write the diagnostics
        virtual bool write();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace functionObjects
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
