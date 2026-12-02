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

Class
    Foam::functionObjects::cdiDiagnostics

Group
    grpCDIFunctionObjects

Description
    Integral diagnostics of a cdiFoam run (Hemmatifar et al., 2015):

        c_out/c0 (flux weighted and area averaged) at the outlet patch
        Gamma_vol  salt stored in the micropores            [mg/g]
        Gamma_out  salt removed from the stream (outflow)   [mg/g]
        Gamma_inv  change of salt in gap and macropores     [mg/g]
        Sigma      transferred charge                       [C/g]
        I_ext      external current                         [A]
        balance    Gamma_vol + Gamma_inv - Gamma_out        [mg/g]

    All per total dry electrode mass (both electrodes, as in the paper). The
    solver fields c, VD and phi are taken from the registry; the stored salt
    and charge are recomputed from c and VD:
        w = c e^mu cosh(VD/VT),   q = -c e^mu sinh(VD/VT).

    Gamma_out is initialised from the stored salt, so the balance starts at
    zero also after a restart.

Usage
    \verbatim
    cdiDiagnostics
    {
        type            cdiDiagnostics;
        libs            (cdiFunctionObjects);
        electrodeZone   electrode;     // cellZone of the electrode
        outletPatch     outlet;
        writeControl    timeStep;
        writeInterval   1;
    }
    \endverbatim

    Output: postProcessing/<name>/<startTime>/cdiDiagnostics.dat
\*---------------------------------------------------------------------------*/

#ifndef functionObjects_cdiDiagnostics_H
#define functionObjects_cdiDiagnostics_H

#include "fvMeshFunctionObject.H"
#include "writeFile.H"
#include "cdiProperties.H"

namespace Foam
{
namespace functionObjects
{

class cdiDiagnostics
:
    public fvMeshFunctionObject,
    public writeFile
{
    // Private data

        cdiProperties p_;

        word electrodeZoneName_;
        word outletName_;

        //- Cells of the electrode zone
        labelList electrodeCells_;

        //- Storage factor: 1 in the gap, p_M in the electrode
        scalarField eps_;

        //- Micropore charge at the previous time step [mol/m3]
        scalarField qPrev_;

        label lastIndex_;
        scalar GammaOut_;

        // Latest results
        scalar cOutFlux_, cOutArea_;
        scalar GammaVol_, GammaInv_, Sigma_, I_;

    // Private Member Functions

        //- Stored salt and charge of the current fields
        void state
        (
            scalarField& q,
            scalar& GammaVol,
            scalar& GammaInv,
            scalar& Sigma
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

        //- Read the dictionary and the case properties
        virtual bool read(const dictionary& dict);

        //- Evaluate the current time step
        virtual bool execute();

        //- Evaluate the current time step and write the output line
        virtual bool write();
};

} // End namespace functionObjects
} // End namespace Foam

#endif
