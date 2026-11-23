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
    Foam::functionObjects::cdiFields

Group
    grpCDIFunctionObjects

Description
    Writes derived fields of a cdiFoam run:

        cmCounter   counterion concentration in the micropores
                    c e^mu exp(pD/VT)  [mol/m3]  (electrode only; EV > 0)

    Normalised by c0 this is the quantity of Hemmatifar SI Fig. S4. The field
    is registered, so list this function object before any function object
    that samples it.

Usage
    \verbatim
    cdiFields
    {
        type            cdiFields;
        libs            (cdiFunctionObjects);
        electrodeZone   electrode;
        writeField      false;      // true: write cmCounter to time dirs
        writeControl    runTime;
        writeInterval   30;
    }
    \endverbatim
\*---------------------------------------------------------------------------*/

#ifndef functionObjects_cdiFields_H
#define functionObjects_cdiFields_H

#include "fvMeshFunctionObject.H"
#include "volFields.H"
#include "cdiProperties.H"

namespace Foam
{
namespace functionObjects
{

class cdiFields
:
    public fvMeshFunctionObject
{
    // Private Data

        cdiProperties p_;

        word electrodeZoneName_;

        labelList electrodeCells_;

        //- Write the field to the time directory (otherwise it is only kept in
        //  the registry for other function objects to sample)
        bool writeField_;

        //- cmCounter, kept in the registry so that other function objects
        //  (e.g. sets) can sample it
        autoPtr<volScalarField> cmPtr_;


    // Private Member Functions

        //- Recompute cmCounter from c and pD
        void update();


public:

    //- Runtime type information
    TypeName("cdiFields");


    // Constructors

        //- Construct from Time and dictionary
        cdiFields
        (
            const word& name,
            const Time& runTime,
            const dictionary& dict
        );


    //- Destructor
    virtual ~cdiFields() = default;


    // Member Functions

        //- Read the dictionary and (re)create the cmCounter field
        virtual bool read(const dictionary& dict);

        //- Update cmCounter
        virtual bool execute();

        //- Update cmCounter and, if requested, write it
        virtual bool write();
};

} // End namespace functionObjects
} // End namespace Foam

#endif
