/*---------------------------------------------------------------------------*\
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
        writeField      false;      // true: write cmCounter to the time directories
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
    cdiProperties p_;
    word electrodeZoneName_;
    labelList electrodeCells_;

    //- Write the field to the time directory (otherwise it is only kept in
    //  the registry for other function objects to sample)
    bool writeField_;

    //- cmCounter, kept in the registry so that other function objects
    //  (e.g. sets) can sample it
    autoPtr<volScalarField> cmPtr_;

    //- Recompute cmCounter from c and pD
    void update();

public:

    TypeName("cdiFields");

    cdiFields
    (
        const word& name,
        const Time& runTime,
        const dictionary& dict
    );

    virtual ~cdiFields() = default;

    virtual bool read(const dictionary& dict);
    virtual bool execute();
    virtual bool write();
};

} // End namespace functionObjects
} // End namespace Foam

#endif
