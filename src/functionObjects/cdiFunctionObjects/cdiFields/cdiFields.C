#include "cdiFields.H"
#include "addToRunTimeSelectionTable.H"
#include "volFields.H"
#include "zeroGradientFvPatchFields.H"

namespace Foam
{
namespace functionObjects
{
    defineTypeNameAndDebug(cdiFields, 0);
    addToRunTimeSelectionTable(functionObject, cdiFields, dictionary);
}
}

Foam::functionObjects::cdiFields::cdiFields
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    fvMeshFunctionObject(name, runTime, dict),
    electrodeZoneName_("electrode"),
    writeField_(false)
{
    read(dict);
}


bool Foam::functionObjects::cdiFields::read(const dictionary& dict)
{
    fvMeshFunctionObject::read(dict);

    electrodeZoneName_ = dict.getOrDefault<word>("electrodeZone", "electrode");
    p_.read(mesh_, dict);
    writeField_ = dict.getOrDefault<bool>("writeField", false);

    const label zoneID = mesh_.cellZones().findZoneID(electrodeZoneName_);
    if (zoneID < 0)
    {
        FatalErrorInFunction
            << "cellZone '" << electrodeZoneName_ << "' not found. Available: "
            << mesh_.cellZones().names() << nl
            << exit(FatalError);
    }
    electrodeCells_ = mesh_.cellZones()[zoneID];

    if (!cmPtr_)
    {
        cmPtr_.reset
        (
            new volScalarField
            (
                IOobject
                (
                    "cmCounter",
                    mesh_.time().timeName(),
                    mesh_,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh_,
                dimensionedScalar("cmCounter", dimMoles/dimVolume, 0.0),
                zeroGradientFvPatchScalarField::typeName   // boundary = adjacent cell (no pull to 0 when interpolating)
            )
        );
    }

    return true;
}


void Foam::functionObjects::cdiFields::update()
{
    const volScalarField& c = lookupObject<volScalarField>("c");
    const volScalarField& pD = lookupObject<volScalarField>("pD");

    volScalarField& cm = cmPtr_.ref();

    const scalar eMu = Foam::exp(p_.Mu);

    for (const label i : electrodeCells_)
    {
        cm[i] = c[i]*eMu*Foam::exp(pD[i]/p_.VT);
    }
    cm.correctBoundaryConditions();
}


bool Foam::functionObjects::cdiFields::execute()
{
    update();
    return true;
}


bool Foam::functionObjects::cdiFields::write()
{
    update();

    if (writeField_)
    {
        volScalarField& cm = cmPtr_.ref();
        cm.instance() = mesh_.time().timeName();

        Log << type() << " " << name() << " writing field " << cm.name() << endl;

        cm.write();
    }

    return true;
}

// ************************************************************************* //
