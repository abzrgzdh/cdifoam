/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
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

Application
    initializeVelocity

Group
    grpCDIUtilities

Description
    Initialization utility for velocity in a flow-between CDI cell: the
    background flow of cdiFoam (a solver for porous incompressible flow can
    replace it). It computes the parabolic velocity profile of a fully
    developed Poiseuille flow between two parallel flat plates, in the region
    of the gap (-region gap), whose centre plane is at y = yCentre (default
    0) and whose height is H:

    \f[
        u(y) = \frac{3}{2} U_{avg}
               \left( 1 - \left(\frac{2(y - y_c)}{H}\right)^2 \right)
    \f]

    where U_avg is the mean velocity. The maximum velocity (y = y_c) is
    therefore 1.5 U_avg. The inlet patch (a fixedValue patch, -inletPatch,
    default 'inlet') gets the same profile. The face flux phi, which is what cdiFoam reads, is
    written as well. The electrodes of a flow-between cell have no flow: they
    need no phi (cdiFoam takes zero).

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "timeSelector.H"
#include "Time.H"
#include "fvMesh.H"
#include "fvCFD.H" // need to get rid of it


using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Initialise U internalField and phi of the gap region with a "
        "parabolic (plane Poiseuille) profile between two walls."
    );

    argList::addOption
    (
        "H",
        "scalar",
        "Full channel height [m] (default 0.8e-3)"
    );

    argList::addOption
    (
        "yCentre",
        "scalar",
        "y of the centre plane of the gap [m] (default 0)"
    );

    argList::addOption
    (
        "inletPatch",
        "word",
        "Patch with the fully developed profile (default 'inlet')"
    );

    argList::addOption
    (
        "Uavg",
        "scalar",
        "Mean velocity [m/s] (default 4.38e-4)"
    );

    timeSelector::addOptions_singleTime();

    #include "addRegionOption.H"
    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createNamedMesh.H"

    timeSelector::setTimeIfPresent(runTime, args);
    Info<< "Time: " << runTime.timeName() << nl;

    const scalar H =
        args.getOrDefault<scalar>("H", 0.8e-3);

    const scalar Uavg =
        args.getOrDefault<scalar>("Uavg", 4.38e-4);

    const scalar yCentre = args.getOrDefault<scalar>("yCentre", 0);

    if (H <= 0 || Uavg < 0)
    {
        FatalErrorInFunction
            << "H must be positive and Uavg must be non-negative."
            << exit(FatalError);
    }

    Info<< "Reading field U\n" << endl;

    volVectorField U
    (
        IOobject
        (
            "U",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );

    // ---------------------------------------------------------
    // Initialize internal velocity field
    // ---------------------------------------------------------

    const vectorField& C = mesh.C();
    vectorField& Ui = U.primitiveFieldRef();

    Ui = Zero;

    // The whole region is the fluid gap
    forAll(C, celli)
    {
        const scalar eta = 2.0*(C[celli].y() - yCentre)/H;

        if (mag(eta) <= 1.0 + SMALL)
        {
            Ui[celli] = vector(1.5*Uavg*(1.0 - sqr(eta)), 0, 0);
        }
    }

    // Update boundary conditions
    U.correctBoundaryConditions();

    // The inlet carries the same profile (a fixedValue patch)
    {
        const label inletID = mesh.boundaryMesh().findPatchID
        (
            args.getOrDefault<word>("inletPatch", "inlet")
        );

        if (inletID >= 0)
        {
            const vectorField& Cf = mesh.boundary()[inletID].Cf();

            vectorField Uin(Cf.size(), Zero);

            forAll(Cf, facei)
            {
                const scalar eta = 2.0*(Cf[facei].y() - yCentre)/H;

                if (mag(eta) <= 1.0 + SMALL)
                {
                    Uin[facei] = vector(1.5*Uavg*(1.0 - sqr(eta)), 0, 0);
                }
            }

            U.boundaryFieldRef()[inletID] == Uin;
        }
    }

    // ---------------------------------------------------------
    // Write initialized velocity
    // ---------------------------------------------------------

    Info<< "Writing U (H = " << H
        << ", Uavg = " << Uavg << ")\n" << endl;

    if (!U.write())
    {
        FatalErrorInFunction
            << "Failed to write U."
            << exit(FatalError);
    }

    // ---------------------------------------------------------
    // Recalculate face flux from initialized velocity
    // ---------------------------------------------------------

    Info<< "Calculating face flux phi\n" << endl;

    surfaceScalarField phi
    (
        IOobject
        (
            "phi",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        fvc::flux(U)
    );

    if (!phi.write())
    {
        FatalErrorInFunction
            << "Failed to write phi."
            << exit(FatalError);
    }

    // ---------------------------------------------------------
    // Print Min and Max Velocity
    // ---------------------------------------------------------

    scalar Umin = GREAT;
    scalar Umax = -GREAT;

    forAll(Ui, celli)
    {
        Umin = min(Umin, Ui[celli].x());
        Umax = max(Umax, Ui[celli].x());
    }

    Info<< "Velocity range: "
        << Umin << " to " << Umax << " m/s"
        << endl;

    // ---------------------------------------------------------
    // End
    // ---------------------------------------------------------

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
