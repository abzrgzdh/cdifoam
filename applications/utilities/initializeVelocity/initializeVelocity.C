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
    Initialization utility for velocity in a flow-between CDI cell. It computes
    the parabolic velocity profile of a fully developed Poiseuille flow between
    two parallel flat plates, for the half channel between the symmetry plane
    (y = 0) and the wall (y = H/2):

    \f[
        u(y) = \frac{3}{2} U_{avg}
               \left( 1 - \left(\frac{2y}{H}\right)^2 \right)
    \f]

    where H is the full channel height and U_avg the mean velocity. The
    maximum velocity (y = 0) is therefore 1.5 U_avg. The face flux phi is
    written as well.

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
        "Initialise U internalField with a parabolic (plane Poiseuille) "
        "profile between a symmetry plane at y = 0 and a wall at y = H/2."
    );

    argList::addOption
    (
        "H",
        "scalar",
        "Full channel height [m] (default 0.8e-3)"
    );

    argList::addOption
    (
        "gapZone",
        "word",
        "cellZone of the fluid gap (default 'gap'; geometric test y <= H/2 "
        "if the zone does not exist)"
    );

    argList::addOption
    (
        "Uavg",
        "scalar",
        "Mean velocity [m/s] (default 4.38e-4)"
    );

    timeSelector::addOptions_singleTime();

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    timeSelector::setTimeIfPresent(runTime, args);
    Info<< "Time: " << runTime.timeName() << nl;

    const scalar H =
        args.getOrDefault<scalar>("H", 0.8e-3);

    const scalar Uavg =
        args.getOrDefault<scalar>("Uavg", 4.38e-4);

    const word gapZoneName = args.getOrDefault<word>("gapZone", "gap");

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

    // Fluid gap: cellZone if present, otherwise the geometric test
    const label gapZoneID = mesh.cellZones().findZoneID(gapZoneName);

    boolList inGap(mesh.nCells(), false);

    if (gapZoneID >= 0)
    {
        Info<< "Using cellZone '" << gapZoneName << "' for the gap" << nl;
        for (const label celli : mesh.cellZones()[gapZoneID])
        {
            inGap[celli] = true;
        }
    }
    else
    {
        WarningInFunction
            << "cellZone '" << gapZoneName << "' not found: using y <= H/2"
            << endl;
        forAll(C, celli)
        {
            inGap[celli] = (C[celli].y() >= 0 && C[celli].y() <= H/2);
        }
    }

    forAll(C, celli)
    {
        const scalar y = C[celli].y();

        // Fluid gap:
        // Symmetry plane at y = 0
        // Electrode wall at y = H/2

        if (inGap[celli])
        {
            const scalar eta = 2.0*y/H;

            Ui[celli] = vector
            (
                1.5*Uavg*(1.0 - sqr(eta)),
                0,
                0
            );
        }
    }

    // Update boundary conditions
    U.correctBoundaryConditions();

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
