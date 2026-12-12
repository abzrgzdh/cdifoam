/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2606                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/

// --- Geometric parameters

// \( L_e \): electrode thickness in the reference paper.
electrodeThickness  0.68; // [mm]

// Half the gap thickness, L_s/2, in the symmetry-reduced mesh.
spacerThickness     0.8; // [mm]
halfSpacerThickness ${{ $spacerThickness / 2.0 }}; // [mm]

// Half-domain thickness: L_s/2 + L_e.
totalThickness      ${{ $halfSpacerThickness + $electrodeThickness }}; // [mm]

// \( L \) in the reference paper.
electrodeLength     100; // [mm]

// \( L \) in the reference paper.
spacerLength        $electrodeLength; // [mm]

// \( L / 8 \) in the reference paper.
extensionLength     ${{ $spacerLength / 8.0 }}; // [mm]


// --- Flow parameters

// Average velocity in x direction. \( U \) in the reference paper.
Uavg                4.38e-4; // [m/s]


// --- Mesh parameters

// Cells across the 12.5 mm inlet/outlet extension of the baseline mesh. The
// baseline cells are about 28 um square.
baseDivisions       450;

// Refinement factors of the baseline mesh (1 = baseline): `refinementLevel`
// scales the number of cells in x and y together, `xRefinement` and
// `yRefinement` in one direction only. The cells in x scale with
// refinementLevel*xRefinement, those in y with refinementLevel*yRefinement.
// The study driver (../../Allrun) sets these entries.
refinementLevel     1.0;
xRefinement         1.0;
yRefinement         1.0;

xDivisionExtension
${{
    round($baseDivisions * $refinementLevel * $xRefinement)
}};

xDivisionElectrode
${{
    round($xDivisionExtension * $electrodeLength / $extensionLength)
}};

xDivisionSpacer     $xDivisionElectrode;

yDivisionSpacer
${{
    round($baseDivisions * $refinementLevel * $yRefinement * $halfSpacerThickness / $extensionLength)
}};

yDivisionExtension  $yDivisionSpacer;

yDivisionElectrode
${{
    round($baseDivisions * $refinementLevel * $yRefinement * $electrodeThickness / $extensionLength)
}};

zDivision           1;


// --- (Initial) timestep

// For plane Poiseuille flow: maxVelocity = 1.5 * meanVelocity
Umax                ${{ 1.5 * $Uavg }}; // [m/s]

// Courant number of the baseline mesh (v2 is implicit; try 5-20)
courantNumber       10;

// x size of the cells of the baseline mesh [m]. The time step is derived from
// it and does NOT follow `refinementLevel`, `xRefinement` or `yRefinement`:
// a mesh-independence study changes only the mesh, a time-step-independence
// study only `timeStepFactor`.
referenceMeshSize   ${{ $extensionLength / $baseDivisions / 1000.0 }};

// x size of the cells of this mesh [m] (information only)
meshSize            ${{ $extensionLength / $xDivisionExtension / 1000.0 }};

// Multiplies the whole deltaTSchedule of system/fvSolution (1 = baseline)
timeStepFactor      1.0;

initialDeltaT
${{
    $timeStepFactor * $courantNumber * $referenceMeshSize / $Umax
}};  // [s]


// --- Outer iteration (CDI dictionary of system/fvSolution)

maxOuterIterations  50;
outerTolerance      1e-4;


// ************************************************************************* //
// vim: ft=foam
