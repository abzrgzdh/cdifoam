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

refinementLevel     1.0; // e.g. use 1.3 or 2 for mesh-independence study.

xDivisionExtension  ${{ round(450 * $refinementLevel) }};

xDivisionElectrode
${{
    round($xDivisionExtension * $electrodeLength / $extensionLength)
}};

xDivisionSpacer     $xDivisionElectrode;

yDivisionSpacer
${{
    round($xDivisionExtension * $halfSpacerThickness / $extensionLength)
}};

yDivisionExtension  $yDivisionSpacer;

yDivisionElectrode
${{
    round($xDivisionExtension * $electrodeThickness / $extensionLength)
}};

zDivision           1;


// --- (Initial) timestep

// For plane Poiseuille flow: maxVelocity = 1.5 * meanVelocity
Umax                ${{ 1.5 * $Uavg }}; // [m/s]

// Courant number (v2 is implicit; try 5-20)
courantNumber       10;

meshSize // [m]
${{
    $extensionLength / $xDivisionExtension / 1000.0
}};

initialDeltaT       ${{ $courantNumber * $meshSize / $Umax }};  // [s]


// ************************************************************************* //
// vim: ft=foam
