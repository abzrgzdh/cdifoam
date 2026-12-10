/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2606                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/

// Geometry, mesh and time-step parameters shared by the case dictionaries
he 0.68;                        // height of electrode (mm)
hs  0.4;                        // height of spacer (mm)
ht #calc "$hs + $he";           // total height (mm)
U_avg 4.38e-4;                   // Average velocity in x direction
length_inlet_outlet 12.5; //(mm)
length_middle 100; //(mm)

// Number of division in each direction
// -----------------------------------------------------------
no_x_inlet_outlet 450; // <<<<<<<<---------------- CHANGE THIS
// -----------------------------------------------------------

no_x_middle #calc "std::round($no_x_inlet_outlet * $length_middle / $length_inlet_outlet)";
y_refine 1;                     // refinement of the cells in y only (1 = square cells); try 2 for a mesh check
no_y_spacer #calc "std::round($y_refine * $no_x_inlet_outlet * $hs / $length_inlet_outlet)";
no_y_elec #calc "std::round($y_refine * $no_x_inlet_outlet * $he / $length_inlet_outlet)";
no_z 1;

// Vars for calculating deltaT
U_max #calc "1.5*$U_avg";       // max velocity (m/s) = 1.5 * mean (plane Poiseuille)
// ----------------------------------------------------------------------
co 10;                          // Courant number <<<<<--------- AND THIS (v2 is implicit; try 5-20)
// ----------------------------------------------------------------------
ms #calc "$length_inlet_outlet / $no_x_inlet_outlet / 1000";   // mesh size (m)
ts #calc "$co * $ms / $U_max";  // time step (s)

/* // Decomposition */
/* no_subdomain 1; */
/* no_subdomain_x 4; */
/* no_subdomain_y 2; */

// ****************** vi: set ft=foam et sw=4 ts=4 sts=4: ****************** //
