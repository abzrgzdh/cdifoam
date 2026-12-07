/*--------------------------------*- C++ -*----------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | Website:  https://www.openfoam.com
    \\  /    A nd           |
     \\/     M anipulation  |
\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       volScalarField;
    location    "0/gap";
    object      c.Cl;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// Concentration of Cl- [mol/m^3] (= mM) in the gap.
dimensions      [0 -3 0 0 1 0 0];

internalField   uniform 20;

boundaryField
{
    inlet
    {
        type            fixedValue;
        value           $internalField;
    }

    outlet
    {
        type            zeroGradient;
    }

    wall
    {
        type            zeroGradient;
    }

    "(gap|anode|cathode)_to_(gap|anode|cathode)"
    {
        type            cdiCoupled;
        value           $internalField;
    }

    frontAndBack
    {
        type            empty;
    }

}

// ************************************************************************* //
