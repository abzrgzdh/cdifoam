/*---------------------------------------------------------------------------*\
  =========                 |
  \      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \    /   O peration     | www.openfoam.com
    \  /    A nd           |
     \/     M anipulation  |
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

Description
    Charge balance (ionic potential V) of the region r, linearised in V:
        -div(kappa grad V) + a V
            = -V_T mic dSigma/dt + a V_old + V_T div(sum_i z_i Deff,i grad c_i)
    with a = V_T mic d(2 q_m)/dV/dt.

\*---------------------------------------------------------------------------*/

{
    fvMesh& mesh = r.mesh();
    volScalarField& V = r.V();

    if (r.electrode)
    {
        r.edl().correct();
    }

    const volScalarField kappa(kappaOf(r));
    const volScalarField a(aOf(r));

    // Diffusion current: sum_i z_i Deff,i grad c_i
    surfaceScalarField jD
    (
        IOobject
        (
            "jD",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("jD", dimMoles/dimTime, 0.0)
    );

    forAll(elec.names(), i)
    {
        jD +=
            dimensionedScalar
            (
                "zD",
                dimViscosity,
                elec.z(i)*elec.D(i)*r.coeff->Df()
            )*fvc::snGrad(r.c[i])*mesh.magSf();
    }

    volScalarField rhs("rhs", elec.VT()*fvc::div(jD));

    if (r.electrode)
    {
        rhs += - elec.VT()*r.coeff->mic()*dSigmaOf(r)/dtDim + a*V;
    }

    fvScalarMatrix VEqn
    (
      - fvm::laplacian(kappa, V)
      + fvm::Sp(a, V)
     ==
        rhs
    );

    VEqn.solve();
}
