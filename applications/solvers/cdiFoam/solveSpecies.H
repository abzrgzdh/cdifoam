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
    Transport equation of every species i in the region r, linearised in c_i
    with the derivative of c_m,i for a common scaling of the concentrations:
        (eps + mic dcmdc_i) dc_i/dt + div(phiTot_i c_i) - div(Deff,i grad c_i)
            = -mic ((c_m,i - c_m,i^old) - dcmdc_i (c_i - c_i^old))/dt
    where phiTot_i is the flux of the flow plus the migration flux
    -(z_i Deff,i/V_T) grad V. Afterwards the concentrations are made
    electroneutral.

\*---------------------------------------------------------------------------*/

{
    fvMesh& mesh = r.mesh();
    const volScalarField& V = r.V();

    if (r.electrode)
    {
        r.edl().correct();
    }

    forAll(elec.names(), i)
    {
        volScalarField& ci = r.c[i];

        const dimensionedScalar zDDf
        (
            "zDDf",
            dimViscosity,
            elec.z(i)*elec.D(i)*r.coeff->Df()
        );

        const dimensionedScalar Deff
        (
            "Deff",
            dimViscosity,
            elec.D(i)*r.coeff->Df()
        );

        // Flux of the flow and of the migration
        const surfaceScalarField phiTot
        (
            "phiTot." + elec.names()[i],
            r.phi() - (zDDf/elec.VT())*fvc::snGrad(V)*mesh.magSf()
        );

        volScalarField cCoeff("cCoeff", r.coeff->epsField());
        volScalarField cSrc
        (
            IOobject
            (
                "cSrc",
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar("cSrc", dimMoles/dimVolume/dimTime, 0.0)
        );

        if (r.electrode)
        {
            const edlModel& edl = r.edl();
            const scalar mic = r.coeff->mic();

            cCoeff += mic*edl.dcmdc(i);
            cSrc =
              - mic
               *(
                    (edl.cm(i) - edl.cmOld(i))
                  - edl.dcmdc(i)*(ci - ci.oldTime())
                )/dtDim;
        }

        fvScalarMatrix cEqn
        (
            cCoeff*fvm::ddt(ci)
          + fvm::div(phiTot, ci)
          - fvm::laplacian(Deff, ci)
         ==
            cSrc
        );

        cEqn.solve();
    }

    // Electroneutrality and lower bound
    neutralise(r);

    for (volScalarField& ci : r.c)
    {
        ci.correctBoundaryConditions();
    }
}
