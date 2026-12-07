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
    External circuit R(phi, I, t) = 0, solved by Newton's method with the
    sensitivities of the linearised V equations:
        (L + a) s_l = a 1_l,   s_l = dV/dphi_l   (1_l: the electrode l)
        dI_k/dphi_l = W F sum_{cells of k} mic d(2 q_m)/dV (delta_kl - s_l) A/dt
        (dR/dphi + dR/dI dI/dphi) dphi = -R
    After the step V follows the potentials (V += sum_l s_l dphi_l). A plain
    fixed-point update diverges: I ~ Q/dt reacts violently to phi.

\*---------------------------------------------------------------------------*/

{
    // q_m for the new V
    for (cdiRegion& r : regions)
    {
        if (r.electrode)
        {
            r.edl().correct();
        }
    }

    const List<scalar> I(terminalCurrents(dt));

    const dimensionedScalar oneV("oneV", dimElectricPotential, 1.0);

    // Sensitivities of V to the potentials of the terminals; they change
    // slowly between outer iterations, so they are only refined: a loose,
    // warm-started solve is enough
    for (label l = 0; l < nTerm; ++l)
    {
        for (cdiRegion& r : regions)
        {
            volScalarField& s = r.sens[l];

            const volScalarField kappa(kappaOf(r));
            const volScalarField a(aOf(r));

            volScalarField src
            (
                IOobject
                (
                    "src",
                    runTime.timeName(),
                    r.mesh(),
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                r.mesh(),
                dimensionedScalar
                (
                    "src",
                    dimMoles/dimVolume/dimTime*dimElectricPotential,
                    0.0
                )
            );

            if (r.terminal == l)
            {
                src = a*oneV;
            }

            fvScalarMatrix sEqn
            (
              - fvm::laplacian(kappa, s)
              + fvm::Sp(a, s)
             ==
                src
            );

            dictionary sDict(r.mesh().solverDict("V"));
            sDict.set("relTol", scalar(0.01));
            sDict.set("tolerance", scalar(1e-8));
            sEqn.solve(sDict);
        }
    }

    // dI_k/dphi_l
    scalarSquareMatrix dIdPhi(nTerm, Zero);

    for (cdiRegion& r : regions)
    {
        if (r.terminal < 0)
        {
            continue;
        }

        const scalar mic = r.coeff->mic();

        for (label l = 0; l < nTerm; ++l)
        {
            scalar sum = 0;

            forAll(r.cellArea, celli)
            {
                sum +=
                    2*Fv*mic*r.edl().dqmdV()[celli]
                   *((r.terminal == l ? 1.0 : 0.0) - r.sens[l][celli])
                   /dt*r.cellArea[celli];
            }

            reduce(sum, sumOp<scalar>());
            dIdPhi(r.terminal, l) = Wdepth*sum;
        }
    }

    List<scalar> R;
    scalarSquareMatrix dRdPhi(nTerm, Zero), dRdI(nTerm, Zero);
    circuit.residual(runTime.value(), phiT, I, R, dRdPhi, dRdI);

    // Jacobian dR/dphi + dR/dI dI/dphi
    scalarSquareMatrix J(dRdPhi);

    for (label k = 0; k < nTerm; ++k)
    {
        for (label l = 0; l < nTerm; ++l)
        {
            for (label m = 0; m < nTerm; ++m)
            {
                J(k, l) += dRdI(k, m)*dIdPhi(m, l);
            }
        }
    }

    List<scalar> dphi(nTerm);
    forAll(dphi, k)
    {
        dphi[k] = -R[k];
    }

    solve(J, dphi);

    List<scalar> phiNew(phiT);
    forAll(phiNew, k)
    {
        phiNew[k] = max(phiLo, min(phiHi, phiT[k] + dphi[k]));
        dphi[k] = phiNew[k] - phiT[k];
    }

    for (cdiRegion& r : regions)
    {
        for (label l = 0; l < nTerm; ++l)
        {
            r.V().primitiveFieldRef() += r.sens[l].primitiveField()*dphi[l];
        }

        r.V().correctBoundaryConditions();
    }

    setPhiT(phiNew);
}
