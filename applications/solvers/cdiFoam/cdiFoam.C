/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | www.openfoam.com
    \\  /    A nd           |
     \\/     M anipulation  |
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
    cdiFoam

Group
    grpCDISolvers

Description
    Two-dimensional flow-between capacitive deionization (CDI) cell.
    Macroscopic porous-electrode theory with modified-Donnan micropores
    (Hemmatifar, Stadermann & Santiago, J. Phys. Chem. C 119 (2015)).

    Regions are the cellZones "gap" and "electrode" created by blockMesh
    (name after the vertex list of each hex block).

    Unknowns (top half of the cell, symmetry plane at y = 0)
        c    salt concentration in the gap and in the electrode macropores
        p    ionic potential of the solution
        pD   Donnan potential drop of the micropores (algebraic closure)

    Formulation
      * Fully coupled in time: an outer (Picard / Newton-like) loop over p and
        c inside every time step, no under-relaxation. Storage terms use
        differences of the stored quantities (q - qOld)/dt and (w - wOld)/dt,
        so salt and charge are conserved exactly in the storage terms.
      * The Donnan potential follows from the algebraic closure
            phi_e - p = dphi_D + (2F/C_m) c e^mu sinh(dphi_D/V_T)
        solved per cell with Newton.
      * Conservative gap/electrode interface: porosity-weighted storage and
        face diffusivity/conductivity (harmonic interpolation), i.e.
            p_M De dc/dy|e = D dc/dy|s,   p_M De c dphi/dy|e = D c dphi/dy|s.
      * Optional external resistor R_c (V_cell = V_ext - I R_c), also in
        discharge.

    Post-processing (Gamma(t), Sigma(t), current, outlet concentration, salt
    balance, micropore counterion field) is done by the function objects
    cdiDiagnostics and cdiFields of the library cdiFunctionObjects, called
    from system/controlDict.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "physicoChemicalConstants.H"
#include "electrochemicalDimensions.H"
#include "cdiControl.H"
#include "cdiAnderson.H"

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Flow-between CDI cell, 2D porous electrode model with modified "
        "Donnan micropores."
    );

    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    // Outer-iteration settings: CDI dictionary of system/fvSolution
    cdiControl cdi(mesh);

    // Acceleration of the outer iteration of every time step
    cdiAnderson anderson(cdi.andersonDepth());

    #include "createFields.H"

    // Plain numbers for the per-cell kernels, taken once from the
    // dimensioned inputs
    const scalar VTv = VT.value();
    const scalar eMu = Foam::exp(Mu).value();
    const scalar betaV = beta.value();
    const scalar Fv = F.value();

    scalar phiE = EV.value();   // electrode potential (changes only if Rc > 0)

    // -----------------------------------------------------------------------
    // Closure: given p, c, phiE -> dphi_D (Newton), q, w and derivatives
    // -----------------------------------------------------------------------
    auto updateClosure = [&]()
    {
        for (const label i : electrodeCells)
        {
            const scalar ci = max(c[i], cMin);
            const scalar r  = (phiE - p[i])/VTv;
            scalar x = pD[i]/VTv;

            for (label it = 0; it < 100; ++it)
            {
                const scalar g  = x + betaV*ci*Foam::sinh(x) - r;
                const scalar gp = 1 + betaV*ci*Foam::cosh(x);
                scalar dx = -g/gp;
                dx = max(min(dx, scalar(2)), scalar(-2));  // damp huge steps
                x += dx;

                if (mag(dx) < 1e-13*(1 + mag(x)))
                {
                    break;
                }
            }

            const scalar sh = Foam::sinh(x);
            const scalar ch = Foam::cosh(x);
            const scalar gp = 1 + betaV*ci*ch;

            pD[i] = VTv*x;
            q[i] = -ci*eMu*sh;
            w[i] =  ci*eMu*ch;
            dqdp[i] =  ci*eMu*ch/(VTv*gp);
            dwdc[i] =  eMu*(ch + betaV*ci)/gp;
        }

        pD.correctBoundaryConditions();
    };

    // External current [A], >0 while charging (EV > 0)
    auto externalCurrent = [&](const scalar dt) -> scalar
    {
        const scalarField dQ
        (
            2*Fv*mic.primitiveField()
           *(q.primitiveField() - qOld.primitiveField())/dt*cellArea
        );
        return -Wdepth*gSum(dQ);
    };

    // Gap cells carry no micropores: pD, q, w and their derivatives stay 0
    for (label celli = 0; celli < mesh.nCells(); ++celli)
    {
        if (maskE[celli] < 0.5)
        {
            pD[celli] = 0;
        }
    }

    updateClosure();   // consistent initial state (q, w, pD)

    // Physical bounds of the electrode potential for the circuit iteration:
    // between 0 and the larger of EV and the voltage stored in the double
    // layers (non-zero when restarting for a discharge)
    scalar phiELo = min(scalar(0), EV.value());
    scalar phiEHi = max(scalar(0), EV.value());
    {
        scalar stored = 0;
        for (const label i : electrodeCells)
        {
            const scalar x = pD[i]/VTv;
            stored = max
            (
                stored,
                pD[i] + (2*Fv/CapSt.value())*max(c[i], cMin)*eMu*Foam::sinh(x)
            );
        }
        reduce(stored, maxOp<scalar>());
        phiEHi = max(phiEHi, stored);
    }

    Info<< "\nOperating point: EV = " << EV.value() << " V (V_cell = "
        << 2*EV.value() << " V), Rc = " << Rc << " ohm, c0 = " << c0
        << " mol/m3" << endl;
    if (mag(EV.value()) < SMALL)
    {
        Info<< "    EV = 0: discharge / short circuit (nothing is driven "
            << "from a fresh, uncharged state)" << endl;
    }

    Info<< "\nStarting time loop\n" << endl;

    while (cdi.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        #include "CourantNo.H"

        const dimensionedScalar& dtDim = runTime.deltaT();
        const scalar dt = dtDim.value();

        qOld = q;
        wOld = w;

        if (cdi.verbose())
        {
            Info<< "[verbose] timeIndex " << runTime.timeIndex() << nl;
        }

        // Contributions to the residual, for the log
        scalar residC = 0, residP = 0, residE = 0;

        // The history of the acceleration belongs to one time step
        anderson.reset(cdi.andersonDepth());

        while (cdi.outerLoop())
        {
            const scalarField cPrev(c.primitiveField());
            const scalarField pPrev(p.primitiveField());
            const scalar phiEPrev = phiE;

            // ---- ionic potential (charge balance) --------------------------
            updateClosure();
            {
                const volScalarField sigma("sigma", Deff*c);
                const volScalarField a("a", VT*mic*dqdp/dtDim);

                fvScalarMatrix pEqn
                (
                  - fvm::laplacian(sigma, p)
                  + fvm::Sp(a, p)
                 ==
                  - VT*mic*(q - qOld)/dtDim
                  + a*p
                );
                pEqn.solve();

                // ---- external circuit  V_cell = V_ext - I R_c --------------
                // Scalar equation  phiE = EV - Rc I(phiE)/2  solved by Newton
                // with the sensitivity of the linearised p equation:
                //     (L + a) s = a,  s = dp/dphiE   (s = 0 where p is fixed)
                //     dI/dphiE = W sum 2F p_m dq/dp (1 - s) A / dt
                // After the step p follows phiE (p += s dphiE).
                // A plain fixed-point update of phiE diverges:
                // I ~ Q/dt reacts violently to phiE.
                if (Rc > 0)
                {
                    updateClosure();  // q for the new p
                    const scalar I = externalCurrent(dt);

                    const dimensionedScalar oneV
                    (
                        "oneV",
                        dimElectricPotential,
                        1.0
                    );

                    fvScalarMatrix sEqn
                    (
                      - fvm::laplacian(sigma, s)
                      + fvm::Sp(a, s)
                     ==
                        a*oneV
                    );
                    // s only feeds a Newton step: a loose, warm-started solve
                    // is enough
                    dictionary sDict(mesh.solverDict(p.name()));
                    sDict.set("relTol", scalar(0.01));
                    sDict.set("tolerance", scalar(1e-8));
                    sEqn.solve(sDict);

                    scalar dIdPhi = 0;
                    for (const label i : electrodeCells)
                    {
                        dIdPhi += 2*Fv*mic[i]*dqdp[i]*(1 - s[i])/dt*cellArea[i];
                    }
                    reduce(dIdPhi, sumOp<scalar>());
                    dIdPhi *= Wdepth;

                    const scalar rCirc = (EV.value() - 0.5*Rc*I) - phiE;
                    const scalar phiENew = max
                    (
                        phiELo,
                        min(phiEHi, phiE + rCirc/(1 + 0.5*Rc*dIdPhi))
                    );
                    const scalar dPhi = phiENew - phiE;

                    p.primitiveFieldRef() += s.primitiveField()*dPhi;
                    p.correctBoundaryConditions();
                    phiE = phiENew;
                }
            }

            // ---- salt balance ----------------------------------------------
            updateClosure();
            {
                const volScalarField cCoeff("cCoeff", eps + mic*dwdc);
                const volScalarField cSrc
                (
                    "cSrc",
                  - mic*((w - wOld) - dwdc*(c - c.oldTime()))/dtDim
                );

                fvScalarMatrix cEqn
                (
                    cCoeff*fvm::ddt(c)
                  + fvm::div(phi, c)
                  - fvm::laplacian(Deff, c)
                 ==
                    cSrc
                );
                cEqn.solve();

                c = max(c, dimensionedScalar("cMin", c.dimensions(), cMin));
                c.correctBoundaryConditions();
            }

            // ---- convergence -----------------------------------------------
            const scalarField dc(mag(c.primitiveField() - cPrev));
            const scalarField dp(mag(p.primitiveField() - pPrev));
            residC = gMax(dc)/max(c0, SMALL);
            residP = gMax(dp)/VTv;
            residE = mag(phiE - phiEPrev)/VTv;
            const scalar resid = max(residC, max(residP, residE));

            if (cdi.verbose())
            {
                // Signed changes of this iteration: extremes of alternating
                // sign mean oscillation, a fixed sign means slow creep
                const scalarField dpS(p.primitiveField() - pPrev);
                const scalarField dcS(c.primitiveField() - cPrev);
                const scalar nCells =
                    returnReduce(scalar(dpS.size()), sumOp<scalar>());

                Info<< "    outer " << cdi.outerIter()
                    << ": resC " << residC
                    << " resP " << residP
                    << " resE " << residE
                    << " | dp/VT max " << gMax(dpS)/VTv
                    << " min " << gMin(dpS)/VTv
                    << " rms " << Foam::sqrt(gSumSqr(dpS)/nCells)/VTv
                    << " | dc/c0 max " << gMax(dcS)/c0
                    << " min " << gMin(dcS)/c0
                    << " rms " << Foam::sqrt(gSumSqr(dcS)/nCells)/c0
                    << " | cmin/c0 " << gMin(c.primitiveField())/c0
                    << " | anderson " << anderson.nStored() << nl;
            }

            cdi.setResidual(resid);

            // Anderson acceleration of the outer iteration: the sweep above
            // maps (p, c) to new (p, c). The next iteration starts from the
            // extrapolated state, except when this one has converged or was
            // the last allowed one, which keep the result of the sweep.
            if
            (
                anderson.active()
             && !cdi.converged()
             && cdi.outerIter() < cdi.nOuter()
            )
            {
                const label nCells = mesh.nCells();
                scalarField xAcc(2*nCells);
                scalarField gAcc(2*nCells);

                forAll(pPrev, i)
                {
                    xAcc[i] = pPrev[i]/VTv;
                    xAcc[nCells + i] = cPrev[i]/c0;
                    gAcc[i] = p[i]/VTv;
                    gAcc[nCells + i] = c[i]/c0;
                }

                if (anderson.accelerate(xAcc, gAcc))
                {
                    forAll(pPrev, i)
                    {
                        p[i] = VTv*gAcc[i];
                        c[i] = max(c0*gAcc[nCells + i], cMin);
                    }

                    p.correctBoundaryConditions();
                    c.correctBoundaryConditions();
                }
            }
        }

        updateClosure();   // final consistent q, w, pD for this time level

        Info<< "outer iters = " << cdi.outerIter()
            << ", residual = " << cdi.residual()
            << " (c " << residC << ", p " << residP
            << ", phiE " << residE << ")";
        if (Rc > 0)
        {
            Info<< ", phiE = " << phiE << " V,"
                << " I = " << externalCurrent(dt) << " A";
        }
        Info<< ", clock = " << runTime.elapsedClockTime() << " s"
            << ", converged = " << label(cdi.converged()) << nl << endl;

        runTime.write();
    }

    // endTime is rarely a multiple of the write interval: write it, so that
    // the next stage (discharge) restarts exactly where this one stopped
    if (!runTime.writeTime())
    {
        runTime.writeNow();
    }

    Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
        << "  ClockTime = " << runTime.elapsedClockTime() << " s" << nl << endl;
    Info<< "End\n" << endl;
    return 0;
}

// ************************************************************************* //
