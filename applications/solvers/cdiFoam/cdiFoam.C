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
    Macroscopic porous-electrode model of a capacitive deionization (CDI)
    cell (Hemmatifar, Stadermann & Santiago, J. Phys. Chem. C 119 (2015)).

    The solver knows only the two transport equations (doc/formulation.md)

        eps dc/dt + div(u c) - div(Deff grad c) = -mic dw/dt
        div(Deff c grad V) = V_T mic dq/dt

    with the coefficients eps, mic, Deff assembled zone by zone from
    constant/transportProperties (zones). Everything that varies between
    models and cases is behind two run-time selectable interfaces:

      * edlModel (constant/edlProperties): the electric double layer. From c,
        V and the electrode potential phiS it provides the stored charge q and
        salt w of the micropores and their derivatives dq/dV, dw/dc
        (modifiedDonnan: the closure of Hemmatifar et al.).
      * externalCircuit (constant/circuitProperties): the circuit that fixes
        the electrode potential phiE, as one scalar equation R(phiE, I, t) = 0
        (voltageSource: Vext and a series resistance Rc).

    Unknowns (top half of the cell, symmetry plane at y = 0)
        c    salt concentration in the gap and in the electrode macropores
        V    ionic potential of the solution
        plus the state of the double-layer model (VD for modifiedDonnan)

    Formulation
      * Fully coupled in time: an outer (Picard / Newton-like) loop over V and
        c inside every time step, no under-relaxation. Storage terms use
        differences of the stored quantities (q - qOld)/dt and (w - wOld)/dt,
        so salt and charge are conserved exactly in the storage terms.
      * Conservative zone interfaces: eps-weighted storage and face
        diffusivity/conductivity (harmonic interpolation), i.e. the flux of
        salt and of charge is continuous: Deff,e dc/dy|e = Deff,s dc/dy|s.
      * The circuit equation is solved inside the outer iteration by a Newton
        step on phiE with the sensitivity dI/dphiE of the linearised V
        equation (only if the circuit depends on the current).

    Post-processing (Gamma(t), Sigma(t), current, outlet concentration, salt
    balance, micropore counterion field) is done by the function objects
    cdiDiagnostics and cdiFields of the library cdiFunctionObjects, called
    from system/controlDict.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "physicoChemicalConstants.H"
#include "electrochemicalDimensions.H"
#include "transportCoefficients.H"
#include "edlModel.H"
#include "externalCircuit.H"
#include "cdiControl.H"
#include "cdiAnderson.H"

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Porous-electrode CDI cell: unified salt and potential equations "
        "with run-time selectable double-layer model and external circuit."
    );

    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    // Outer-iteration settings: CDI dictionary of system/fvSolution
    cdiControl cdi(mesh);

    // Acceleration of the outer iteration of every time step
    cdiAnderson anderson(cdi.andersonDepth());

    #include "createFields.H"

    // Plain numbers for the kernels, taken once from the dimensioned inputs
    const scalar VTv = VT.value();
    const scalar Fv = F.value();

    // External current [A], >0 while charging
    auto externalCurrent = [&](const scalar dt) -> scalar
    {
        const scalarField dQ
        (
            2*Fv*mic.primitiveField()
           *(q.primitiveField() - qOld.primitiveField())/dt*cellArea
        );
        return -Wdepth*gSum(dQ);
    };

    edl.correct();   // consistent initial state (q, w, state of the model)

    // Physical bounds of the electrode potential for the circuit iteration:
    // those of the circuit, widened to the voltage stored in the double
    // layers (non-zero when restarting for a discharge)
    scalar phiELo = 0, phiEHi = 0;
    circuit.bounds(runTime.value(), phiELo, phiEHi);
    {
        scalar stored = 0;
        for (const label i : electrodeCells)
        {
            stored = max(stored, edl.potentialDrop(i));
        }
        reduce(stored, maxOp<scalar>());
        phiEHi = max(phiEHi, stored);
    }

    Info<< "\nOperating point: ";
    circuit.describe(Info, runTime.value());
    Info<< ", c0 = " << c0 << " mol/m3" << endl;

    Info<< "\nStarting time loop\n" << endl;

    while (cdi.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        #include "CourantNo.H"

        const dimensionedScalar& dtDim = runTime.deltaT();
        const scalar dt = dtDim.value();

        edl.storeOldTimes();

        // A circuit that does not depend on the current prescribes phiE
        if (!circuit.coupled())
        {
            setPhiE(circuit.phiE(runTime.value()));
        }

        if (cdi.verbose())
        {
            Info<< "[verbose] timeIndex " << runTime.timeIndex() << nl;
        }

        // Contributions to the residual, for the log
        scalar residC = 0, residV = 0, residE = 0;

        // State at the start of the step: the change made by the step is
        // the scale of the refinement residual (stepTol)
        const scalarField VStart(V.primitiveField());
        const scalar phiEStart = phiE;

        // The history of the acceleration belongs to one time step
        anderson.reset(cdi.andersonDepth());

        while (cdi.outerLoop())
        {
            const scalarField cPrev(c.primitiveField());
            const scalarField VPrev(V.primitiveField());
            const scalar phiEPrev = phiE;

            // ---- ionic potential (charge balance) --------------------------
            edl.correct();
            {
                const volScalarField sigma("sigma", Deff*c);
                const volScalarField a("a", VT*mic*dqdV/dtDim);

                fvScalarMatrix VEqn
                (
                  - fvm::laplacian(sigma, V)
                  + fvm::Sp(a, V)
                 ==
                  - VT*mic*(q - qOld)/dtDim
                  + a*V
                );
                VEqn.solve();

                // ---- external circuit  R(phiE, I, t) = 0 ----------------------
                // Scalar equation solved by Newton with the sensitivity of
                // the linearised V equation:
                //     (L + a) s = a,  s = dV/dphiE   (s = 0 where V is fixed)
                //     dI/dphiE = W sum 2F p_m dq/dV (1 - s) A / dt
                //     dphiE = -R/(dR/dphiE + dR/dI dI/dphiE)
                // After the step V follows phiE (V += s dphiE).
                // A plain fixed-point update of phiE diverges:
                // I ~ Q/dt reacts violently to phiE.
                if (circuit.coupled())
                {
                    edl.correct();  // q for the new V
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
                    dictionary sDict(mesh.solverDict(V.name()));
                    sDict.set("relTol", scalar(0.01));
                    sDict.set("tolerance", scalar(1e-8));
                    sEqn.solve(sDict);

                    scalar dIdPhi = 0;
                    for (const label i : electrodeCells)
                    {
                        dIdPhi += 2*Fv*mic[i]*dqdV[i]*(1 - s[i])/dt*cellArea[i];
                    }
                    reduce(dIdPhi, sumOp<scalar>());
                    dIdPhi *= Wdepth;

                    scalar R = 0, dRdPhiE = 0, dRdI = 0;
                    circuit.residual
                    (
                        runTime.value(), phiE, I, R, dRdPhiE, dRdI
                    );

                    const scalar phiENew = max
                    (
                        phiELo,
                        min(phiEHi, phiE - R/(dRdPhiE + dRdI*dIdPhi))
                    );
                    const scalar dPhi = phiENew - phiE;

                    V.primitiveFieldRef() += s.primitiveField()*dPhi;
                    V.correctBoundaryConditions();
                    setPhiE(phiENew);
                }
            }

            // ---- salt balance ----------------------------------------------
            edl.correct();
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
            const scalarField dV(mag(V.primitiveField() - VPrev));

            // The change of an outer iteration is compared with c0 and V_T:
            // this stops the iteration (outerTol)
            residC = gMax(dc)/max(c0, SMALL);
            residV = gMax(dV)/VTv;
            residE = mag(phiE - phiEPrev)/VTv;
            const scalar resid = max(residC, max(residV, residE));

            // The external current is the increment of q over the step, so
            // an error of V that outerTol allows is a large relative error
            // of it once it has decayed (the current of the late charge
            // alternated between two values on alternate steps, with an
            // outer iteration stopping just below outerTol). With stepTol the
            // iteration is refined while it is cheap: the change of the
            // iteration relative to the change made in this time step, but
            // not to less than stepFloor of c0, V_T
            scalar stepResid = 0;

            if (cdi.stepTol() > 0)
            {
                const scalar fl = cdi.stepFloor();
                const scalarField& cOld = c.oldTime().primitiveField();
                const scalar dcStep = gMax(mag(c.primitiveField() - cOld));
                const scalar dVStep = gMax(mag(V.primitiveField() - VStart));
                const scalar dEStep = mag(phiE - phiEStart);

                stepResid = max
                (
                    gMax(dc)/min(max(c0, SMALL), max(dcStep, fl*c0)),
                    max
                    (
                        gMax(dV)/min(VTv, max(dVStep, fl*VTv)),
                        mag(phiE - phiEPrev)/min(VTv, max(dEStep, fl*VTv))
                    )
                );
            }

            if (cdi.verbose())
            {
                // Signed changes of this iteration: extremes of alternating
                // sign mean oscillation, a fixed sign means slow creep
                const scalarField dVS(V.primitiveField() - VPrev);
                const scalarField dcS(c.primitiveField() - cPrev);
                const scalar nCells =
                    returnReduce(scalar(dVS.size()), sumOp<scalar>());

                Info<< "    outer " << cdi.outerIter()
                    << ": resC " << residC
                    << " resV " << residV
                    << " resE " << residE
                    << " stepRes " << stepResid
                    << " | dV/VT max " << gMax(dVS)/VTv
                    << " min " << gMin(dVS)/VTv
                    << " rms " << Foam::sqrt(gSumSqr(dVS)/nCells)/VTv
                    << " | dc/c0 max " << gMax(dcS)/c0
                    << " min " << gMin(dcS)/c0
                    << " rms " << Foam::sqrt(gSumSqr(dcS)/nCells)/c0
                    << " | cmin/c0 " << gMin(c.primitiveField())/c0
                    << " | anderson " << anderson.nStored() << nl;
            }

            cdi.setResidual(resid, stepResid);

            // Anderson acceleration of the outer iteration: the sweep above
            // maps (V, c) to new (V, c). The next iteration starts from the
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

                forAll(VPrev, i)
                {
                    xAcc[i] = VPrev[i]/VTv;
                    xAcc[nCells + i] = cPrev[i]/c0;
                    gAcc[i] = V[i]/VTv;
                    gAcc[nCells + i] = c[i]/c0;
                }

                if (anderson.accelerate(xAcc, gAcc))
                {
                    forAll(VPrev, i)
                    {
                        V[i] = VTv*gAcc[i];
                        c[i] = max(c0*gAcc[nCells + i], cMin);
                    }

                    V.correctBoundaryConditions();
                    c.correctBoundaryConditions();
                }
            }
        }

        edl.correct();   // final consistent q, w and state for this time level

        Info<< "outer iters = " << cdi.outerIter()
            << ", residual = " << cdi.residual()
            << " (c " << residC << ", V " << residV
            << ", phiE " << residE << ")";
        if (circuit.coupled())
        {
            Info<< ", phiE = " << phiE << " V,"
                << " I = " << externalCurrent(dt) << " A";
        }
        Info<< ", clock = " << runTime.elapsedClockTime() << " s"
            << ", converged = " << label(cdi.converged());
        if (cdi.stepTol() > 0)
        {
            Info<< ", stepResidual = " << cdi.stepResidual()
                << ", refine = " << cdi.refine();
        }
        Info<< nl << endl;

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
