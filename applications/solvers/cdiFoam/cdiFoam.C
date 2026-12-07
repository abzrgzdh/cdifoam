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

Application
    cdiFoam

Group
    grpCDISolvers

Description
    Macroscopic porous-electrode model of a capacitive deionization (CDI)
    cell, for any number of regions (free liquid, electrodes), any
    electrolyte (any number of ionic species of any valence), any
    double-layer model and any external circuit. After Hemmatifar,
    Stadermann & Santiago, J. Phys. Chem. C 119 (2015); the notation is the
    one of that paper (doc/formulation.md), except that the potential phi
    is called V.

    The solver knows only the transport equations of the ions, in every
    region (mic = 0 outside the electrodes),

        eps dc_i/dt + div(u c_i)
          - div(Deff,i (grad c_i + z_i c_i grad V/V_T)) = -mic dc_m,i/dt

    one for each species i, and the conservation of the ionic charge
    (the sum of z_i times them, with the macropores electroneutral)

        div(kappa grad V) = V_T [ mic d(sum_i z_i c_m,i)/dt
                                  - div(sum_i z_i Deff,i grad c_i) ]

    with kappa = sum_i z_i^2 Deff,i c_i. Everything that varies between
    models and cases is behind run-time selectable interfaces or in
    dictionaries:

      * electrolyte (constant/electrolyteProperties): the species, their
        valences and diffusion coefficients;
      * the regions (constant/regionProperties) with their mesh, coefficients
        (constant/<region>/porousProperties) and, for an electrode, the
        double layer (edlModel, constant/<region>/edlProperties): from c_i,
        V and the potential phiS of the electrode it provides the micropore
        concentrations c_m,i and their derivatives;
      * externalCircuit (constant/circuitProperties): the equations R = 0
        between the potentials of the electrodes it connects and their
        currents.

    The regions are coupled at their interfaces by the boundary condition
    cdiCoupled (continuity of every c_i and of V, flux continuity). The flow
    is not solved: phi is read from the time directories as the background
    flow, e.g. the solution of a porous incompressible solver.

    Formulation
      * Fully coupled in time: an outer (Picard / Newton-like) loop inside
        every time step, no under-relaxation, over all regions. Storage
        terms use differences of the stored quantities (c_m,i - c_m,i^old)/dt,
        so ions and charge are conserved exactly in the storage terms.
      * The circuit equations are solved inside the outer iteration by
        Newton steps on the potentials of the terminals, with the
        sensitivities dI_k/dphi_l of the linearised V equations (one
        sensitivity field per terminal).
      * Electroneutrality: the species are solved one by one; after each
        solve the concentrations of a cell are made electroneutral by scaling
        the cations and the anions (electrolyte::neutralise).

    Post-processing (Gamma(t), Sigma(t), current, outlet concentration, ion
    balance) is done by the function object cdiDiagnostics of the library
    cdiFunctionObjects, called from system/controlDict.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "regionProperties.H"
#include "physicoChemicalConstants.H"
#include "electrochemicalDimensions.H"
#include "electrolyte.H"
#include "externalCircuit.H"
#include "cdiRegion.H"
#include "cdiControl.H"
#include "cdiAnderson.H"

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Porous-electrode CDI cell: transport of any electrolyte in coupled "
        "regions, with run-time selectable double-layer model and external "
        "circuit."
    );

    #include "setRootCaseLists.H"
    #include "createTime.H"

    // Outer-iteration settings: CDI dictionary of system/cdiControlDict
    cdiControl cdi(runTime);

    // Acceleration of the outer iteration of every time step
    cdiAnderson anderson(cdi.andersonDepth());

    #include "createRegions.H"

    const scalar VTv = elec.VT().value();
    const scalar Fv = constant::physicoChemical::F.value();
    const label nSpecies = elec.size();
    const label nTerm = circuit.terminals().size();

    // Currents into the electrodes [A], >0 while the electrode charges
    // positively: I_k = dQ_k/dt, Q_k = -F int mic sum_i z_i c_m,i dV
    auto terminalCurrents = [&](const scalar dt) -> List<scalar>
    {
        List<scalar> I(nTerm, 0.0);

        for (cdiRegion& r : regions)
        {
            if (r.terminal < 0)
            {
                continue;
            }

            const edlModel& edl = r.edl();
            const scalar mic = r.coeff->mic();

            scalar dQ = 0;

            forAll(r.cellArea, celli)
            {
                scalar dSigma = 0;
                for (label i = 0; i < nSpecies; ++i)
                {
                    dSigma +=
                        elec.z(i)*(edl.cm(i)[celli] - edl.cmOld(i)[celli]);
                }
                dQ += Fv*mic*dSigma/dt*r.cellArea[celli];
            }

            reduce(dQ, sumOp<scalar>());
            I[r.terminal] = -Wdepth*dQ;
        }

        return I;
    };

    // Concatenation of V/V_T and c_i/c0_i of all regions
    label nUnknowns = 0;
    for (const cdiRegion& r : regions)
    {
        nUnknowns += (1 + nSpecies)*r.mesh().nCells();
    }

    auto pack = [&](scalarField& x)
    {
        label k = 0;
        for (cdiRegion& r : regions)
        {
            const label n = r.mesh().nCells();
            const scalarField& Vi = r.V().primitiveField();
            for (label i = 0; i < n; ++i)
            {
                x[k++] = Vi[i]/VTv;
            }
            for (label j = 0; j < nSpecies; ++j)
            {
                const scalarField& cj = r.c[j].primitiveField();
                const scalar c0j = max(elec.c0(j), SMALL);
                for (label i = 0; i < n; ++i)
                {
                    x[k++] = cj[i]/c0j;
                }
            }
        }
    };

    auto unpack = [&](const scalarField& x)
    {
        label k = 0;
        for (cdiRegion& r : regions)
        {
            const label n = r.mesh().nCells();
            scalarField& Vi = r.V().primitiveFieldRef();
            for (label i = 0; i < n; ++i)
            {
                Vi[i] = VTv*x[k++];
            }
            for (label j = 0; j < nSpecies; ++j)
            {
                scalarField& cj = r.c[j].primitiveFieldRef();
                const scalar c0j = max(elec.c0(j), SMALL);
                for (label i = 0; i < n; ++i)
                {
                    cj[i] = max(c0j*x[k++], cMin);
                }
            }
        }
    };

    // Make the concentrations of every cell electroneutral and bounded
    auto neutralise = [&](cdiRegion& r)
    {
        List<scalar> ci(nSpecies);

        forAll(r.cellArea, celli)
        {
            for (label j = 0; j < nSpecies; ++j)
            {
                ci[j] = r.c[j][celli];
            }

            elec.neutralise(ci, cMin);

            for (label j = 0; j < nSpecies; ++j)
            {
                r.c[j][celli] = ci[j];
            }
        }
    };

    // Consistent initial state (c_m,i, q_m, state of the models)
    for (cdiRegion& r : regions)
    {
        if (r.electrode)
        {
            r.edl().correct();
        }
    }

    // Physical bounds of the electrode potentials for the circuit
    // iteration: those of the circuit, widened to the voltage stored in the
    // double layers (non-zero when restarting for a discharge)
    scalar phiLo = 0, phiHi = 0;
    circuit.bounds(runTime.value(), phiLo, phiHi);
    {
        scalar stored = 0;
        for (cdiRegion& r : regions)
        {
            if (r.electrode)
            {
                forAll(r.cellArea, celli)
                {
                    stored = max(stored, mag(r.edl().potentialDrop(celli)));
                }
            }
        }
        reduce(stored, maxOp<scalar>());
        phiLo = min(phiLo, -stored);
        phiHi = max(phiHi, stored);
    }

    Info<< "\nOperating point: ";
    circuit.describe(Info, runTime.value());
    Info<< ", c0 = " << elec.c0() << " mol/m3" << endl;

    Info<< "\nStarting time loop\n" << endl;

    while (cdi.loop())
    {
        Info<< "Time = " << runTime.timeName() << nl << endl;

        const dimensionedScalar& dtDim = runTime.deltaT();
        const scalar dt = dtDim.value();

        // Courant number of the flow
        {
            scalar CoMax = 0, CoMean = 0;

            for (cdiRegion& r : regions)
            {
                const scalarField sumPhi
                (
                    fvc::surfaceSum(mag(r.phi()))().primitiveField()
                );
                const scalarField& Vc = r.mesh().V().field();

                CoMax = max(CoMax, 0.5*gMax(sumPhi/Vc)*dt);
                CoMean = max(CoMean, 0.5*gSum(sumPhi)/gSum(Vc)*dt);
            }

            Info<< "Courant Number mean: " << CoMean
                << " max: " << CoMax << endl;
        }

        for (cdiRegion& r : regions)
        {
            if (r.electrode)
            {
                r.edl().storeOldTimes();
            }
        }

        if (cdi.verbose())
        {
            Info<< "[verbose] timeIndex " << runTime.timeIndex() << nl;
        }

        // Contributions to the residual, for the log
        scalar residC = 0, residV = 0, residE = 0;

        // The history of the acceleration belongs to one time step
        anderson.reset(cdi.andersonDepth());

        scalarField xPrev(nUnknowns), gAcc(nUnknowns);

        while (cdi.outerLoop())
        {
            pack(xPrev);
            const List<scalar> phiPrev(phiT);

            // ---- ionic potential (charge balance) ------------------------
            for (cdiRegion& r : regions)
            {
                #include "solveV.H"
            }

            // ---- external circuit  R(phi, I, t) = 0 ----------------------
            #include "solveCircuit.H"

            // ---- ions: one transport equation per species ----------------
            for (cdiRegion& r : regions)
            {
                #include "solveSpecies.H"
            }

            // ---- convergence ---------------------------------------------
            pack(gAcc);

            residC = 0;
            residV = 0;
            {
                label k = 0;
                for (cdiRegion& r : regions)
                {
                    const label n = r.mesh().nCells();
                    for (label i = 0; i < n; ++i, ++k)
                    {
                        residV = max(residV, mag(gAcc[k] - xPrev[k]));
                    }
                    for (label j = 0; j < nSpecies; ++j)
                    {
                        for (label i = 0; i < n; ++i, ++k)
                        {
                            residC = max
                            (
                                residC,
                                mag(gAcc[k] - xPrev[k])
                               *elec.c0(j)/max(elec.c0Max(), SMALL)
                            );
                        }
                    }
                }
            }
            reduce(residC, maxOp<scalar>());
            reduce(residV, maxOp<scalar>());

            residE = 0;
            forAll(phiT, k)
            {
                residE = max(residE, mag(phiT[k] - phiPrev[k])/VTv);
            }

            const scalar resid = max(residC, max(residV, residE));

            if (cdi.verbose())
            {
                // Signed changes of this iteration: extremes of alternating
                // sign mean oscillation, a fixed sign means slow creep
                scalar dVmax = -GREAT, dVmin = GREAT, dVsqr = 0;
                scalar dcmax = -GREAT, dcmin = GREAT, dcsqr = 0;
                scalar cminRel = GREAT, nV = 0, nc = 0;
                {
                    label k = 0;
                    for (cdiRegion& r : regions)
                    {
                        const label n = r.mesh().nCells();
                        for (label i = 0; i < n; ++i, ++k)
                        {
                            const scalar d = gAcc[k] - xPrev[k];
                            dVmax = max(dVmax, d);
                            dVmin = min(dVmin, d);
                            dVsqr += sqr(d);
                            nV += 1;
                        }
                        for (label j = 0; j < nSpecies; ++j)
                        {
                            for (label i = 0; i < n; ++i, ++k)
                            {
                                const scalar d = gAcc[k] - xPrev[k];
                                dcmax = max(dcmax, d);
                                dcmin = min(dcmin, d);
                                dcsqr += sqr(d);
                                nc += 1;
                                cminRel = min(cminRel, gAcc[k]);
                            }
                        }
                    }
                }
                reduce(dVmax, maxOp<scalar>());
                reduce(dVmin, minOp<scalar>());
                reduce(dcmax, maxOp<scalar>());
                reduce(dcmin, minOp<scalar>());
                reduce(cminRel, minOp<scalar>());
                reduce(dVsqr, sumOp<scalar>());
                reduce(dcsqr, sumOp<scalar>());
                reduce(nV, sumOp<scalar>());
                reduce(nc, sumOp<scalar>());

                Info<< "    outer " << cdi.outerIter()
                    << ": resC " << residC
                    << " resV " << residV
                    << " resE " << residE
                    << " | dV/VT max " << dVmax
                    << " min " << dVmin
                    << " rms " << Foam::sqrt(dVsqr/max(nV, 1.0))
                    << " | dc/c0 max " << dcmax
                    << " min " << dcmin
                    << " rms " << Foam::sqrt(dcsqr/max(nc, 1.0))
                    << " | cmin/c0 " << cminRel
                    << " | anderson " << anderson.nStored() << nl;
            }

            cdi.setResidual(resid);

            // Anderson acceleration of the outer iteration: the sweep above
            // maps (V, c) of all regions to new (V, c). The next iteration
            // starts from the extrapolated state, except when this one has
            // converged or was the last allowed one, which keep the result
            // of the sweep.
            if
            (
                anderson.active()
             && !cdi.converged()
             && cdi.outerIter() < cdi.nOuter()
            )
            {
                if (anderson.accelerate(xPrev, gAcc))
                {
                    unpack(gAcc);

                    for (cdiRegion& r : regions)
                    {
                        neutralise(r);
                        r.V().correctBoundaryConditions();
                        for (volScalarField& ci : r.c)
                        {
                            ci.correctBoundaryConditions();
                        }
                    }
                }
            }
        }

        // Final consistent c_m,i, q_m and state for this time level
        for (cdiRegion& r : regions)
        {
            if (r.electrode)
            {
                r.edl().correct();
            }
        }

        const List<scalar> I(terminalCurrents(dt));

        Info<< "outer iters = " << cdi.outerIter()
            << ", residual = " << cdi.residual()
            << " (c " << residC << ", V " << residV
            << ", phiE " << residE << ")"
            << ", phiE = " << 0.5*(phiT[0] - phiT[nTerm - 1]) << " V,"
            << " I = " << I[0] << " A"
            << ", clock = " << runTime.elapsedClockTime() << " s"
            << ", converged = " << label(cdi.converged()) << nl;

        Info<< "terminals:";
        forAll(phiT, k)
        {
            Info<< " " << circuit.terminals()[k] << ": phi = " << phiT[k]
                << " V, I = " << I[k] << " A;";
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
