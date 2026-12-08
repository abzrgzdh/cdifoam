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

\*---------------------------------------------------------------------------*/

#include "cdiControl.H"
#include "Time.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(cdiControl, 0);
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

bool Foam::cdiControl::read()
{
    solutionControl::read(true);

    const dictionary dict(this->dict());

    nOuter_ = dict.getOrDefault<label>("nOuter", 30);
    outerTol_ = dict.getOrDefault<scalar>("outerTol", 1e-6);
    if (dict.found("outerScaling") && !warnedOuterScaling_)
    {
        warnedOuterScaling_ = true;

        WarningInFunction
            << "outerScaling is ignored: it was replaced by the refinement "
            << "entries stepTol, stepFloor, nRefine and refineRatio (see "
            << "cdiControl.H); outerTol is measured against c0 and V_T"
            << endl;
    }
    stepTol_ = dict.getOrDefault<scalar>("stepTol", 0);
    stepFloor_ = dict.getOrDefault<scalar>("stepFloor", 1e-2);
    nRefine_ = dict.getOrDefault<label>("nRefine", 4);
    refineRatio_ = dict.getOrDefault<scalar>("refineRatio", 0.8);
    andersonDepth_ = dict.getOrDefault<label>("andersonDepth", 0);
    outerVerbose_ = dict.getOrDefault<labelList>("outerVerbose", labelList());
    deltaTSchedule_ = dict.getOrDefault<List<Tuple2<scalar, scalar>>>
    (
        "deltaTSchedule",
        List<Tuple2<scalar, scalar>>()
    );

    forAll(deltaTSchedule_, i)
    {
        if (deltaTSchedule_[i].second() <= 0)
        {
            FatalIOErrorInFunction(dict)
                << "deltaTSchedule: the time step must be positive, not "
                << deltaTSchedule_[i].second() << " at t = "
                << deltaTSchedule_[i].first()
                << exit(FatalIOError);
        }

        if
        (
            i > 0
         && deltaTSchedule_[i].first() <= deltaTSchedule_[i - 1].first()
        )
        {
            FatalIOErrorInFunction(dict)
                << "deltaTSchedule: the times must increase, but "
                << deltaTSchedule_[i].first() << " follows "
                << deltaTSchedule_[i - 1].first()
                << exit(FatalIOError);
        }
    }

    if (nOuter_ < 1)
    {
        FatalIOErrorInFunction(dict)
            << "nOuter must be at least 1, not " << nOuter_
            << exit(FatalIOError);
    }

    if (andersonDepth_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "andersonDepth must not be negative, not " << andersonDepth_
            << exit(FatalIOError);
    }

    if (stepTol_ < 0 || nRefine_ < 0 || refineRatio_ <= 0 || refineRatio_ > 1)
    {
        FatalIOErrorInFunction(dict)
            << "stepTol and nRefine must not be negative and refineRatio "
            << "must be in (0, 1]: " << stepTol_ << ", " << nRefine_ << ", "
            << refineRatio_
            << exit(FatalIOError);
    }
    if (stepFloor_ <= 0 || stepFloor_ > 1)
    {
        FatalIOErrorInFunction(dict)
            << "stepFloor must be in (0, 1], not " << stepFloor_
            << exit(FatalIOError);
    }
    if (outerTol_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "outerTol must be positive, not " << outerTol_
            << exit(FatalIOError);
    }

    return true;
}


bool Foam::cdiControl::criteriaSatisfied()
{
    return false;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cdiControl::cdiControl(fvMesh& mesh, const word& dictName)
:
    solutionControl(mesh, dictName),
    nOuter_(30),
    outerTol_(1e-6),
    warnedOuterScaling_(false),
    stepTol_(0),
    stepFloor_(1e-2),
    nRefine_(4),
    refineRatio_(0.8),
    andersonDepth_(0),
    outerVerbose_(),
    deltaTSchedule_(),
    outerIter_(0),
    residual_(GREAT),
    stepResidual_(GREAT),
    prevStepResidual_(GREAT),
    refine_(0),
    converged_(false)
{
    read();

    Info<< nl << algorithmName_ << ": nOuter = " << nOuter_
        << ", outerTol = " << outerTol_;
    if (stepTol_ > 0)
    {
        Info<< " (then up to " << nRefine_ << " iterations to stepTol = "
            << stepTol_ << " of the change of the time step, at least "
            << stepFloor_ << " of c0, VT, while the residual falls faster "
            << "than " << refineRatio_ << " per iteration)";
    }
    Info<< ", andersonDepth = " << andersonDepth_;

    if (!outerVerbose_.empty())
    {
        Info<< ", verbose time steps " << outerVerbose_;
    }

    if (!deltaTSchedule_.empty())
    {
        Info<< ", deltaTSchedule " << deltaTSchedule_;
    }

    Info<< nl << endl;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::cdiControl::scheduledDeltaT(const scalar t) const
{
    scalar dt = mesh_.time().deltaTValue();

    forAll(deltaTSchedule_, i)
    {
        // Small tolerance: a step ending at a break point of the schedule
        // up to rounding is taken to start there
        if (deltaTSchedule_[i].first() <= t*(1 + 1e-9))
        {
            dt = deltaTSchedule_[i].second();
        }
    }

    return dt;
}


bool Foam::cdiControl::verbose() const
{
    return outerVerbose_.found(mesh_.time().timeIndex());
}


bool Foam::cdiControl::loop()
{
    Time& runTime = const_cast<Time&>(mesh_.time());

    // Time::run() executes the function objects of the time step that has
    // just finished (and re-reads modified dictionaries). They use the time
    // step of that step, so the schedule may only be applied afterwards,
    // the order of the setDeltaT.H of the standard solvers: run(), setDeltaT,
    // then advance the time
    const bool running = runTime.run();

    if (running)
    {
        read();

        outerIter_ = 0;
        residual_ = GREAT;
        stepResidual_ = GREAT;
        prevStepResidual_ = GREAT;
        refine_ = 0;
        converged_ = false;

        if (!deltaTSchedule_.empty())
        {
            const scalar dt = scheduledDeltaT(runTime.value());

            if (mag(dt - runTime.deltaTValue()) > 1e-12*dt)
            {
                Info<< "deltaT = " << dt << " s from t = " << runTime.value()
                    << " s" << nl << endl;

                runTime.setDeltaT(dt, false);
            }
        }

        ++runTime;
    }

    return running;
}


bool Foam::cdiControl::outerLoop()
{
    if (converged_ || outerIter_ >= nOuter_)
    {
        return false;
    }

    ++outerIter_;

    return true;
}


void Foam::cdiControl::setResidual
(
    const scalar residual,
    const scalar stepResidual
)
{
    residual_ = residual;
    stepResidual_ = stepResidual;

    if (residual >= outerTol_)
    {
        converged_ = false;
    }
    else if
    (
        stepTol_ <= 0
     || stepResidual < stepTol_            // refined
     || refine_ >= nRefine_                // budget used up
     || stepResidual > refineRatio_*prevStepResidual_   // not contracting
    )
    {
        converged_ = true;
    }
    else
    {
        ++refine_;
        converged_ = false;
    }

    prevStepResidual_ = stepResidual;
}


// ************************************************************************* //
