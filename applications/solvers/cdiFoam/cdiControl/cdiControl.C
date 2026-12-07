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
    {
        const word scaling(dict.getOrDefault<word>("outerScaling", "absolute"));

        if (scaling == "absolute")
        {
            stepScaled_ = false;
        }
        else if (scaling == "stepChange")
        {
            stepScaled_ = true;
        }
        else
        {
            FatalIOErrorInFunction(dict)
                << "outerScaling must be absolute or stepChange, not "
                << scaling
                << exit(FatalIOError);
        }
    }
    stepFloor_ = dict.getOrDefault<scalar>("stepFloor", 1e-2);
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
    stepScaled_(false),
    stepFloor_(1e-2),
    andersonDepth_(0),
    outerVerbose_(),
    deltaTSchedule_(),
    outerIter_(0),
    residual_(GREAT),
    converged_(false)
{
    read();

    Info<< nl << algorithmName_ << ": nOuter = " << nOuter_
        << ", outerTol = " << outerTol_
        << " (scaled by "
        << (stepScaled_ ? "the change of the time step, at least " : "c0, VT")
        << (stepScaled_ ? Foam::name(stepFloor_) + " of them" : "")
        << ")"
        << ", andersonDepth = " << andersonDepth_;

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


void Foam::cdiControl::setResidual(const scalar residual)
{
    residual_ = residual;
    converged_ = (residual < outerTol_);
}


// ************************************************************************* //
