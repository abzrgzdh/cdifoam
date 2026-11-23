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
    andersonDepth_ = dict.getOrDefault<label>("andersonDepth", 0);
    outerVerbose_ = dict.getOrDefault<labelList>("outerVerbose", labelList());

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
    andersonDepth_(0),
    outerVerbose_(),
    outerIter_(0),
    residual_(GREAT),
    converged_(false)
{
    read();

    Info<< nl << algorithmName_ << ": nOuter = " << nOuter_
        << ", outerTol = " << outerTol_
        << ", andersonDepth = " << andersonDepth_;

    if (!outerVerbose_.empty())
    {
        Info<< ", verbose time steps " << outerVerbose_;
    }

    Info<< nl << endl;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::cdiControl::verbose() const
{
    return outerVerbose_.found(mesh_.time().timeIndex());
}


bool Foam::cdiControl::loop()
{
    read();

    outerIter_ = 0;
    residual_ = GREAT;
    converged_ = false;

    Time& runTime = const_cast<Time&>(mesh_.time());

    return runTime.loop();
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
