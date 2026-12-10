/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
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

#include "cdiAnderson.H"
#include "scalarMatrices.H"

#include <cmath>

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::cdiAnderson::cdiAnderson(const label depth)
:
    depth_(0),
    nStored_(0),
    dF_(),
    dG_(),
    fPrev_(),
    gPrev_(),
    normPrev_(0),
    havePrev_(false),
    restartFactor_(10)
{
    reset(depth);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::cdiAnderson::reset(const label depth)
{
    depth_ = max(depth, label(0));
    nStored_ = 0;
    havePrev_ = false;
    normPrev_ = 0;

    if (dF_.size() != depth_)
    {
        dF_.setSize(depth_);
        dG_.setSize(depth_);
    }
}


bool Foam::cdiAnderson::accelerate(const scalarField& x, scalarField& g)
{
    if (!active())
    {
        return false;
    }

    const scalarField f(g - x);
    const scalar fNorm = Foam::sqrt(gSumSqr(f));

    // The residual grew a lot: the history no longer describes the map
    if (havePrev_ && fNorm > restartFactor_*normPrev_)
    {
        nStored_ = 0;
        havePrev_ = false;
    }

    if (havePrev_)
    {
        if (nStored_ == depth_)
        {
            // Drop the oldest pair
            for (label i = 0; i < depth_ - 1; ++i)
            {
                dF_[i].transfer(dF_[i + 1]);
                dG_[i].transfer(dG_[i + 1]);
            }

            --nStored_;
        }

        dF_[nStored_] = f - fPrev_;
        dG_[nStored_] = g - gPrev_;
        ++nStored_;
    }

    fPrev_ = f;
    gPrev_ = g;
    normPrev_ = fNorm;
    havePrev_ = true;

    if (nStored_ == 0)
    {
        return false;
    }

    // Least squares for gamma by the normal equations, with a small
    // Tikhonov term against a (nearly) dependent history
    scalarSquareMatrix A(nStored_, Zero);
    List<scalar> gamma(nStored_);
    scalar trace = 0;

    for (label i = 0; i < nStored_; ++i)
    {
        for (label j = 0; j <= i; ++j)
        {
            A(i, j) = gSumProd(dF_[i], dF_[j]);
            A(j, i) = A(i, j);
        }

        gamma[i] = gSumProd(dF_[i], f);
        trace += A(i, i);
    }

    if (trace <= 0)
    {
        nStored_ = 0;
        havePrev_ = false;
        return false;
    }

    for (label i = 0; i < nStored_; ++i)
    {
        A(i, i) += 1e-10*trace/nStored_;
    }

    LUsolve(A, gamma);

    scalarField gNew(g);

    for (label i = 0; i < nStored_; ++i)
    {
        if (!std::isfinite(gamma[i]))
        {
            nStored_ = 0;
            havePrev_ = false;
            return false;
        }

        gNew -= gamma[i]*dG_[i];
    }

    g = gNew;

    return true;
}


// ************************************************************************* //
