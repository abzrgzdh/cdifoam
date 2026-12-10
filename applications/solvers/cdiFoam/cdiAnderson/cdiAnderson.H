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

Class
    Foam::cdiAnderson

Description
    Anderson acceleration of a fixed-point (Picard) iteration x = T(x), for
    the outer iteration of cdiFoam.

    Plain outer iterations converge only linearly, with a contraction factor
    that approaches 1 as the electrodes deplete (0.97 per iteration at
    t* = 0.6 for the Hemmatifar 2015 case), so the number of iterations
    needed grows without bound. Anderson acceleration of depth m combines
    the last m iterates so as to minimise the linearised residual:

        f_k = g_k - x_k                     (g_k = T(x_k), one sweep)
        gamma = argmin | f_k - dF gamma |   (dF: differences of past f)
        x_{k+1} = g_k - dG gamma            (dG: differences of past g)

    It needs no Jacobian, only the history of the sweeps. It is restarted
    when the residual grows by more than a factor of restartFactor between
    two iterations, or if the least-squares solution is not finite.

    The vectors are the local parts of fields; all inner products are summed
    over the processors, so the result is independent of the decomposition.

SourceFiles
    cdiAnderson.C


\*---------------------------------------------------------------------------*/

#ifndef cdiAnderson_H
#define cdiAnderson_H

#include "scalarField.H"
#include "List.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                        Class cdiAnderson Declaration
\*---------------------------------------------------------------------------*/

class cdiAnderson
{
    // Private Data

        //- Number of previous iterations used (0 = off)
        label depth_;

        //- Number of stored difference pairs
        label nStored_;

        //- Differences of the residuals f, oldest first
        List<scalarField> dF_;

        //- Differences of the sweep results g, oldest first
        List<scalarField> dG_;

        //- Residual and sweep result of the previous iteration
        scalarField fPrev_;
        scalarField gPrev_;

        //- Norm of the previous residual
        scalar normPrev_;

        //- Is there a previous iteration of this time step?
        bool havePrev_;

        //- Restart when |f| grows by more than this factor
        scalar restartFactor_;


public:

    // Constructors

        //- Construct with the given depth (0 = off)
        explicit cdiAnderson(const label depth = 0);


    // Member Functions

        // Access

            //- Is the acceleration on?
            bool active() const
            {
                return depth_ > 0;
            }

            //- Number of stored difference pairs, for the log
            label nStored() const
            {
                return nStored_;
            }


        // Evolution

            //- Start a new time step with the given depth: drop the history
            void reset(const label depth);

            //- One acceleration step. x is the iterate the sweep started
            //  from and g the result of the sweep; on return g holds the
            //  next iterate. Returns false, leaving g unchanged (plain
            //  Picard), if no extrapolation was possible or it was rejected.
            bool accelerate(const scalarField& x, scalarField& g);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
