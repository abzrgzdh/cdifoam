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

Class
    Foam::cdiControl

Description
    Control of the outer (Picard / Newton-like) iterations inside every time
    step of cdiFoam, in the manner of simpleControl and pimpleControl. The
    solver has several meshes (regions) and no single fvSolution: the control
    reads its settings from the "CDI" sub-dictionary of system/fvSolution (the global one; the meshes of the regions read system/<region>/fvSolution)
    and re-reads them at every time step, so that they can be changed while
    the case is running (runTimeModifiable).

    \verbatim
    CDI
    {
        nOuter          30;     // max outer iterations per time step
        outerTol        1e-6;   // max change of c/c0 and V/VT between two
                                // outer iterations
        andersonDepth   5;      // Anderson acceleration of the outer
                                // iteration: number of previous iterations
                                // used (0 = off)
        outerVerbose    (1 5 20 100);   // optional: time-step indices of
                                        // which every outer iteration is
                                        // printed to the log

        // optional: piecewise constant time step, (t deltaT) = "from the
        // time t [s] on use deltaT [s]"; replaces deltaT of controlDict
        deltaTSchedule  ((0 0.4228) (974 0.8456) (2434 1.6912));
    }
    \endverbatim

    Usage in the solver
    \verbatim
    cdiControl cdi(runTime);

    while (cdi.loop())              // time loop
    {
        while (cdi.outerLoop())     // outer iterations of this time step
        {
            ...
            cdi.setResidual(resid); // sets converged() if resid < outerTol
        }
    }
    \endverbatim

SourceFiles
    cdiControl.C


\*---------------------------------------------------------------------------*/

#ifndef cdiControl_H
#define cdiControl_H

#include "Time.H"
#include "IOdictionary.H"
#include "Tuple2.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class cdiControl Declaration
\*---------------------------------------------------------------------------*/

class cdiControl
{
    // Private Data

        //- The time
        Time& time_;

        //- system/fvSolution (the global one; the meshes of the regions read system/<region>/fvSolution)
        IOdictionary dict_;

        //- Name of the control sub-dictionary
        const word dictName_;

        //- Maximum number of outer iterations per time step
        label nOuter_;

        //- Convergence tolerance of the outer iterations
        scalar outerTol_;

        //- Depth of the Anderson acceleration (0 = off)
        label andersonDepth_;

        //- Time-step indices with a verbose outer iteration log
        labelList outerVerbose_;

        //- Optional time-step schedule: (t, deltaT) = from t on use deltaT
        List<Tuple2<scalar, scalar>> deltaTSchedule_;

        //- Outer iterations done in the current time step
        label outerIter_;

        //- Residual of the last outer iteration
        scalar residual_;

        //- Has the residual of the last outer iteration met outerTol?
        bool converged_;


    // Private Member Functions

        //- Time step the schedule prescribes for a step starting at time t
        //  (the current time step if the schedule starts later)
        scalar scheduledDeltaT(const scalar t) const;

        //- No copy construct
        cdiControl(const cdiControl&) = delete;

        //- No copy assignment
        void operator=(const cdiControl&) = delete;


protected:

    // Protected Member Functions

        //- Read the controls from the "CDI" dictionary of fvSolution
        bool read();


public:

    //- Runtime type information
    ClassName("cdiControl");


    // Constructors

        //- Construct from the time and the name of the control
        //  sub-dictionary
        explicit cdiControl(Time& runTime, const word& dictName = "CDI");


    //- Destructor
    ~cdiControl() = default;


    // Member Functions

        // Access

            //- Maximum number of outer iterations per time step
            label nOuter() const
            {
                return nOuter_;
            }

            //- Convergence tolerance of the outer iterations
            scalar outerTol() const
            {
                return outerTol_;
            }

            //- Depth of the Anderson acceleration (0 = off)
            label andersonDepth() const
            {
                return andersonDepth_;
            }

            //- Outer iterations done in the current time step
            label outerIter() const
            {
                return outerIter_;
            }

            //- Residual of the last outer iteration
            scalar residual() const
            {
                return residual_;
            }

            //- Has the last outer iteration met outerTol?
            bool converged() const
            {
                return converged_;
            }

            //- Is every outer iteration of this time step to be printed?
            bool verbose() const;


        // Evolution

            //- Time loop: run the function objects of the previous time
            //  step, then re-read the controls, apply the time-step
            //  schedule, reset the outer iteration counter and advance the
            //  time
            bool loop();

            //- Outer loop of the current time step: true while another
            //  outer iteration is allowed, i.e. until converged() or nOuter
            //  iterations have been done
            bool outerLoop();

            //- Store the residual of the outer iteration just completed
            //  and set converged() if it is below outerTol
            void setResidual(const scalar residual);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
