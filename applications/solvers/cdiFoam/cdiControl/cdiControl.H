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
    step of cdiFoam, in the manner of simpleControl and pimpleControl: it is
    derived from solutionControl, reads its settings from the "CDI"
    sub-dictionary of system/fvSolution and re-reads them at every time step,
    so that they can be changed while the case is running
    (runTimeModifiable).

    \verbatim
    CDI
    {
        nOuter          30;     // max outer iterations per time step
        outerTol        1e-6;   // max change of c/c0 and V/VT between two
                                // outer iterations
        // optional refinement (default stepTol 0 = off): once outerTol is
        // met, up to nRefine more iterations until the change of an
        // iteration is below stepTol times the change made by this time
        // step (but not less than stepFloor c0, stepFloor VT), as long as
        // the residual still falls faster than refineRatio per iteration.
        // The external current is the increment of q over the step: an error
        // of V that outerTol allows is a large relative error of it once it
        // has decayed
        stepTol         1e-4;
        stepFloor       1e-2;
        nRefine         4;
        refineRatio     0.8;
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
    cdiControl cdi(mesh);

    while (cdi.loop())              // time loop
    {
        while (cdi.outerLoop())     // outer iterations of this time step
        {
            ...
            cdi.setResidual(resid, stepResid); // sets converged()
        }
    }
    \endverbatim

SourceFiles
    cdiControl.C


\*---------------------------------------------------------------------------*/

#ifndef cdiControl_H
#define cdiControl_H

#include "solutionControl.H"
#include "Tuple2.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                         Class cdiControl Declaration
\*---------------------------------------------------------------------------*/

class cdiControl
:
    public solutionControl
{
    // Private Data

        //- Maximum number of outer iterations per time step
        label nOuter_;

        //- Convergence tolerance of the outer iterations
        scalar outerTol_;

        //- Warning about the removed entry outerScaling issued
        bool warnedOuterScaling_;

        //- Refinement tolerance relative to the change made by the time step
        //  (0 = no refinement)
        scalar stepTol_;

        //- Lower bound of that change in units of c0 and V_T
        scalar stepFloor_;

        //- Maximum number of refinement iterations after outerTol is met
        label nRefine_;

        //- Refine only while the step residual falls faster than this
        //  factor per iteration
        scalar refineRatio_;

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

        //- Residual relative to the change of the time step of the last
        //  iteration, of the one before, and number of refinement iterations
        scalar stepResidual_;
        scalar prevStepResidual_;
        label refine_;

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

        //- Keep solutionControl::read(const bool) visible
        using solutionControl::read;

        //- Read the controls from the "CDI" dictionary of fvSolution
        virtual bool read();

        //- Not used: the time loop does not stop on convergence
        virtual bool criteriaSatisfied();


public:

    //- Runtime type information
    TypeName("cdiControl");


    // Constructors

        //- Construct from mesh and the name of the control sub-dictionary
        cdiControl(fvMesh& mesh, const word& dictName = "CDI");


    //- Destructor
    virtual ~cdiControl() = default;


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

            //- Refinement tolerance relative to the change of the time step
            //  (0 = no refinement)
            scalar stepTol() const
            {
                return stepTol_;
            }

            //- Lower bound of that change in units of c0 and V_T
            scalar stepFloor() const
            {
                return stepFloor_;
            }

            //- Residual relative to the change of the time step, last iteration
            scalar stepResidual() const
            {
                return stepResidual_;
            }

            //- Refinement iterations of this time step after outerTol was met
            label refine() const
            {
                return refine_;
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
            virtual bool loop();

            //- Outer loop of the current time step: true while another
            //  outer iteration is allowed, i.e. until converged() or nOuter
            //  iterations have been done
            bool outerLoop();

            //- Store the residual of the outer iteration just completed
            //  and set converged() if it is below outerTol and, with
            //  stepTol > 0, the refinement is done: stepResidual is below
            //  stepTol, or nRefine refinement iterations were made, or
            //  stepResidual falls slower than refineRatio per iteration
            void setResidual
            (
                const scalar residual,
                const scalar stepResidual = 0
            );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
