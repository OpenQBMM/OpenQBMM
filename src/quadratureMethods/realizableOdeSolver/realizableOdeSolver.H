/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2026 Alberto Passalacqua
-------------------------------------------------------------------------------
License
    This file is derivative work of OpenFOAM.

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
    Foam::realizableOdeSolver

Description
    Integrates a moment vector in a computational cell using a realizable ODE
    solver.

    The procedure is adapted from the Nguyen et al. (2016) to fit into the
    OpenFOAM structure. Specifically, the time step is calculated to ensure
    realizability and fit within the global time step of the calling solver.

    The local error of a moment is measured against ATol times the natural
    scale of that moment, plus RTol times its value. A moment carries the
    units of its coordinates raised to its order, so the moments of a set
    span as many orders of magnitude as the coordinates do: a single
    absolute tolerance is far above the small moments, whose error it then
    ignores entirely, and far below the large ones. The scale of a
    coordinate is its root mean square in the cell, the magnitude of its
    mean where the set stops at the first order, and one on the unit
    interval; the components of the
    velocity, which the sources exchange energy between, share one, the
    root mean square of a component over all of them, so that the scale
    does not depend on the orientation of the axes and a component the
    population is at rest in keeps that of the others. Scaled by the state
    of the cell, ATol is the same fraction of every moment, and both
    tolerances are dimensionless, as is minLocalDt, the floor of the local
    step as a fraction of the global one: below it, a cell that has found no
    realizable moment set or cannot meet the tolerances ends the run rather
    than shrinking its step without end.

    Every stage evaluates the sources of all the moments at one state, and
    advances the moments only once it has them all. This matters to a source
    that is closed in the moments and reads them, as the mixing kernels are
    (IEM: the source of m_k is k omega (\<x\> m_(k-1) - m_k)), which would
    otherwise find part of the moments already advanced; a source that reads
    the nodes of the quadrature, as the population balance kernels do, sees
    the state the nodes were last updated to, between the stages.

    Reference
    \verbatim
        "Solution of population balance equations in applications with 
        fine particles: Mathematical modeling and numerical schemes"
        T T Nguyen, F Laurent, R O Fox, M Massot
        Journal of Computational Physics
        Volume 325, Pages 129-156, 2016
    \endverbatim

SourceFiles
    realizableOdeSolver.C

\*---------------------------------------------------------------------------*/

#ifndef realizableOdeSolver_H
#define realizableOdeSolver_H

#include "supportType.H"
#include "quadratureApproximation.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class realizableOdeSolver Declaration
\*---------------------------------------------------------------------------*/

template<class momentType, class nodeType>
class realizableOdeSolver
{

    typedef momentFieldSet<momentType, nodeType> momentFieldSetType;
    typedef quadratureApproximation<momentType, nodeType> quadratureType;

    // Private data

        //- Reference to mesh
        const fvMesh& mesh_;

        //- Absolute tolerance for realizable ODE solver
        scalar ATol_;

        //- Relative tolerance for realizable ODE solver
        scalar RTol_;

        //- Time-step change factor
        scalar fac_;

        //- Minimum time-step change factor
        scalar facMin_;

        //- Maximum time-step change factor
        scalar facMax_;

        //- Floor of the local step, as a fraction of the global step: a
        //  cell whose step has to fall below it, to find a realizable
        //  moment set or to meet the tolerances, stops the run
        scalar minLocalDt_;

        //- The step each cell integrated its sources with last, written as
        //  realizableOdeLocalDt.\<dictionary of the model\> and read back on
        //  a restart
        volScalarField localDt_;

        //- Number of times localDt has been adjusted
        label localDtAdjustments_;


protected:

    // Protected data

        //- Switch to activate moment update due to source terms
        Switch solveSources_;

        //- Switch to activate the realizable ODE solver
        Switch solveOde_;

    // Protected member functions

        //- The natural scale of every moment of a cell: the weight of the
        //  population times the scale of each coordinate raised to its
        //  order; one where the moments give no scale (ATol absolute there)
        void updateMomentScales
        (
            const labelListList& momentOrders,
            const labelList& scaleMoments,
            const labelList& scaleWeights,
            const label zerothMoment,
            const List<supportType>& supports,
            const labelList& velocityIndexes,
            const scalarList& cellMoments,
            scalarList& coordinateScales,
            scalarList& momentScales
        ) const;

        //- Stop the run: the local step of a cell fell below its floor
        void minimumStepReached
        (
            const label celli,
            const scalar localDt,
            const scalar globalDt,
            const scalarList& cellMoments,
            const string& why
        ) const;

        //- Calculate source term for moment equation in the specified cell
        virtual void updateCellMomentSource(const label celli) = 0;

        //- Whether local quadrature updates rebuild primary moments from nodes
        //  during ODE sub-stepping. Models with exact primary-moment
        //  invariants (e.g. coupled multivariate crystallization) override this
        //  to return false.
        virtual bool updateMomentsFromQuadrature() const
        {
            return true;
        }

        //- Additional acceptance test for a completed local step. Returning
        //  false halves the local step through the realizability-recovery path.
        virtual bool acceptMomentUpdate(const label celli)
        {
            return true;
        }

        //- Calculate source term for moment equation in the specified cell
        virtual scalar cellMomentSource
        (
            const labelList& momentOrder,
            const label celli,
            const quadratureType& nodes,
            const label environment
        ) = 0;


public:

    // Constructors

        //- Construct from components
        realizableOdeSolver
        (
            const fvMesh& mesh,
            const dictionary& dict
        );


    //- Destructor
    virtual ~realizableOdeSolver();


    // Member Functions

        //- Solve univariate PDF transport equation
        void solve(quadratureType& quadrature, const label environment);

        //- Read coefficients from dictionary
        void read(const dictionary& dict);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#if NoRepository
    #include "realizableOdeSolver.C"
#endif

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif
