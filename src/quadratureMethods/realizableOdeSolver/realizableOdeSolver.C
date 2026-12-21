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

\*---------------------------------------------------------------------------*/

#include "realizableOdeSolver.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

template<class momentType, class nodeType>
Foam::realizableOdeSolver<momentType, nodeType>::realizableOdeSolver
(
    const fvMesh& mesh,
    const dictionary& dict
)
:
    mesh_(mesh),
    ATol_(readScalar(dict.subDict("odeCoeffs").lookup("ATol"))),
    RTol_(readScalar(dict.subDict("odeCoeffs").lookup("RTol"))),
    fac_(readScalar(dict.subDict("odeCoeffs").lookup("fac"))),
    facMin_(readScalar(dict.subDict("odeCoeffs").lookup("facMin"))),
    facMax_(readScalar(dict.subDict("odeCoeffs").lookup("facMax"))),
    minLocalDt_(readScalar(dict.subDict("odeCoeffs").lookup("minLocalDt"))),
    localDt_
    (
        IOobject
        (
            IOobject::groupName("realizableOdeLocalDt", dict.dictName()),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        mesh.time().deltaT()
    ),
    localDtAdjustments_(0),
    solveSources_
    (
        dict.subDict("odeCoeffs").lookupOrDefault("solveSources", true)
    ),
    solveOde_
    (
        dict.subDict("odeCoeffs").lookupOrDefault("solveOde", true)
    )
{
    // The step each cell integrated its sources with last, which the next
    // step starts from: written with the fields and read back on a restart,
    // so that a restart continues the run it is taken from
    IOobject localDtIO
    (
        localDt_.name(),
        mesh.time().timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        false
    );

    if (localDtIO.typeHeaderOk<volScalarField>(true))
    {
        localDt_ == volScalarField(localDtIO, mesh);
    }
}

// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

template<class momentType, class nodeType>
Foam::realizableOdeSolver<momentType, nodeType>::~realizableOdeSolver()
{}

// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

template<class momentType, class nodeType>
void Foam::realizableOdeSolver<momentType, nodeType>::updateMomentScales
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
) const
{
    const scalar m0 = zerothMoment >= 0 ? cellMoments[zerothMoment] : 0;

    // The scale of a coordinate is the root mean square of it over the
    // population where the moment set carries the second order of that
    // coordinate alone, which measures the population whatever its mean,
    // and the magnitude of its mean where the set stops at the first, the
    // mean taken on the weight the moment is carried with: the zeroth
    // moment for a pure first-order moment, the moment of the other
    // coordinates it multiplies where the set has no pure one, as <m h>/<m>
    // for the enthalpy of bubbles carried by their mass. Zero marks a
    // coordinate the moments say nothing about, and one the population has
    // no extent in.
    //
    // A coordinate on [0, 1] has a scale of its own, the width of its
    // support: one. A mass fraction the population does not hold has a
    // mean of zero, against which the round-off its neighbours leave in
    // its moments would be asked for an accuracy no step can give.
    forAll(coordinateScales, dimi)
    {
        const label mi = scaleMoments[dimi];

        if
        (
            dimi < supports.size()
         && supports[dimi] == supportType::ZeroOne
        )
        {
            coordinateScales[dimi] = 1;
            continue;
        }

        coordinateScales[dimi] = 0;

        const scalar weight =
            scaleWeights[dimi] >= 0 ? cellMoments[scaleWeights[dimi]] : m0;

        if (mi >= 0 && weight > 0)
        {
            const scalar mean = cellMoments[mi]/weight;

            coordinateScales[dimi] =
                momentOrders[mi][dimi] == 2
              ? sqrt(max(mean, scalar(0)))
              : mag(mean);
        }
    }

    // The components of the velocity are one vector and share one scale,
    // the root mean square of a component over all of them. A component
    // alone gives a scale that depends on the axes, and none where the
    // population is at rest along it, while a source that scatters the
    // velocities, as the collisions do, feeds its moments at the rate the
    // others set.
    if (velocityIndexes.size() > 1)
    {
        scalar sumSqr = 0;

        forAll(velocityIndexes, i)
        {
            sumSqr += sqr(coordinateScales[velocityIndexes[i]]);
        }

        const scalar velocityScale = sqrt(sumSqr/velocityIndexes.size());

        forAll(velocityIndexes, i)
        {
            coordinateScales[velocityIndexes[i]] = velocityScale;
        }
    }

    forAll(momentScales, mi)
    {
        const labelList& order = momentOrders[mi];

        scalar scale = m0;

        forAll(order, dimi)
        {
            for (label i = 0; i < order[dimi]; i++)
            {
                scale *= coordinateScales[dimi];
            }
        }

        momentScales[mi] = scale > 0 ? scale : 1.0;
    }
}


template<class momentType, class nodeType>
void Foam::realizableOdeSolver<momentType, nodeType>::minimumStepReached
(
    const label celli,
    const scalar localDt,
    const scalar globalDt,
    const scalarList& cellMoments,
    const string& why
) const
{
    FatalErrorInFunction
        << "The local step of cell " << celli << " fell below its floor of "
        << minLocalDt_ << " of the global step: " << why.c_str() << "."
        << nl
        << "    local step " << localDt << ", global step " << globalDt << nl
        << "    moments at the start of the substep: " << cellMoments << nl
        << abort(FatalError);
}


template<class momentType, class nodeType>
void Foam::realizableOdeSolver<momentType, nodeType>::solve
(
    quadratureType& quadrature,
    const label environment
)
{
    if (!solveSources_)
    {
        return;
    }

    momentFieldSetType& moments(quadrature.moments());
    label nMoments = quadrature.nMoments();
    scalar globalDt = mesh_.time().deltaT().value();
    const labelListList& momentOrders = quadrature.momentOrders();

    // The floor of the local step is a fraction of the global one, so that
    // it means the same number of halvings whatever the step of the case
    const scalar minLocalDt = minLocalDt_*globalDt;

    const bool updateMoments = updateMomentsFromQuadrature();

    //- Use Euler explicit to update moments due to sources
    if (!solveOde_)
    {
        forAll(moments[0], celli)
        {
            updateCellMomentSource(celli);

            // The sources of all the moments are those of the state at the
            // start of the step: a source that reads the moments, as the
            // mixing kernels do, must not find some of them advanced
            scalarList cellSources(nMoments, Zero);

            forAll(moments, mi)
            {
                cellSources[mi] =
                    cellMomentSource
                    (
                        momentOrders[mi],
                        celli,
                        quadrature,
                        environment
                    );
            }

            forAll(moments, mi)
            {
                moments[mi][celli] += globalDt*cellSources[mi];
            }

            const bool inverted =
                quadrature.updateLocalQuadrature(celli, true, updateMoments);

            if (updateMoments)
            {
                // Preserve the original projection for the default models.
                quadrature.updateLocalMoments(celli);
            }

            if ((!inverted && !updateMoments) || !acceptMomentUpdate(celli))
            {
                FatalErrorInFunction
                    << "Explicit Euler source step rejected in cell " << celli
                    << ". Reduce deltaT or enable solveOde for sub-stepping."
                    << exit(FatalError);
            }
        }

        forAll(moments, mi)
        {
            moments[mi].correctBoundaryConditions();
        }

        quadrature.updateBoundaryQuadrature();

        return;
    }

    Info << "Solving source terms in realizable ODE solver." << endl;

    // The moment that gives the scale of each coordinate, and the moment
    // that is the weight of the population, looked up once for the set
    const label nDimensions = momentOrders[0].size();

    labelList scaleMoments(nDimensions, -1);
    labelList scaleWeights(nDimensions, -1);
    label zerothMoment = -1;

    forAll(momentOrders, mi)
    {
        const labelList& order = momentOrders[mi];

        label total = 0;
        label lastDim = 0;

        forAll(order, dimi)
        {
            total += order[dimi];

            if (order[dimi] > 0)
            {
                lastDim = dimi;
            }
        }

        if (total == 0)
        {
            zerothMoment = mi;
        }
        else if (order[lastDim] == total && total <= 2)
        {
            // The second order of a coordinate alone is preferred to the
            // first, and taken whenever the set carries it
            if (total == 2 || scaleMoments[lastDim] < 0)
            {
                scaleMoments[lastDim] = mi;
                scaleWeights[lastDim] = -1;
            }
        }
    }

    // A coordinate without a pure moment, as a scalar carried by the mass
    // of the particles from <m phi>, is scaled by its first-order moment
    // of the lowest total order times other coordinates, over the moment
    // of those other coordinates alone, which the set must carry
    forAll(scaleMoments, dimi)
    {
        if (scaleMoments[dimi] >= 0)
        {
            continue;
        }

        label lowestTotal = labelMax;

        forAll(momentOrders, mi)
        {
            const labelList& order = momentOrders[mi];

            if (order[dimi] != 1)
            {
                continue;
            }

            labelList weightOrder(order);
            weightOrder[dimi] = 0;

            label total = 0;
            label weightMoment = -1;

            forAll(weightOrder, dimj)
            {
                total += weightOrder[dimj];
            }

            forAll(momentOrders, mj)
            {
                if (momentOrders[mj] == weightOrder)
                {
                    weightMoment = mj;
                }
            }

            if (weightMoment >= 0 && total < lowestTotal)
            {
                lowestTotal = total;
                scaleMoments[dimi] = mi;
                scaleWeights[dimi] = weightMoment;
            }
        }
    }

    scalarList coordinateScales(nDimensions, scalar(1));
    scalarList momentScales(nMoments, scalar(1));

    // The coordinates that are the components of the velocity, none for a
    // quadrature of scalars
    const labelList& velocityIndexes =
        quadrature.nodes()[0].velocityIndexes();

    forAll(moments[0], celli)
    {
        // Storing old moments to recover from failed step
        quadrature.updateLocalQuadrature(celli, true, updateMoments);

        if (updateMoments)
        {
            quadrature.updateLocalMoments(celli);
        }

        scalarList oldMoments(nMoments, Zero);

        forAll(oldMoments, mi)
        {
            oldMoments[mi] = moments[mi][celli];
        }

        //Info << "Old moments: " << oldMoments << endl;

        // The scale the tolerances of the cell are measured against, from
        // the state it enters the step with
        updateMomentScales
        (
            momentOrders,
            scaleMoments,
            scaleWeights,
            zerothMoment,
            moments.supports(),
            velocityIndexes,
            oldMoments,
            coordinateScales,
            momentScales
        );

        //- Local time
        scalar localT(0);

        scalar localDt = min(localDt_[celli], globalDt);

        // Initialize RK parameters
        scalarList k1(nMoments, Zero);
        scalarList k2(nMoments, Zero);
        scalarList k3(nMoments, Zero);

        // Flag to indicate if the time step is complete
        bool timeComplete = false;

        // Check realizability of intermediate moment sets
        bool realizableUpdate1 = false;
        bool realizableUpdate2 = false;
        bool realizableUpdate3 = false;

        scalarList diff23(nMoments, Zero);

        while (!timeComplete)
        {
            do
            {
                // First intermediate update
                bool nullSource =  true;

                updateCellMomentSource(celli);

                forAll(k1, mi)
                {
                    const labelList& order = momentOrders[mi];

                    k1[mi] =
                        localDt*cellMomentSource
                        (
                            order,
                            celli,
                            quadrature,
                            environment
                        );

                    // A source is null when it moves no moment by more than
                    // a vanishing part of the tolerance of that moment. An
                    // absolute threshold declares null every source of a
                    // cell whose local step has shrunk to round-off.
                    if
                    (
                        mag(k1[mi])
                      > SMALL
                       *(
                            ATol_*momentScales[mi]
                          + RTol_*mag(oldMoments[mi])
                        )
                    )
                    {
                        nullSource = false;
                    }
                }

                // The moments are advanced once the slopes of all of them
                // are known, so that every stage is of one state. Where
                // nothing acts on the cell it stays where it is for the
                // whole of the step: the moments are put back rather than
                // left with the negligible k1, and the quadrature with them.
                forAll(k1, mi)
                {
                    moments[mi][celli] = oldMoments[mi] + k1[mi];
                }

                if (nullSource)
                {
                    forAll(oldMoments, mi)
                    {
                        moments[mi][celli] = oldMoments[mi];
                    }

                    quadrature.updateLocalQuadrature(celli, true, updateMoments);

                    localT = globalDt;
                    timeComplete = true;
                    break;
                }

                realizableUpdate1 =
                    quadrature.updateLocalQuadrature(celli, false, updateMoments);

                if (updateMoments)
                {
                    quadrature.updateLocalMoments(celli);
                }

                // Second moment update
                updateCellMomentSource(celli);

                forAll(k2, mi)
                {
                    const labelList& order = momentOrders[mi];

                    k2[mi] =
                        localDt*cellMomentSource
                        (
                            order,
                            celli,
                            quadrature,
                            environment
                        );

                }

                forAll(k2, mi)
                {
                    moments[mi][celli] = oldMoments[mi] + (k1[mi] + k2[mi])/4.0;
                }

                realizableUpdate2 =
                    quadrature.updateLocalQuadrature(celli, false, updateMoments);

                if (updateMoments)
                {
                    quadrature.updateLocalMoments(celli);
                }

                // Third moment update
                updateCellMomentSource(celli);

                forAll(k3, mi)
                {
                    const labelList& order = momentOrders[mi];

                    k3[mi] =
                        localDt*cellMomentSource
                        (
                            order,
                            celli,
                            quadrature,
                            environment
                        );

                    diff23[mi] = (2.0*k3[mi] - k1[mi] - k2[mi])/3.0;
                }

                forAll(k3, mi)
                {
                    moments[mi][celli] =
                        oldMoments[mi] + (k1[mi] + k2[mi] + 4.0*k3[mi])/6.0;
                }

                realizableUpdate3 =
                    quadrature.updateLocalQuadrature(celli, false, updateMoments);

                if (updateMoments)
                {
                    quadrature.updateLocalMoments(celli);
                }

                if
                (
                    realizableUpdate1
                 && realizableUpdate2
                 && realizableUpdate3
                 && !acceptMomentUpdate(celli)
                )
                {
                    realizableUpdate3 = false;
                }

                if
                (
                    !realizableUpdate1
                 || !realizableUpdate2
                 || !realizableUpdate3
                )
                {
                    // Avoid spamming the terminal when not realizable
                    if (localDtAdjustments_ == 0)
                    {
                        Info << "Not realizable, adjusting local timestep."
                             << nl
                             << "This may take a while." << endl;
                    }

                    localDtAdjustments_++;

                    forAll(oldMoments, mi)
                    {
                        moments[mi][celli] = oldMoments[mi];
                    }

                    // Updating local quadrature with old moments
                    quadrature.updateLocalQuadrature(celli, true, updateMoments);

                    localDt /= 2.0;

                    if (localDt < minLocalDt)
                    {
                        minimumStepReached
                        (
                            celli,
                            localDt,
                            globalDt,
                            oldMoments,
                            "no realizable moment set was found"
                        );
                    }
                }
            }
            while
            (
                !realizableUpdate1
             || !realizableUpdate2
             || !realizableUpdate3
            );

            if (timeComplete)
            {
                break;
            }

            // Initialize error and change
            scalar error(0);
            scalar maxChange(0);

            for (label mi = 0; mi < nMoments; mi++)
            {
                // Calculate the scaling factor. The absolute tolerance is
                // measured against the scale of the moment, so that it
                // means the same for every moment of a set whose members
                // differ by many orders of magnitude.
                scalar scalei =
                    ATol_*momentScales[mi]
                  + max
                    (
                        mag(moments[mi][celli]), mag(oldMoments[mi])
                    )*RTol_;

                // Update the error
                error += sqr(diff23[mi]/scalei);

                // Update the largest change in the moments, measured
                // against the same scale as the error, so that what counts
                // as small does not depend on the magnitude of the moments
                maxChange =
                    max
                    (
                        maxChange,
                        mag(moments[mi][celli] - oldMoments[mi])/scalei
                    );
            }

            error = sqrt(error/nMoments);

            // A substep over which no moment changed, to a vanishing part of
            // its tolerance, leaves a cell that is stationary: it is done
            // for the whole of the step, the time integrated advanced to its
            // end
            if (maxChange < SMALL)
            {
                localT = globalDt;
                timeComplete = true;

                if (error >= 1)
                {
                    WarningInFunction
                        << "The maximum change in moments is small, "
                        << "but error is not.\n"
                        << nl
                        << "Error: " << error << nl
                        << "Max. scaled change: " << maxChange << nl
                        << nl
                        << "\nThis may indicate a problem with the "
                        << "realizable ODE solver." << endl;
                }

                break;
            }
            else if (error < 1)
            {
                localT += localDt;

                // A step whose stages agree exactly, as they do where the
                // source does not depend on the moments, has no error to
                // scale the next step by: it grows by the most allowed
                localDt *=
                    error > 0
                  ? min(facMax_, max(facMin_, fac_/pow(error, 1.0/3.0)))
                  : facMax_;

                forAll(oldMoments, mi)
                {
                    oldMoments[mi] = moments[mi][celli];
                }

                // What is left of the global step. A remainder that is a
                // vanishing part of it is round-off accumulated over the
                // substeps, and is taken as the end of the step.
                const scalar remaining = globalDt - localT;

                if (remaining <= ROOTSMALL*globalDt)
                {
                    localT = globalDt;
                    timeComplete = true;
                    break;
                }

                localDt = min(remaining, localDt);
                localDt_[celli] = localDt;
            }
            else
            {
                // An error estimate that is not a number would pass no
                // comparison and leave this branch by none, so it shrinks
                // the step by the most the controller allows. The floor is
                // checked on every rejected step, so that a tolerance the
                // controller cannot meet does not shrink the step without end.
                localDt *=
                    std::isfinite(error)
                  ? min(scalar(1), max(facMin_, fac_/pow(error, 1.0/3.0)))
                  : facMin_;

                if (localDt < minLocalDt)
                {
                    minimumStepReached
                    (
                        celli,
                        localDt,
                        globalDt,
                        oldMoments,
                        "the error estimate, " + Foam::name(error)
                      + ", does not fall below the tolerance"
                    );
                }

                forAll(oldMoments, mi)
                {
                    moments[mi][celli] = oldMoments[mi];
                }

                // Updating local quadrature with old moments
                quadrature.updateLocalQuadrature(celli, true, updateMoments);
            }
        }
    }

    forAll(moments, mi)
    {
        moments[mi].correctBoundaryConditions();
    }

    quadrature.updateBoundaryQuadrature();
}


template<class momentType, class nodeType>
void Foam::realizableOdeSolver<momentType, nodeType>
::read(const dictionary& dict)
{
    const dictionary& odeDict = dict.subDict("odeCoeffs");
    solveSources_ = odeDict.lookupOrDefault<Switch>("solveSources", true);
    solveOde_ = odeDict.lookupOrDefault<Switch>("solveOde", true);

    (odeDict.lookup("ATol")) >> ATol_;
    (odeDict.lookup("RTol")) >> RTol_;
    (odeDict.lookup("fac")) >> fac_;
    (odeDict.lookup("facMin")) >> facMin_;
    (odeDict.lookup("facMax")) >> facMax_;
    (odeDict.lookup("minLocalDt")) >> minLocalDt_;
}


// ************************************************************************* //
