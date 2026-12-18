/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2015-2018 by Alberto Passalacqua
    Contributed 2018-07-31 to the OpenFOAM Foundation
    Copyright (C) 2018 OpenFOAM Foundation
    Copyright (C) 2019-2026 Alberto Passalacqua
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

#include "conditionalGQMOMMomentInversion.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace multivariateMomentInversions
{
    defineTypeNameAndDebug(conditionalGQMOM, 0);

    addToRunTimeSelectionTable
    (
        multivariateMomentInversion,
        conditionalGQMOM,
        dictionary
    );
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::multivariateMomentInversions::conditionalGQMOM::conditionalGQMOM
(
    const dictionary& dict,
    const labelListList& momentOrders,
    const labelListList& nodeIndexes,
    const labelList& velocityIndexes
)
:
    multivariateMomentInversion
    (
        dict,
        momentOrders,
        nodeIndexes,
        velocityIndexes
    ),
    nPureMoments_(nNodes_.size(), 0),
    supports_(wordListToSupportTypeList(dict.lookup("supports"))),
    moments_
    (
        momentOrders.size(),
        momentOrders,
        supports_,
        SMALL,
        SMALL,
        Zero
    ),
    conditionalWeights_(nNodes_.size()),
    conditionalMoments_(nNodes_.size()),
    invVR_(nNodes_.size() - 1),
    solvedNodes_(nNodes_.size() - 1),
    momentInverters_(nNodes_.size()),
    vi_(0),
    si_(0),
    smallM0_(0),
    smallZeta_(0),
    varianceTolerance_
    (
        dict.lookupOrDefault<scalar>("conditionalVarianceTolerance", 1e-8)
    ),
    beyondMomentSpace_(false),
    momentSpaceExcess_(0),
    primaryScale_(1.0),
    clipToSupports_(true),
    nClipped_(0)
{
    if (supports_.size() != nNodes_.size())
    {
        FatalIOErrorInFunction(dict)
            << "supports has " << supports_.size()
            << " entries, expected " << nNodes_.size()
            << exit(FatalIOError);
    }

    if (varianceTolerance_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "conditionalVarianceTolerance must be non-negative, but is "
            << varianceTolerance_ << exit(FatalIOError);
    }

    forAll(momentInverters_, dimi)
    {
        momentInverters_.set
        (
            dimi,
            univariateMomentInversion::New
            (
                dict.subDict("basicQuadrature" + Foam::name(dimi)),
                nNodes_[dimi]
            ).ptr()
        );

        smallM0_ = max(smallM0_, momentInverters_[dimi].smallM0());
        smallZeta_ = max(smallZeta_, momentInverters_[dimi].smallZeta());

        moments_.correctSmallM0(smallM0_);
        moments_.correctSmallZeta(smallZeta_);
    }

    forAll(momentOrders_, mi)
    {
        forAll(nPureMoments_, dimi)
        {
            nPureMoments_[dimi] =
                max
                (
                    nPureMoments_[dimi],
                    momentOrders_[mi][dimi] + 1
                );
        }
    }

    for (label dimi = 1; dimi < nPureMoments_.size(); dimi++)
    {
        if (nPureMoments_[dimi] < 2)
        {
            FatalIOErrorInFunction(dict)
                << "Direction " << dimi << " has only " << nPureMoments_[dimi]
                << " moment(s); conditionalGQMOM requires at least 2."
                << exit(FatalIOError);
        }
    }

    labelList nNodesCM = nNodes_;

    forAll(nNodes_, dimi)
    {
        label nDimensions = dimi + 1;
        labelList pos(nDimensions);
        DynamicList<labelList> condNodeIndexes;
        setNodeIndexes(condNodeIndexes, nDimensions, nNodes_, 0, pos);
        label nCmpts = condNodeIndexes.size();

        conditionalWeights_.set
        (
            dimi,
            new mappedScalarList(nCmpts, condNodeIndexes, Zero)
        );
    }

    forAll(conditionalMoments_, dimi)
    {
        nNodesCM = nNodes_;
        nNodesCM[dimi] = max(2*nNodes_[dimi], nPureMoments_[dimi]);

        label nDimensions = dimi + 1;
        labelList pos(nDimensions);
        DynamicList<labelList> conditionalIndexes;
        setNodeIndexes(conditionalIndexes, nDimensions, nNodesCM, 0, pos);

        label nCmpts = conditionalIndexes.size();

        conditionalMoments_.set
        (
            dimi,
            new PtrList<mappedList<scalar>>(dimi + 1)
        );

        forAll(conditionalMoments_[dimi], dimj)
        {
            conditionalMoments_[dimi].set
            (
                dimj,
                new mappedList<scalar>(nCmpts, conditionalIndexes, Zero)
            );
        }
    }

    forAll(invVR_, dimi)
    {
        label nDimensions = dimi;
        labelList pos(nDimensions);
        DynamicList<labelList> VRIndexes;
        setNodeIndexes(VRIndexes, nDimensions, nNodes_, 0, pos);
        label nCmpts = VRIndexes.size();

        invVR_.set
        (
            dimi,
            new mappedList<scalarSquareMatrix>
            (
                nCmpts,
                VRIndexes,
                scalarSquareMatrix(nNodes_[dimi], scalar(0))
            )
        );

        solvedNodes_.set
        (
            dimi,
            new mappedList<labelList>
            (
                nCmpts,
                VRIndexes,
                labelList()
            )
        );
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::multivariateMomentInversions::conditionalGQMOM::~conditionalGQMOM()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

bool Foam::multivariateMomentInversions::conditionalGQMOM::invert
(
    const multivariateMomentSet& moments
)
{
    reset();
    nClipped_ = 0;
    beyondMomentSpace_ = false;
    momentSpaceExcess_ = 0;

    forAll(invVR_, dimi)
    {
        forAll(invVR_[dimi], ai)
        {
            invVR_[dimi][ai] = scalarSquareMatrix(nNodes_[dimi]);
            solvedNodes_[dimi][ai].clear();
        }

        forAll(conditionalMoments_[dimi], dimj)
        {
            forAll(conditionalMoments_[dimi][dimj], ai)
            {
                conditionalMoments_[dimi][dimj][ai] = 0.0;
            }
        }
    }

    forAll(conditionalWeights_, dimi)
    {
        forAll(conditionalWeights_[dimi], ai)
        {
            conditionalWeights_[dimi][ai] = 0.0;
        }
    }

    moments_ = moments;

    // Invert primary direction first
    labelList pos(nNodes_.size(), 0);

    // GQMOM writes the recurrence coefficients of all nNodes_[0] nodes, so
    // the moment set must be sized for the additional quadrature points.
    univariateMomentSet momentsToInvert
    (
        nPureMoments_[0],
        supports_[0],
        smallM0_,
        smallZeta_,
        scalar(0),
        max(nNodes_[0] - nPureMoments_[0]/2, label(0))
    );

    // Invert the primary direction in the scaled coordinate L/primaryScale_,
    // so that the recurrence terms tested for realizability are of order one.
    // Skip scaling for fixed-node rules (GaussRadau / GaussLobatto) whose
    // prescribed abscissae are defined in physical coordinates.
    primaryScale_ = 1.0;

    const word& primaryType = momentInverters_[0].type();
    const bool fixedPrimaryNodes =
        primaryType == "GaussRadau" || primaryType == "GaussLobatto";

    if
    (
        !fixedPrimaryNodes
     && supports_[0] == supportType::RPlus
     && moments(0) > smallM0_
    )
    {
        const scalar meanAbscissa = moments(1)/moments(0);

        if (meanAbscissa > VSMALL)
        {
            primaryScale_ = meanAbscissa;
        }
    }

    {
        scalar scalePower = 1.0;

        forAll(momentsToInvert, mi)
        {
            momentsToInvert[mi] = moments(mi)/scalePower;
            scalePower *= primaryScale_;
        }
    }

    // An all-zero moment set represents a valid empty (vacuum) distribution.
    bool allZero = true;

    forAll(moments_, mi)
    {
        if (moments_[mi] != 0)
        {
            allZero = false;
            break;
        }
    }

    if (allZero)
    {
        return true;
    }

    if (!momentsToInvert.isRealizable(false))
    {
        return false;
    }

    momentInverters_[0].invert(momentsToInvert);

    if (momentInverters_[0].boundaryBeyond())
    {
        beyondMomentSpace_ = true;
        momentSpaceExcess_ =
            max(momentSpaceExcess_, momentInverters_[0].boundaryExcess());
    }

    const scalarList& weights = momentInverters_[0].weights();

    // Abscissae in the unscaled coordinate
    const scalarList abscissae
    (
        primaryScale_*momentInverters_[0].abscissae()
    );

    // Reject if the univariate inverter returns more nodes than declared.
    const label nPrimaryNodes = momentInverters_[0].nNodes();

    if (nPrimaryNodes > nNodes_[0])
    {
        return false;
    }

    if (debug)
    {
        Info<< "conditionalGQMOM: direction 0, moments " << momentsToInvert
            << ", realizable moments "
            << momentsToInvert.nRealizableMoments(false)
            << ", nodes " << SubList<scalar>(abscissae, nPrimaryNodes)
            << ", weights " << SubList<scalar>(weights, nPrimaryNodes)
            << endl;
    }

    vi_ = 0;
    si_ = 0;

    for (label nodei = 0; nodei < nPrimaryNodes; nodei++)
    {
        conditionalWeights_[0](nodei) = weights[nodei];
    }

    forAll(nodeIndexes_, nodei)
    {
        const label index = nodeIndexes_[nodei][0];

        if (index < nPrimaryNodes)
        {
            weights_[nodei] = weights[index];

            if (vi_ < velocityIndexes_.size() && velocityIndexes_[vi_] == 0)
            {
                velocityAbscissae_[nodei][0] = abscissae[index];
            }
            else
            {
                abscissae_[nodei][0] = abscissae[index];
            }
        }
    }

    // Solve remaining directions
    for (label dimi = 1; dimi < nNodes_.size(); dimi++)
    {
        // Set invVR matrices
        {
            labelList posVR(dimi, 0);

            if (!setVR(dimi - 1, posVR, 0))
            {
                return false;
            }
        }

        for (label dimj = 0; dimj < dimi; dimj++)
        {
            labelList posC(dimi + 1, 0);
            cycleAlphaCM(dimi, dimj, 0, posC);
        }

        if (vi_ < velocityIndexes_.size() && velocityIndexes_[vi_] == dimi - 1)
        {
            vi_++;

            if (vi_ >= velocityIndexes_.size())
            {
                vi_ = 0;
            }
        }
        else
        {
            si_++;
        }

        labelList posW(dimi + 1, 0);

        if (!cycleAlphaWheeler(dimi, 0, posW))
        {
            return false;
        }
    }

    return true;
}


void Foam::multivariateMomentInversions::conditionalGQMOM::setNodeIndexes
(
    DynamicList<labelList>& indexes,
    const label nDimensions,
    const labelList& nNodes,
    label dimi,
    labelList& pos
)
{
    if (dimi < nDimensions)
    {
        for (label i = 0; i < nNodes[dimi]; i++)
        {
            pos[dimi] = i;
            setNodeIndexes(indexes, nDimensions, nNodes, dimi + 1, pos);
        }
    }
    else
    {
        indexes.append(pos);
    }
}


void Foam::multivariateMomentInversions::conditionalGQMOM::cycleAlphaCM
(
    const label dimi,
    const label dimj,
    label ai,
    labelList& pos
)
{
    if (dimj == ai)
    {
        cycleAlphaCM(dimi, dimj, ai + 1, pos);

        return;
    }
    else if (ai < dimi)
    {
        for (label i = 0; i < nNodes_[ai]; i++)
        {
            pos[ai] = i;
            cycleAlphaCM(dimi, dimj, ai + 1, pos);
        }

        return;
    }
    else if (ai == dimi)
    {
        for (label i = 0; i < nPureMoments_[dimi]; i++)
        {
            pos[dimi] = i;
            cycleAlphaCM(dimi, dimj, ai + 1, pos);
        }

        return;
    }
    else
    {
        labelList posVR(max(1, dimj), 0);

        if (dimj != 0)
        {
            for (label i = 0; i < posVR.size(); i++)
            {
                posVR[i] = pos[i];
            }
        }

        const scalarSquareMatrix& invVR = invVR_[dimj](posVR);
        const labelList& solvedNodes = solvedNodes_[dimj](posVR);
        const label size = invVR.m();

        for (label i = 0; i < nNodes_[dimj]; i++)
        {
            pos[dimj] = i;
            conditionalMoments_[dimi][dimj](pos) = 0.0;
        }

        if (size == 0)
        {
            return;
        }

        scalarRectangularMatrix nu(size, 1, Zero);

        for (label i = 0; i < size; i++)
        {
            pos[dimj] = i;

            if (dimj == 0)
            {
                labelList posM(nNodes_.size(), 0);

                for (label mi = 0; mi < pos.size(); mi++)
                {
                    posM[mi] = pos[mi];
                }

                nu(i, 0) = moments_(posM)/pow(primaryScale_, i);
            }
            else
            {
                nu(i, 0) = conditionalMoments_[dimi][dimj - 1](pos);
            }
        }

        const scalarRectangularMatrix gamma(invVR*nu);

        for (label k = 0; k < size; k++)
        {
            pos[dimj] = solvedNodes[k];
            conditionalMoments_[dimi][dimj](pos) = gamma(k, 0);
        }
    }
}


bool Foam::multivariateMomentInversions::conditionalGQMOM::setVR
(
    const label dimj,
    labelList& pos,
    label ai
)
{
    if (ai < dimj)
    {
        for (label i = 0; i < nNodes_[ai]; i++)
        {
            pos[ai] = i;

            if (!setVR(dimj, pos, ai + 1))
            {
                return false;
            }
        }

        return true;
    }
    else
    {
        scalarList weights(nNodes_[dimj], Zero);
        scalarList x(nNodes_[dimj], Zero);

        for (label nodei = 0; nodei < nNodes_[dimj]; nodei++)
        {
            pos[dimj] = nodei;
            scalar abscissa = 0.0;
            const scalar weight = conditionalWeights_[dimj](pos);

            if (vi_ < velocityIndexes_.size() && velocityIndexes_[vi_] == dimj)
            {
                abscissa = velocityAbscissae_(pos)[vi_];
            }
            else
            {
                abscissa = abscissae_(pos)[si_];
            }

            // The Vandermonde system of the primary direction is solved in
            // the scaled coordinate; see cycleAlphaCM.
            if (dimj == 0)
            {
                abscissa /= primaryScale_;
            }

            x[nodei] = abscissa;
            weights[nodei] = weight;
        }

        labelList solvedNodes;
        scalarSquareMatrix invVRSolved;

        if
        (
            !Vandermonde::conditionalInverse
            (
                x,
                weights,
                scalar(0),
                VSMALL,
                solvedNodes,
                invVRSolved
            )
        )
        {
            return false;
        }

        labelList posVR(max(1, dimj), 0);

        if (dimj > 0)
        {
            for (label posi = 0; posi < posVR.size(); posi++)
            {
                posVR[posi] = pos[posi];
            }
        }

        invVR_[dimj](posVR) = invVRSolved;
        solvedNodes_[dimj](posVR) = solvedNodes;
    }

    return true;
}


bool Foam::multivariateMomentInversions::conditionalGQMOM::cycleAlphaWheeler
(
    const label dimi,
    label ai,
    labelList& pos
)
{
    if (ai < dimi)
    {
        for (label i = 0; i < nNodes_[ai]; i++)
        {
            pos[ai] = i;

            if (!cycleAlphaWheeler(dimi, ai + 1, pos))
            {
                return false;
            }
        }

        return true;
    }
    else
    {
        pos[dimi] = 0;
        const scalar cm0 = conditionalMoments_[dimi][dimi - 1](pos);

        if (mag(cm0) < SMALL)
        {
            for (label nodei = 0; nodei < nNodes_[dimi]; nodei++)
            {
                pos[dimi] = nodei;
                conditionalWeights_[dimi](pos) = cm0/nNodes_[dimi];
            }

            forAll(nodeIndexes_, nodei)
            {
                const labelList& nodeIndex = nodeIndexes_[nodei];
                pos[dimi] = nodeIndex[dimi];

                if (compare(pos, nodeIndex))
                {
                    weights_[nodei] /= nNodes_[dimi];
                }
            }

            return true;
        }

        // GQMOM writes the recurrence coefficients of all nNodes_[dimi]
        // nodes, so the moment set must be sized for the additional
        // quadrature points.
        univariateMomentSet momentsToInvert
        (
            nPureMoments_[dimi],
            supports_[dimi],
            smallM0_,
            smallZeta_,
            scalar(0),
            max(nNodes_[dimi] - nPureMoments_[dimi]/2, label(0))
        );

        forAll(momentsToInvert, mi)
        {
            pos[dimi] = mi;
            momentsToInvert[mi] = conditionalMoments_[dimi][dimi - 1](pos);
        }

        // Conditional mean, optionally limited to the support
        const supportType& support = supports_[dimi];
        scalar mean = momentsToInvert[1]/cm0;

        if (clipToSupports_)
        {
            if (support == supportType::ZeroOne)
            {
                const scalar clipped = min(max(mean, scalar(0)), scalar(1));

                if (clipped != mean)
                {
                    nClipped_++;
                    mean = clipped;
                }
            }
            else if (support == supportType::RPlus)
            {
                const scalar clipped = max(mean, scalar(0));

                if (clipped != mean)
                {
                    nClipped_++;
                    mean = clipped;
                }
            }
        }

        // One node at the conditional mean represents a conditional
        // distribution without spread. The variance recovered from the
        // Vandermonde solve can be slightly negative in that case.
        bool singleNode = nPureMoments_[dimi] < 3;

        if (!singleNode)
        {
            const scalar variance =
                momentsToInvert[2]/cm0 - sqr(momentsToInvert[1]/cm0);

            const scalar varianceScale =
                support == supportType::ZeroOne
              ? max(mean*(1.0 - mean), scalar(0))
              : sqr(mean);

            const scalar localScale = max(varianceScale, scalar(SMALL));

            // Local forward round-off bound from the last Vandermonde solve
            // (dimj = dimi - 1) for conditional moments of order 1 and 2.
            scalar solveBound = 0;
            {
                const label dimj = dimi - 1;
                labelList posVR(max(1, dimj), 0);

                for (label posi = 0; posi < dimj; posi++)
                {
                    posVR[posi] = pos[posi];
                }

                const labelList& solvedNodes = solvedNodes_[dimj](posVR);
                const scalarSquareMatrix& invVR = invVR_[dimj](posVR);

                label row = -1;

                forAll(solvedNodes, k)
                {
                    if (solvedNodes[k] == pos[dimj])
                    {
                        row = k;
                        break;
                    }
                }

                if (row >= 0)
                {
                    scalar errM1 = 0;
                    scalar errM2 = 0;
                    labelList rhsPos(pos);

                    for (label j = 0; j < solvedNodes.size(); j++)
                    {
                        const scalar invEntry = mag(invVR(row, j));
                        rhsPos[dimj] = j;

                        scalar rhs1 = 0;
                        scalar rhs2 = 0;

                        if (dimj == 0)
                        {
                            labelList posM1(nNodes_.size(), 0);
                            labelList posM2(nNodes_.size(), 0);

                            for (label mi = 0; mi < rhsPos.size(); mi++)
                            {
                                posM1[mi] = rhsPos[mi];
                                posM2[mi] = rhsPos[mi];
                            }

                            posM1[dimi] = 1;
                            posM2[dimi] = 2;

                            const scalar scalePow = pow(primaryScale_, j);
                            rhs1 = mag(moments_(posM1))/scalePow;
                            rhs2 = mag(moments_(posM2))/scalePow;
                        }
                        else
                        {
                            rhsPos[dimi] = 1;
                            rhs1 = mag(conditionalMoments_[dimi][dimj - 1](rhsPos));
                            rhsPos[dimi] = 2;
                            rhs2 = mag(conditionalMoments_[dimi][dimj - 1](rhsPos));
                        }

                        errM1 += invEntry*rhs1;
                        errM2 += invEntry*rhs2;
                    }

                    const scalar solveEps = 100.0*SMALL;
                    solveBound =
                        solveEps*(errM2 + 2.0*mag(mean)*errM1)/mag(cm0);
                }
            }

            const scalar negTolerance =
                max(varianceTolerance_*localScale, solveBound);

            if (variance < -negTolerance)
            {
                // Preserve the realizable subset, but distinguish a genuine
                // violation from round-off in the field diagnostics.
                beyondMomentSpace_ = true;
                momentSpaceExcess_ =
                    max
                    (
                        momentSpaceExcess_,
                        -variance/max(localScale, solveBound)
                    );
            }

            singleNode = variance <= max(varianceTolerance_*localScale, solveBound);
        }

        // Fewer than three realizable moments carry no usable variance
        if (!singleNode)
        {
            momentsToInvert.boundaryTolerance
            (
                momentInverters_[dimi].boundaryTolerance()
            );

            singleNode = momentsToInvert.nRealizableMoments(false) < 3;

            if (singleNode && momentsToInvert.boundaryBeyond(false))
            {
                beyondMomentSpace_ = true;
                momentSpaceExcess_ =
                    max
                    (
                        momentSpaceExcess_,
                        momentsToInvert.boundaryExcess(false)
                    );
            }
        }

        label nConditionalNodes = 1;
        scalarList weights(1, cm0);
        scalarList abscissae(1, mean);

        if (!singleNode)
        {
            // The univariate inversion uses the realizable subset of moments
            momentInverters_[dimi].invert(momentsToInvert);

            if (momentInverters_[dimi].boundaryBeyond())
            {
                beyondMomentSpace_ = true;
                momentSpaceExcess_ =
                    max
                    (
                        momentSpaceExcess_,
                        momentInverters_[dimi].boundaryExcess()
                    );
            }

            nConditionalNodes = momentInverters_[dimi].nNodes();

            if (nConditionalNodes > nNodes_[dimi])
            {
                return false;
            }

            if (nConditionalNodes > 0)
            {
                weights.setSize(nConditionalNodes);
                abscissae.setSize(nConditionalNodes);

                for (label nodei = 0; nodei < nConditionalNodes; nodei++)
                {
                    weights[nodei] = momentInverters_[dimi].weights()[nodei];
                    abscissae[nodei] =
                        momentInverters_[dimi].abscissae()[nodei];
                }
            }
            else
            {
                nConditionalNodes = 1;
            }
        }

        if (debug)
        {
            Info<< "conditionalGQMOM: direction " << dimi
                << ", conditional moments " << momentsToInvert
                << ", nodes " << abscissae << ", weights " << weights
                << (singleNode ? " (single node)" : "") << endl;
        }

        for (label nodei = 0; nodei < nNodes_[dimi]; nodei++)
        {
            pos[dimi] = nodei;
            conditionalWeights_[dimi](pos) =
                nodei < nConditionalNodes ? weights[nodei] : scalar(0);
        }

        forAll(nodeIndexes_, nodei)
        {
            const labelList& nodeIndex = nodeIndexes_[nodei];
            const label index = nodeIndex[dimi];
            pos[dimi] = index;

            if (!compare(pos, nodeIndex))
            {
                continue;
            }

            // Unused nodes keep a valid abscissa and carry no weight
            const scalar abscissa =
                index < nConditionalNodes ? abscissae[index] : mean;

            if (index < nConditionalNodes)
            {
                weights_[nodei] *= weights[index];
            }
            else
            {
                weights_[nodei] = 0;
            }

            if (vi_ < velocityIndexes_.size() && velocityIndexes_[vi_] == dimi)
            {
                velocityAbscissae_[nodei][vi_] = abscissa;
            }
            else
            {
                abscissae_[nodei][si_] = abscissa;
            }
        }

        return true;
    }
}


Foam::scalar
Foam::multivariateMomentInversions::conditionalGQMOM::smallM0() const
{
    return smallM0_;
}


Foam::scalar
Foam::multivariateMomentInversions::conditionalGQMOM::smallZeta() const
{
    return smallZeta_;
}


// ************************************************************************* //
