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

#include "conditionalMomentInversion.H"
#include "addToRunTimeSelectionTable.H"


// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace multivariateMomentInversions
{
    defineTypeNameAndDebug(conditional, 0);
    addToRunTimeSelectionTable
    (
        multivariateMomentInversion,
        conditional,
        dictionary
    );
}
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::multivariateMomentInversions::conditional::conditional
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
        0,
        Zero
    ),
    conditionalWeights_(nNodes_.size()),
    conditionalAbscissae_(nNodes_.size()),
    conditionalMoments_(nNodes_.size()),
    conditionalMagnitudes_(nNodes_.size()),
    invVR_(nNodes_.size() - 1),
    solvedNodes_(nNodes_.size() - 1),
    momentInverters_(nNodes_.size()),
    smallM0_(SMALL),
    smallZeta_(0),
    clipToSupports_(true),
    nClipped_(0),
    allRealizable_(true),
    beyondMomentSpace_(false),
    momentSpaceExcess_(0)
{
    if (supports_.size() != nNodes_.size())
    {
        FatalIOErrorInFunction(dict)
            << "The conditional inversion needs one support for every "
            << "coordinate." << nl
            << "    supports = " << supports_.size()
            << ", coordinates = " << nNodes_.size() << nl
            << exit(FatalIOError);
    }

    forAll(momentInverters_, dimi)
    {
        dictionary inverterDict
        (
            dict.subDict("basicQuadrature" + Foam::name(dimi))
        );

        // The zero-order moment of a conditional set is one, not the one the
        // threshold is given for
        if (dimi > 0)
        {
            inverterDict.remove("smallM0");
        }

        momentInverters_.set
        (
            dimi,
            univariateMomentInversion::New(inverterDict, nNodes_[dimi]).ptr()
        );

        smallZeta_ = max(smallZeta_, momentInverters_[dimi].smallZeta());
    }

    smallM0_ = momentInverters_[0].smallM0();

    moments_.correctSmallM0(smallM0_);
    moments_.correctSmallZeta(smallZeta_);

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

    checkMomentsAndNodes(dict);

    forAll(nNodes_, dimi)
    {
        const label nDimensions = dimi + 1;
        labelList pos(nDimensions);

        DynamicList<labelList> indexes;
        setNodeIndexes(indexes, nDimensions, nNodes_, 0, pos);

        conditionalWeights_.set
        (
            dimi,
            new mappedList<scalar>(indexes.size(), indexes, Zero)
        );

        conditionalAbscissae_.set
        (
            dimi,
            new mappedList<scalar>(indexes.size(), indexes, Zero)
        );

        // The last index is the order of the conditional moment, the ones
        // before it nodes or orders of their directions
        labelList nOrders(nNodes_);
        nOrders[dimi] = nPureMoments_[dimi];

        DynamicList<labelList> orders;
        setNodeIndexes(orders, nDimensions, nOrders, 0, pos);

        conditionalMoments_.set(dimi, new PtrList<mappedList<scalar>>(dimi));

        conditionalMagnitudes_.set
        (
            dimi,
            new PtrList<mappedList<scalar>>(dimi)
        );

        for (label dimj = 0; dimj < dimi; dimj++)
        {
            conditionalMoments_[dimi].set
            (
                dimj,
                new mappedList<scalar>(orders.size(), orders, Zero)
            );

            conditionalMagnitudes_[dimi].set
            (
                dimj,
                new mappedList<scalar>(orders.size(), orders, Zero)
            );
        }
    }

    forAll(invVR_, dimi)
    {
        labelList pos(dimi);

        DynamicList<labelList> indexes;
        setNodeIndexes(indexes, dimi, nNodes_, 0, pos);

        invVR_.set
        (
            dimi,
            new mappedList<scalarSquareMatrix>
            (
                indexes.size(),
                indexes,
                scalarSquareMatrix(nNodes_[dimi], scalar(0))
            )
        );

        solvedNodes_.set
        (
            dimi,
            new mappedList<labelList>(indexes.size(), indexes, labelList())
        );
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::multivariateMomentInversions::conditional::~conditional()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::multivariateMomentInversions::conditional::checkMomentsAndNodes
(
    const dictionary& dict
)
{
    label nAllNodes = 1;

    forAll(nNodes_, dimi)
    {
        nAllNodes *= nNodes_[dimi];

        if (nPureMoments_[dimi] < 2)
        {
            FatalIOErrorInFunction(dict)
                << "The conditional inversion needs two moments or more in "
                << "every direction." << nl
                << "    direction = " << dimi
                << ", moments = " << nPureMoments_[dimi] << nl
                << exit(FatalIOError);
        }

        // The nodes the rule of the direction gives of its moments, where all
        // of them are realizable, as those of a uniform distribution on
        // [0, 1] are on every support
        label nRuleNodes = nPureMoments_[dimi]/2;

        if (nNodes_[dimi] >= nRuleNodes)
        {
            univariateMomentSet uniform(emptyUnivariateSet(dimi, SMALL));

            forAll(uniform, mi)
            {
                uniform[mi] = 1.0/(mi + 1);
            }

            momentInverters_[dimi].calcNQuadratureNodes(uniform);
            nRuleNodes = momentInverters_[dimi].nNodes();
        }

        if (nNodes_[dimi] != nRuleNodes)
        {
            FatalIOErrorInFunction(dict)
                << "The nodes of the quadrature are not those the rule of "
                << "the direction gives of its moments." << nl
                << "    direction = " << dimi
                << ", moments = " << nPureMoments_[dimi]
                << ", nodes = " << nNodes_[dimi]
                << ", nodes of the rule = " << nRuleNodes << nl
                << exit(FatalIOError);
        }

        // The quadrature of a direction others are conditioned on has to
        // reproduce the moments the conditional systems are written for
        if (dimi < nNodes_.size() - 1 && nPureMoments_[dimi] < nNodes_[dimi])
        {
            FatalIOErrorInFunction(dict)
                << "A direction others are conditioned on needs as many pure "
                << "moments as nodes." << nl
                << "    direction = " << dimi
                << ", moments = " << nPureMoments_[dimi]
                << ", nodes = " << nNodes_[dimi] << nl
                << exit(FatalIOError);
        }

        labelList nOrders(nNodes_);
        nOrders[dimi] = nPureMoments_[dimi];

        labelList pos(dimi + 1);
        DynamicList<labelList> orders;
        setNodeIndexes(orders, dimi + 1, nOrders, 0, pos);

        for (const labelList& order : orders)
        {
            if (!moments_.found(order))
            {
                FatalIOErrorInFunction(dict)
                    << "The conditional inversion needs a moment the set "
                    << "does not hold." << nl
                    << "    order = " << order << nl
                    << exit(FatalIOError);
            }
        }
    }

    if (nodeIndexes_.size() != nAllNodes)
    {
        FatalIOErrorInFunction(dict)
            << "The conditional inversion needs every combination of the "
            << "nodes of its directions." << nl
            << "    nodes = " << nodeIndexes_.size()
            << ", combinations = " << nAllNodes << nl
            << exit(FatalIOError);
    }
}


Foam::univariateMomentSet
Foam::multivariateMomentInversions::conditional::emptyUnivariateSet
(
    const label dimi,
    const scalar smallM0
) const
{
    const univariateMomentInversion& inverter = momentInverters_[dimi];

    return univariateMomentSet
    (
        nPureMoments_[dimi],
        supports_[dimi],
        smallM0,
        inverter.smallZeta(),
        Zero,
        inverter.nAdditionalQuadraturePoints(nPureMoments_[dimi])
    );
}


bool Foam::multivariateMomentInversions::conditional::invert
(
    const multivariateMomentSet& moments
)
{
    reset();

    nClipped_ = 0;
    allRealizable_ = true;
    beyondMomentSpace_ = false;
    momentSpaceExcess_ = 0;

    forAll(conditionalWeights_, dimi)
    {
        forAll(conditionalWeights_[dimi], ai)
        {
            conditionalWeights_[dimi][ai] = 0;
            conditionalAbscissae_[dimi][ai] = 0;
        }
    }

    if (mag(moments(0)) < smallM0_)
    {
        return true;
    }

    moments_ = moments;

    // The primary direction
    univariateMomentSet momentsToInvert(emptyUnivariateSet(0, smallM0_));

    forAll(momentsToInvert, mi)
    {
        momentsToInvert[mi] = moments(mi);
    }

    if (!momentsToInvert.isRealizable(false))
    {
        return false;
    }

    {
        labelList pos(1, Zero);
        invertConditionalMoments(0, momentsToInvert, pos);
    }

    // The directions conditioned on the ones before them
    for (label dimi = 1; dimi < nNodes_.size(); dimi++)
    {
        labelList posVR(dimi, Zero);
        setVR(dimi - 1, posVR, 0);

        labelList pos(dimi + 1, Zero);

        for (label dimj = 0; dimj < dimi; dimj++)
        {
            cycleAlphaCM(dimi, dimj, 0, pos);
        }

        cycleAlphaWheeler(dimi, 0, pos);
    }

    // The nodes of the quadrature, from those of every direction
    forAll(nodeIndexes_, nodei)
    {
        const labelList& nodeIndex = nodeIndexes_[nodei];

        scalar weight = 1;

        label vi = 0;
        label si = 0;

        forAll(nodeIndex, dimi)
        {
            const labelList pos(SubList<label>(nodeIndex, dimi + 1));
            const scalar abscissa = conditionalAbscissae_[dimi](pos);

            weight *= conditionalWeights_[dimi](pos);

            if (vi < nVelocityDimensions_ && velocityIndexes_[vi] == dimi)
            {
                velocityAbscissae_[nodei][vi++] = abscissa;
            }
            else
            {
                abscissae_[nodei][si++] = abscissa;
            }
        }

        weights_[nodei] = weight;
    }

    if (!allRealizable_)
    {
        recordLostMoments();
    }

    return true;
}


void Foam::multivariateMomentInversions::conditional::setNodeIndexes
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
        // The mapped lists take the indexes as they are, whatever the
        // number of nodes of a direction
        indexes.append(pos);
    }
}


void Foam::multivariateMomentInversions::conditional::mergeNodes
(
    const label nodei,
    scalarList& weights,
    scalarList& abscissae
)
{
    label nearest = -1;

    forAll(weights, nodej)
    {
        if
        (
            nodej != nodei
         && weights[nodej] > 0
         && (
                nearest < 0
             || mag(abscissae[nodej] - abscissae[nodei])
              < mag(abscissae[nearest] - abscissae[nodei])
            )
        )
        {
            nearest = nodej;
        }
    }

    const scalar weight = weights[nodei] + weights[nearest];

    abscissae[nearest] +=
        (abscissae[nodei] - abscissae[nearest])*(weights[nodei]/weight);

    weights[nearest] = weight;
    weights[nodei] = 0;
}


void Foam::multivariateMomentInversions::conditional::invertConditionalMoments
(
    const label dimi,
    univariateMomentSet& moments,
    labelList& pos
)
{
    univariateMomentInversion& inverter = momentInverters_[dimi];

    if (moments.nRealizableMoments(false) < moments.size())
    {
        allRealizable_ = false;
    }

    inverter.invert(moments);

    const scalarList& weights = inverter.weights();
    const scalarList& abscissae = inverter.abscissae();

    if (weights.size() > nNodes_[dimi])
    {
        FatalErrorInFunction
            << "The inversion of direction " << dimi << " returned "
            << weights.size() << " nodes, more than the " << nNodes_[dimi]
            << " the quadrature holds" << nl
            << abort(FatalError);
    }

    forAll(weights, nodei)
    {
        pos[dimi] = nodei;
        conditionalWeights_[dimi](pos) = weights[nodei];
        conditionalAbscissae_[dimi](pos) = abscissae[nodei];
    }
}


void Foam::multivariateMomentInversions::conditional::recordLostMoments()
{
    for (const labelList& order : momentOrders_)
    {
        // The last direction of the moment
        label dimi = 0;

        forAll(order, dimj)
        {
            if (order[dimj] > 0)
            {
                dimi = dimj;
            }
        }

        const univariateMomentInversion& inverter = momentInverters_[dimi];
        const label nMoments = nPureMoments_[dimi];

        // The moments the quadrature reproduces: a rule of no node beyond
        // those of Gauss does not use the last of an odd number of moments
        bool held =
            order[dimi]
          < (
                inverter.nAdditionalQuadraturePoints(nMoments) > 0
              ? nMoments
              : 2*(nMoments/2)
            );

        for (label dimj = 0; dimj < dimi; dimj++)
        {
            held = held && order[dimj] < nNodes_[dimj];
        }

        if (!held)
        {
            continue;
        }

        scalar carried = 0;
        scalar magnitude = 0;

        for (const labelList& nodeIndex : nodeIndexes_)
        {
            scalar term = weights_(nodeIndex);

            for (label dimj = 0; dimj <= dimi; dimj++)
            {
                const labelList pos(SubList<label>(nodeIndex, dimj + 1));
                term *= pow(conditionalAbscissae_[dimj](pos), order[dimj]);
            }

            carried += term;
            magnitude += mag(term);
        }

        const scalar moment = moments_(order);
        const scalar lost = mag(moment - carried);

        // On R the moment may be zero, and what its terms add up to is not
        const scalar scale = max(mag(moment), magnitude);

        // What the tolerances of the directions put on the boundary of the
        // moment space is not lost
        scalar tolerance = 0;

        for (label dimj = 0; dimj <= dimi; dimj++)
        {
            tolerance =
                max(tolerance, momentInverters_[dimj].boundaryTolerance());

            if (supports_[dimj] == supportType::RPlus)
            {
                tolerance =
                    max(tolerance, momentInverters_[dimj].zetaTolerance());
            }
        }

        if (lost > tolerance*scale)
        {
            beyondMomentSpace_ = true;
            momentSpaceExcess_ = max(momentSpaceExcess_, lost/scale);
        }
    }
}


void Foam::multivariateMomentInversions::conditional::cycleAlphaCM
(
    const label dimi,
    const label dimj,
    label ai,
    labelList& pos
)
{
    if (ai == dimj)
    {
        cycleAlphaCM(dimi, dimj, ai + 1, pos);

        return;
    }

    if (ai <= dimi)
    {
        const label n = ai < dimi ? nNodes_[ai] : nPureMoments_[dimi];

        for (label i = 0; i < n; i++)
        {
            pos[ai] = i;
            cycleAlphaCM(dimi, dimj, ai + 1, pos);
        }

        return;
    }

    mappedList<scalar>& moments = conditionalMoments_[dimi][dimj];
    mappedList<scalar>& magnitudes = conditionalMagnitudes_[dimi][dimj];

    for (label nodei = 0; nodei < nNodes_[dimj]; nodei++)
    {
        pos[dimj] = nodei;
        moments(pos) = 0;
        magnitudes(pos) = 0;
    }

    const labelList posVR(SubList<label>(pos, dimj));
    const scalarSquareMatrix& invVR = invVR_[dimj](posVR);
    const labelList& solvedNodes = solvedNodes_[dimj](posVR);

    // The moments of the previous solve, or those of the set
    scalarList nu(solvedNodes.size());
    scalarList magNu(solvedNodes.size());

    forAll(nu, k)
    {
        pos[dimj] = k;

        if (dimj == 0)
        {
            nu[k] = moments_(pos);
            magNu[k] = mag(nu[k]);
        }
        else
        {
            nu[k] = conditionalMoments_[dimi][dimj - 1](pos);
            magNu[k] = conditionalMagnitudes_[dimi][dimj - 1](pos);
        }
    }

    forAll(solvedNodes, i)
    {
        pos[dimj] = solvedNodes[i];

        scalar& moment = moments(pos);
        scalar& magnitude = magnitudes(pos);

        forAll(nu, k)
        {
            moment += invVR(i, k)*nu[k];
            magnitude += mag(invVR(i, k))*magNu[k];
        }
    }
}


void Foam::multivariateMomentInversions::conditional::setVR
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
            setVR(dimj, pos, ai + 1);
        }

        return;
    }

    scalarList weights(nNodes_[dimj]);
    scalarList abscissae(nNodes_[dimj]);

    // The magnitudes of the moments the nodes come from
    scalarList magMoments(nNodes_[dimj]);

    forAll(weights, nodei)
    {
        pos[dimj] = nodei;
        weights[nodei] = conditionalWeights_[dimj](pos);
        abscissae[nodei] = conditionalAbscissae_[dimj](pos);

        magMoments[nodei] =
            dimj == 0
          ? mag(moments_(pos))
          : conditionalMagnitudes_[dimj][dimj - 1](pos);
    }

    const labelList posVR(SubList<label>(pos, dimj));
    labelList& solvedNodes = solvedNodes_[dimj](posVR);
    scalarSquareMatrix& invVR = invVR_[dimj](posVR);

    // The conditional solve all the quadratures share, over the nodes that
    // carry weight, zero being an ordinary abscissa. Each pass makes one
    // node of two the solve cannot tell apart, until it can.
    while (true)
    {
        const bool distinct = Vandermonde::conditionalInverse
        (
            abscissae,
            weights,
            0,
            VSMALL,
            solvedNodes,
            invVR
        );

        if (solvedNodes.size() < 2)
        {
            break;
        }

        label unresolved = -1;

        if (distinct)
        {
            // The round-off of the moments in the weight of each node, over
            // the weight
            scalar largest = 1;

            forAll(solvedNodes, i)
            {
                scalar roundOff = 0;

                forAll(solvedNodes, k)
                {
                    roundOff += SMALL*mag(invVR(i, k))*magMoments[k];
                }

                if (roundOff >= largest)
                {
                    largest = roundOff;
                    unresolved = solvedNodes[i];
                }
            }
        }
        else
        {
            // The node closest to another, over its abscissa
            scalar smallest = GREAT;

            forAll(solvedNodes, i)
            {
                for (label j = i + 1; j < solvedNodes.size(); j++)
                {
                    const scalar xi = abscissae[solvedNodes[i]];
                    const scalar xj = abscissae[solvedNodes[j]];

                    const scalar distance =
                        mag(xi - xj)/max(max(mag(xi), mag(xj)), VSMALL);

                    if (distance < smallest)
                    {
                        smallest = distance;
                        unresolved = solvedNodes[i];
                    }
                }
            }
        }

        if (unresolved < 0)
        {
            break;
        }

        mergeNodes(unresolved, weights, abscissae);
    }

    forAll(weights, nodei)
    {
        pos[dimj] = nodei;
        conditionalWeights_[dimj](pos) = weights[nodei];
        conditionalAbscissae_[dimj](pos) = abscissae[nodei];
    }
}


void Foam::multivariateMomentInversions::conditional::cycleAlphaWheeler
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
            cycleAlphaWheeler(dimi, ai + 1, pos);
        }

        return;
    }

    // The weight of the node the moments are conditioned on
    scalar weight = 1;

    for (label dimj = 0; dimj < dimi; dimj++)
    {
        weight *=
            conditionalWeights_[dimj]
            (
                labelList(SubList<label>(pos, dimj + 1))
            );
    }

    // No distribution is conditioned on a node of no weight
    if (weight <= VSMALL)
    {
        return;
    }

    const supportType support = supports_[dimi];

    const mappedList<scalar>& moments = conditionalMoments_[dimi][dimi - 1];

    pos[dimi] = 1;

    const scalar mean = moments(pos);

    scalar meanInSupport = mean;

    if (support != supportType::R)
    {
        meanInSupport = max(meanInSupport, scalar(0));
    }

    if (support == supportType::ZeroOne)
    {
        meanInSupport = min(meanInSupport, scalar(1));
    }

    // One node at the conditional mean
    auto setOneNode = [&](const scalar abscissa)
    {
        pos[dimi] = 0;
        conditionalWeights_[dimi](pos) = 1;
        conditionalAbscissae_[dimi](pos) = abscissa;
    };

    if (meanInSupport != mean)
    {
        setOneNode(clipToSupports_ ? meanInSupport : mean);

        // Counted by what it changes of the mean of the cell
        labelList order(dimi + 1, Zero);
        order[dimi] = 1;

        if
        (
            clipToSupports_
         && weight*mag(mean - meanInSupport)
          > momentInverters_[dimi].boundaryTolerance()*mag(moments_(order))
        )
        {
            nClipped_++;
        }
        else
        {
            allRealizable_ = false;
        }

        return;
    }

    univariateMomentSet momentsToInvert(emptyUnivariateSet(dimi, SMALL));

    momentsToInvert[0] = 1;

    for (label mi = 1; mi < nPureMoments_[dimi]; mi++)
    {
        pos[dimi] = mi;
        momentsToInvert[mi] = moments(pos);
    }

    if (!momentsToInvert.isRealizable(false))
    {
        setOneNode(mean);
        allRealizable_ = false;

        return;
    }

    invertConditionalMoments(dimi, momentsToInvert, pos);
}


Foam::scalar Foam::multivariateMomentInversions::conditional::smallM0() const
{
    return smallM0_;
}


Foam::scalar Foam::multivariateMomentInversions::conditional::smallZeta() const
{
    return smallZeta_;
}


// ************************************************************************* //
