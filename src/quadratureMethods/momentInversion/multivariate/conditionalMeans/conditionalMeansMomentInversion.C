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

#include "conditionalMeansMomentInversion.H"
#include <functional>
#include "mappedLists.H"
#include "supportType.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace multivariateMomentInversions
{
    defineTypeNameAndDebug(conditionalMeans, 0);

    addToRunTimeSelectionTable
    (
        multivariateMomentInversion,
        conditionalMeans,
        dictionary
    );

    // The name of the inversion as the monokinetic velocity closure
    addNamedToRunTimeSelectionTable
    (
        multivariateMomentInversion,
        conditionalMeans,
        dictionary,
        monoKinetic
    );
}
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::multivariateMomentInversions::conditionalMeans::conditionalMeans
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
    primaryIndex_
    (
        calcPrimaryIndex(momentOrders[0].size(), velocityIndexes_)
    ),
    scalarIndexes_(),
    scalarComponents_(),
    scalarLowestOrders_(),
    nPrimaryMoments_(calcNPrimaryMoments(momentOrders, primaryIndex_)),
    primaryInverter_
    (
        univariateMomentInversion::New
        (
            dict.subDict("basicQuadrature"),
            nodeIndexes.size()
        )
    ),
    nAdditionalQuadraturePoints_
    (
        primaryInverter_().nAdditionalQuadraturePoints(nPrimaryMoments_)
    ),
    nClipped_(0),
    primaryBeyondMomentSpace_(false),
    primaryMomentSpaceExcess_(0),
    clipToSupports_(true),
    smallVelocityWeight_
    (
        dict.lookupOrDefault<scalar>("smallVelocityWeight", 1e-6)
    )
{
    // The abscissae hold the dimensions that are not velocities, in their
    // order: the primary one first, since it is the first of them, and the
    // conditioned scalars after it
    label component = 0;

    for (label dimi = 0; dimi < nDistributionDims_; dimi++)
    {
        if (velocityIndexes_.found(dimi))
        {
            continue;
        }

        if (dimi != primaryIndex_)
        {
            scalarIndexes_.append(dimi);
            scalarComponents_.append(component);
        }

        component++;
    }

    // Where the moments of each scalar begin, read from the set: at <phi>
    // for a scalar of a mixing model, at <x phi> for one conditioned on
    // the mass of particles, which is then shared out by mass
    label highestLowestOrder = 0;

    forAll(scalarIndexes_, si)
    {
        const label dimi = scalarIndexes_[si];
        label lowest = labelMax;

        forAll(momentOrders, mi)
        {
            const labelList& order = momentOrders[mi];

            if (order[dimi] != 1)
            {
                continue;
            }

            bool firstOrder = true;

            forAll(order, dimj)
            {
                if (dimj != dimi && dimj != primaryIndex_ && order[dimj] != 0)
                {
                    firstOrder = false;
                }
            }

            if (firstOrder)
            {
                lowest = min(lowest, order[primaryIndex_]);
            }
        }

        if (lowest == labelMax)
        {
            FatalErrorInFunction
                << "The moment set carries no first-order moment of the "
                << "scalar of dimension " << dimi << nl
                << "    times a power of the primary coordinate alone."
                << abort(FatalError);
        }

        scalarLowestOrders_.append(lowest);
        highestLowestOrder = max(highestLowestOrder, lowest);
    }

    // Every node carries a conditional mean, found from as many moments
    // <x^k phi> as there are nodes. The moments of a scalar that is linear
    // in the primary coordinate, which is what an inert scalar and the
    // mixing of two streams give, involve the moments of the primary
    // coordinate up to the order of the number of nodes plus the lowest
    // order the scalar is carried from. Beyond the ones that are
    // transported they are what the closure of the primary inversion
    // says, not what the distribution has, and the conditional solve
    // amplifies the difference.
    const label nExact =
        max(nPrimaryMoments_ - 1 - highestLowestOrder, label(1));

    if (nodeIndexes.size() > nExact)
    {
        WarningInFunction
            << "The primary coordinate has " << nodeIndexes.size()
            << " nodes and " << nPrimaryMoments_ << " moments." << nl
            << "    The conditional means of a scalar linear in the primary "
            << "coordinate are exact" << nl
            << "    with up to " << nExact << " nodes: with N regular "
            << "nodes, up to N - 1 additional ones," << nl
            << "    one fewer for every order of the primary coordinate "
            << "the moments of" << nl
            << "    a scalar begin after the zeroth." << nl
            << "    Beyond that they depend on moments of the primary "
            << "coordinate that are" << nl
            << "    not transported, which the closure of the quadrature "
            << "supplies." << nl
            << endl;
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::multivariateMomentInversions::conditionalMeans::~conditionalMeans()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::label
Foam::multivariateMomentInversions::conditionalMeans::calcPrimaryIndex
(
    const label nDistributionDims,
    const labelList& velocityIndexes
)
{
    boolList isVelocity(nDistributionDims, false);

    forAll(velocityIndexes, vi)
    {
        const label dimi = velocityIndexes[vi];

        // The callers pass {-1} for a distribution with no velocity
        if (dimi < 0)
        {
            continue;
        }

        if (dimi >= nDistributionDims)
        {
            FatalErrorInFunction
                << "The velocity index " << dimi << " is not a dimension of "
                << "the distribution." << nl
                << "    Number of dimensions: " << nDistributionDims << nl
                << exit(FatalError);
        }

        isVelocity[dimi] = true;
    }

    forAll(isVelocity, dimi)
    {
        if (!isVelocity[dimi])
        {
            return dimi;
        }
    }

    FatalErrorInFunction
        << "Every dimension of the distribution is a velocity, so there is "
        << "no coordinate to condition the others on." << nl
        << "    Velocity indexes: " << velocityIndexes << nl
        << exit(FatalError);

    return -1;
}


Foam::label
Foam::multivariateMomentInversions::conditionalMeans::calcNPrimaryMoments
(
    const labelListList& momentOrders,
    const label primaryIndex
)
{
    // Only the pure moments count: with more nodes than half of them, as
    // a generalized quadrature has, the conditional moments reach higher
    // powers of the primary coordinate than the pure ones do
    label maxOrder = 0;

    forAll(momentOrders, mi)
    {
        const labelList& order = momentOrders[mi];

        bool pure = true;

        forAll(order, dimi)
        {
            pure = pure && (dimi == primaryIndex || order[dimi] == 0);
        }

        if (pure)
        {
            maxOrder = max(maxOrder, order[primaryIndex]);
        }
    }

    return maxOrder + 1;
}


void
Foam::multivariateMomentInversions::conditionalMeans::momentOrdersAndNodes
(
    const label nPrimaryMoments,
    const label nNodes,
    const label nScalars,
    const label nVelocityDimensions,
    const label lowestScalarOrder,
    labelListList& momentOrders,
    labelListList& nodeIndexes
)
{
    const label nDims = 1 + nScalars + nVelocityDimensions;

    momentOrders.clear();
    nodeIndexes.clear();

    for (label k = 0; k < nPrimaryMoments; k++)
    {
        labelList order(nDims, Zero);
        order[0] = k;
        momentOrders.append(order);
    }

    // The scalars from the lowest order given, the velocities from zero
    for (label dimi = 1; dimi < nDims; dimi++)
    {
        const label k0 = dimi <= nScalars ? lowestScalarOrder : 0;

        for (label k = k0; k < k0 + nNodes; k++)
        {
            labelList order(nDims, Zero);
            order[0] = k;
            order[dimi] = 1;
            momentOrders.append(order);
        }
    }

    for (label nodei = 0; nodei < nNodes; nodei++)
    {
        labelList index(nDims, Zero);
        index[0] = nodei;
        nodeIndexes.append(index);
    }
}


bool Foam::multivariateMomentInversions::conditionalMeans::invert
(
    const multivariateMomentSet& moments
)
{
    reset();
    nClipped_ = 0;
    primaryBeyondMomentSpace_ = false;
    primaryMomentSpaceExcess_ = 0;

    const List<supportType>& supports = moments.supports();

    univariateMomentSet primaryMoments
    (
        nPrimaryMoments_,
        supports[primaryIndex_],
        primaryInverter_().smallM0(),
        primaryInverter_().smallZeta(),
        Zero,
        nAdditionalQuadraturePoints_
    );

    forAll(primaryMoments, mi)
    {
        labelList primaryOrder(nDistributionDims_, 0);
        primaryOrder[primaryIndex_] = mi;

        primaryMoments[mi] = moments(primaryOrder);
    }

    const scalar m0 = primaryMoments[0];

    // An empty cell has no nodes, which reset has left it with
    if (mag(m0) < primaryInverter_().smallM0())
    {
        return true;
    }

    if (!primaryMoments.isRealizable(false))
    {
        return false;
    }

    primaryInverter_->invert(primaryMoments);

    // Moments of the primary coordinate that no distribution has are
    // inverted as far as they go, and reported through this object
    primaryBeyondMomentSpace_ = primaryInverter_->boundaryBeyond();
    primaryMomentSpaceExcess_ = primaryInverter_->boundaryExcess();

    const scalarList& primaryWeights(primaryInverter_->weights());
    const scalarList& primaryAbscissae(primaryInverter_->abscissae());

    // A node the lists do not hold would be written past them
    if (primaryWeights.size() > weights_.size())
    {
        FatalErrorInFunction
            << "The inversion of the primary coordinate returned "
            << primaryWeights.size() << " nodes, more than the "
            << weights_.size() << " the quadrature holds" << nl
            << "    Moment set: " << primaryMoments
            << abort(FatalError);
    }

    forAll(primaryWeights, nodei)
    {
        weights_[nodei] = primaryWeights[nodei];
        abscissae_[nodei][0] = primaryAbscissae[nodei];
    }

    const label nNodes = primaryWeights.size();

    if (nNodes == 0)
    {
        return true;
    }

    scalarSquareMatrix invVR(nNodes, Zero);

    // The conditional solve all the quadratures share. Every node that
    // carries anything stays in the system, so that the moments are shared
    // out exactly, and a node that carries less than smallM0 is solved for
    // but not read back: its row is zero. Only a node that carries nothing
    // is left out.
    labelList solvedNodes;
    scalarSquareMatrix invVRSolved;

    if
    (
        !Vandermonde::conditionalInverse
        (
            primaryAbscissae,
            primaryWeights,
            0,
            smallM0(),
            solvedNodes,
            invVRSolved
        )
    )
    {
        return false;
    }

    forAll(solvedNodes, i)
    {
        forAll(solvedNodes, k)
        {
            invVR(solvedNodes[i], k) = invVRSolved(i, k);
        }
    }

    // x^k at a node, for the small k of the lowest orders
    auto powerOf = [](const scalar x, const label k)
    {
        scalar xk = 1;

        for (label i = 0; i < k; i++)
        {
            xk *= x;
        }

        return xk;
    };

    // The conditional means of the coordinate of dimension dimi at every
    // node, from the moments <x^k phi>, k0 <= k < k0 + nNodes: the rows of
    // those moments are the Vandermonde system on the weights w x^k0, so
    // the solve on the weights alone gives x^k0 phi at every node, and is
    // divided by x^k0 there. A node at x = 0 carries none of a moment
    // that begins above order zero, and is given nothing
    auto conditionalMeansOf = [&](const label dimi, const label k0)
    {
        labelList order(nDistributionDims_, 0);
        order[dimi] = 1;

        scalarRectangularMatrix M(nNodes, 1, 0);

        for (label nodei = 0; nodei < nNodes; nodei++)
        {
            order[primaryIndex_] = k0 + nodei;
            M(nodei, 0) = moments(order);
        }

        scalarRectangularMatrix phi(invVR*M);

        if (k0 > 0)
        {
            for (label nodei = 0; nodei < nNodes; nodei++)
            {
                const scalar xk = powerOf(primaryAbscissae[nodei], k0);

                phi(nodei, 0) = xk > 0 ? phi(nodei, 0)/xk : 0;
            }
        }

        return phi;
    };

    // The share of the cell every node carries a conditioned coordinate
    // with: its weight for a velocity, w x^k0 for a scalar whose moments
    // begin at order k0
    auto sharesOf = [&](const label k0)
    {
        scalarList shares(nNodes, Zero);

        forAll(primaryWeights, nodei)
        {
            shares[nodei] =
                primaryWeights[nodei]*powerOf(primaryAbscissae[nodei], k0);
        }

        return shares;
    };

    // The lowest moment of a conditioned scalar, <x^k0 phi>, the one the
    // transport conserves, kept by the nodes: what the nodes not read from
    // the solve (negligible, or clipped to the support) leave of it goes to
    // the others in proportion to their shares, within their supports,
    // where it exceeds smallVelocityWeight of the moment; below, it is the
    // round-off of the solve over the weight of a node, and is left. A
    // negligible node can carry the whole of a moment the others have none
    // of, as the first bubbles of a gas entering a cell of another.
    auto conserveLowestMoment = [&]
    (
        const scalarList& shares,
        const scalar target,
        boolList& fixed,
        const supportType support,
        std::function<scalar&(const label)> valueOf
    )
    {
        for (label iter = 0; iter < nNodes; iter++)
        {
            scalar rebuilt = 0;
            scalar freeShare = 0;

            forAll(shares, nodei)
            {
                rebuilt += shares[nodei]*valueOf(nodei);

                if (!fixed[nodei])
                {
                    freeShare += shares[nodei];
                }
            }

            const scalar deficit = target - rebuilt;

            if (mag(deficit) <= smallVelocityWeight_*mag(target))
            {
                return;
            }

            // No node left to take the deficit, every one set by a rule (the
            // solve put nodes outside the support on opposite sides): the
            // moment is still one of a distribution within the support, and
            // every node takes the mean of the cell, which reproduces it
            if (freeShare <= 0)
            {
                scalar totalShare = 0;

                forAll(shares, nodei)
                {
                    totalShare += shares[nodei];
                }

                if (totalShare > 0)
                {
                    forAll(shares, nodei)
                    {
                        valueOf(nodei) = target/totalShare;
                    }
                }

                return;
            }

            const scalar dphi = deficit/freeShare;

            bool clipped = false;

            forAll(shares, nodei)
            {
                if (fixed[nodei])
                {
                    continue;
                }

                scalar& value = valueOf(nodei);
                value += dphi;

                if (support != supportType::R && value < 0)
                {
                    value = 0;
                    fixed[nodei] = true;
                    clipped = true;
                }
                else if (support == supportType::ZeroOne && value > 1)
                {
                    value = 1;
                    fixed[nodei] = true;
                    clipped = true;
                }
            }

            if (!clipped)
            {
                return;
            }
        }
    };

    // The velocities. vi counts the velocity components, which is how they
    // are stored in velocityAbscissae_, while velocityIndexes_[vi] is the
    // dimension of the distribution that component belongs to, which is
    // how the moment orders are written.
    // The velocity of a node is solved from the moments <x^k u>,
    // 0 <= k < nNodes, each of which it carries a share w x^k/m_k of. A
    // node that carries nothing, or whose share is negligible in every one
    // of them, would take the inconsistency of the moments over its shares
    // and is given the mean velocity of the cell. What it leaves of each of
    // those moments, bounded by its share of it, is not given to the
    // others: it is the inconsistency of the moments, which would force the
    // resolved nodes at every inversion
    boolList negligible(nNodes, true);

    for (label k = 0; k < nNodes; k++)
    {
        // m_k of the nodes, which is the moment where it is transported
        const scalarList shares(sharesOf(k));
        const scalar mk = sum(shares);

        forAll(primaryWeights, nodei)
        {
            if
            (
                primaryWeights[nodei] > smallM0()
             && shares[nodei] > smallVelocityWeight_*mk
            )
            {
                negligible[nodei] = false;
            }
        }
    }

    for (label vi = 0; vi < nVelocityDimensions_; vi++)
    {
        const scalarRectangularMatrix nu
        (
            conditionalMeansOf(velocityIndexes_[vi], 0)
        );

        labelList meanOrder(nDistributionDims_, 0);
        meanOrder[velocityIndexes_[vi]] = 1;

        const scalar meanVelocity = moments(meanOrder)/m0;

        forAll(primaryWeights, nodei)
        {
            velocityAbscissae_[nodei][vi] =
                negligible[nodei] ? meanVelocity : nu(nodei, 0);
        }

    }

    // The scalars, each kept within its support. A scalar on the reals has
    // no bound to keep the round-off the solve gives a negligible node
    // within, as a velocity has none, and is treated as one: such a node,
    // and one that carries nothing, has the mean of the cell, taken on the
    // weight of the lowest moment of the scalar, <x^k0 phi>/m_k0, the
    // share of the node measured on the same weight. A scalar on a bounded
    // support keeps what it is given, within its bounds, and a node that
    // carries nothing has the mean. What the nodes so set leave of the
    // lowest moment goes to the others.
    forAll(scalarIndexes_, si)
    {
        const label dimi = scalarIndexes_[si];
        const label k0 = scalarLowestOrders_[si];
        const supportType support = supports[dimi];

        const scalarRectangularMatrix phi(conditionalMeansOf(dimi, k0));

        labelList meanOrder(nDistributionDims_, 0);
        meanOrder[primaryIndex_] = k0;

        const scalar mk0 = moments(meanOrder);

        meanOrder[dimi] = 1;

        const scalar meanValue = mk0 > 0 ? moments(meanOrder)/mk0 : 0;

        const scalarList shares(sharesOf(k0));

        boolList fixed(nNodes, false);

        forAll(primaryWeights, nodei)
        {
            if (support == supportType::R)
            {
                if
                (
                    primaryWeights[nodei] <= smallM0()
                 || shares[nodei] <= smallVelocityWeight_*mk0
                )
                {
                    abscissae_[nodei][scalarComponents_[si]] = meanValue;
                    fixed[nodei] = true;
                    continue;
                }
            }
            else if (primaryWeights[nodei] <= smallM0())
            {
                // A node that carries nothing is not read back, and has
                // the mean of the cell, within the support
                abscissae_[nodei][scalarComponents_[si]] = meanValue;
                fixed[nodei] = true;
                continue;
            }

            scalar value = phi(nodei, 0);

            if (!clipToSupports_)
            {
                // The model the quadrature belongs to repairs the nodes
            }
            else if (support != supportType::R && value < 0)
            {
                value = 0;
                fixed[nodei] = true;
                nClipped_++;
            }
            else if (support == supportType::ZeroOne && value > 1)
            {
                value = 1;
                fixed[nodei] = true;
                nClipped_++;
            }

            abscissae_[nodei][scalarComponents_[si]] = value;
        }

        if (clipToSupports_ || support == supportType::R)
        {
            conserveLowestMoment
            (
                shares,
                moments(meanOrder),
                fixed,
                support,
                [&](const label nodei) -> scalar&
                {
                    return abscissae_[nodei][scalarComponents_[si]];
                }
            );
        }
    }

    return true;
}


Foam::scalar
Foam::multivariateMomentInversions::conditionalMeans::smallM0() const
{
    return primaryInverter_().smallM0();
}


Foam::scalar
Foam::multivariateMomentInversions::conditionalMeans::smallZeta() const
{
    return primaryInverter_().smallZeta();
}

// ************************************************************************* //
