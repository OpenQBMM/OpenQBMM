/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Alberto Passalacqua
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

Application
    Test-CHyQMOMDegenerate

Description
    Test the three-dimensional CHyQMOM and CHyQMOM+ inversions on velocity
    distributions with a degenerate direction.

    A direction is degenerate where its variance, the difference
    \f$c = \langle u^2 \rangle - \langle u \rangle^2\f$, is within the
    round-off of that difference, \f$c \le\f$ varianceTolerance
    \f$\langle u^2 \rangle\f$: the inversion sets its variance to zero.
    invert3D takes a different branch for each combination of directions of
    zero variance, and each branch builds the velocity abscissae of the
    degenerate directions on its own. A direction with no variance still
    has a mean, and the quadrature has to carry it: the moment of first
    order in that direction is not zero.

    The distributions are built from a quadrature of three nodes per active
    direction and a single node per degenerate one, so that the moments of
    the method are those of a distribution it can represent: every one of
    them must come back, to 1e-10 of the largest moment, and every node of
    a degenerate direction has to be at its mean. A degenerate direction is
    given a mean far from zero, which tells a branch that carries the mean
    from one that leaves the abscissa at the value reset() wrote; its
    variance is the round-off of the difference, of either sign, or a
    round-off of a few eps of its second moment added to its moments. The
    test checks that each set is degenerate in the directions it is built
    for, at the default varianceTolerance. Every branch is checked, and the
    two-dimensional inversion with a degenerate first direction.

\*---------------------------------------------------------------------------*/

#include <limits>

#include "dictionary.H"
#include "IOstreams.H"
#include "mappedLists.H"
#include "supportType.H"
#include "multivariateMomentSet.H"
#include "CHyQMOMMomentInversion.H"
#include "CHyQMOMPlusMomentInversion.H"
#include "multivariateMomentTest.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- A quadrature of the velocity distribution, as the tensor product of the
//  three directions. A direction of a single node is degenerate: it carries
//  a mean and no variance.
class velocityQuadrature
{
public:

    //- Weights of each direction, which sum to one
    scalarListList w;

    //- Abscissae of each direction
    scalarListList x;

    //- Shear of the second and third direction onto the first, and of the
    //  third onto the second, which correlates the directions without
    //  changing the variance of any of them
    scalar shearVU;
    scalar shearWU;
    scalar shearWV;

    //- Number density
    scalar m0;

    //- Relative change of the pure moments of orders two to four of each
    //  direction: a variance of noise[d] <u_d^2> added to direction d
    vector noise;

    //- Construct from the weights and abscissae of each direction, the
    //  shears and the number density
    velocityQuadrature
    (
        const scalarListList& weights,
        const scalarListList& abscissae,
        const scalar shearVUIn = 0,
        const scalar shearWUIn = 0,
        const scalar shearWVIn = 0,
        const scalar m0In = 1.5
    )
    :
        w(weights),
        x(abscissae),
        shearVU(shearVUIn),
        shearWU(shearWUIn),
        shearWV(shearWVIn),
        m0(m0In),
        noise(Zero)
    {}

    //- Velocity of the node (i, j, k)
    vector velocity(const label i, const label j, const label k) const
    {
        const scalar u = x[0][i];
        const scalar v = x[1][j] + shearVU*u;
        const scalar wc = x[2][k] + shearWU*u + shearWV*v;

        return vector(u, v, wc);
    }

    //- Moment of the given order
    scalar moment(const labelList& momentOrder) const
    {
        scalar m = 0.0;

        forAll(x[0], i)
        {
            forAll(x[1], j)
            {
                forAll(x[2], k)
                {
                    const vector U(velocity(i, j, k));

                    m += m0*w[0][i]*w[1][j]*w[2][k]
                        *pow(U.x(), momentOrder[0])
                        *pow(U.y(), momentOrder[1])
                        *pow(U.z(), momentOrder[2]);
                }
            }
        }

        for (label d = 0; d < 3; d++)
        {
            if
            (
                momentOrder[d] >= 2
             && momentOrder[d] == momentOrder[0] + momentOrder[1]
                + momentOrder[2]
            )
            {
                m *= 1 + noise[d];
            }
        }

        return m;
    }

    //- Whether every node has the same velocity in direction d
    bool degenerate(const label d) const
    {
        forAll(x[0], i)
        {
            forAll(x[1], j)
            {
                forAll(x[2], k)
                {
                    if (velocity(i, j, k)[d] != velocity(0, 0, 0)[d])
                    {
                        return false;
                    }
                }
            }
        }

        return true;
    }
};


//- Invert the moments of the quadrature and assert that every moment of the
//  method comes back
template<class inversionType>
void testInversion
(
    const word& what,
    const velocityQuadrature& source,
    const scalar tolerance,
    const labelListList& knownFailures = labelListList()
)
{
    const labelListList momentOrders(inversionType::getMomentOrders(3));
    const labelListList nodeIndexes(inversionType::getNodeIndexes(3));

    multivariateMomentSet moments
    (
        momentOrders.size(),
        momentOrders,
        List<supportType>(3, supportType::R),
        SMALL,
        SMALL
    );

    forAll(momentOrders, mi)
    {
        moments(momentOrders[mi]) = source.moment(momentOrders[mi]);
    }

    // The set takes the branch it is built for: a direction of a single
    // velocity has a variance within the round-off of the difference that
    // gives it, at the default varianceTolerance, as the inversion forms
    // and tests it, and an active one has not
    const scalar varianceTolerance = 1e-12;
    const scalar m000 = source.moment({0, 0, 0});

    vector mean(Zero);

    for (label d = 0; d < 3; d++)
    {
        labelList first(3, Zero);
        labelList second(3, Zero);
        first[d] = 1;
        second[d] = 2;

        mean[d] = source.moment(first)/m000;

        const scalar s2 = source.moment(second)/m000;
        const scalar c2 = s2 - sqr(mean[d]);

        if ((c2 <= varianceTolerance*s2) != source.degenerate(d))
        {
            FatalErrorInFunction
                << "The moment set of " << what << " does not take the"
                << " branch it is built for." << nl
                << "    Direction: " << d << nl
                << "    Variance: " << c2 << nl
                << "    Second moment: " << s2 << nl
                << exit(FatalError);
        }
    }

    dictionary dict;

    inversionType inverter(dict, momentOrders, nodeIndexes, {0, 1, 2});

    if (!inverter.invert(moments))
    {
        FatalErrorInFunction
            << "The inversion of " << what << " failed." << nl
            << exit(FatalError);
    }

    // Every node of a degenerate direction is at its mean, to 1e-12 of it.
    // A variance of round-off taken for a spread puts nodes at sqrt(eps),
    // 1.5e-8, of the mean.
    for (label d = 0; d < 3; d++)
    {
        if (!source.degenerate(d))
        {
            continue;
        }

        scalar distance = 0;

        forAll(nodeIndexes, nodei)
        {
            const labelList& nodeIndex = nodeIndexes[nodei];

            if (inverter.weights()(nodeIndex) > 0)
            {
                const scalar u = inverter.velocityAbscissae()(nodeIndex)[d];

                distance = max(distance, mag(u - mean[d]));
            }
        }

        Info<< "  direction " << d << " degenerate: largest distance of a"
            << " node from the mean = " << distance << endl;

        if (!(distance <= 1e-12*mag(mean[d])))
        {
            FatalErrorInFunction
                << "The nodes of " << what << " are not at the mean of"
                << " the degenerate direction " << d << "." << nl
                << "    Mean: " << mean[d] << nl
                << "    Largest distance of a node: " << distance << nl
                << exit(FatalError);
        }
    }

    // Rebuild the moments from the quadrature the inversion returned
    multivariateMomentSet reconstructed
    (
        momentOrders.size(),
        momentOrders,
        List<supportType>(3, supportType::R),
        SMALL,
        SMALL
    );

    const mappedScalarList& weights = inverter.weights();
    const mappedVectorList& abscissae = inverter.velocityAbscissae();

    forAll(momentOrders, mi)
    {
        const labelList& momentOrder = momentOrders[mi];

        scalar m = 0.0;

        forAll(nodeIndexes, nodei)
        {
            const labelList& nodeIndex = nodeIndexes[nodei];

            scalar cmpt = weights(nodeIndex);

            for (label dimi = 0; dimi < 3; dimi++)
            {
                cmpt *= pow(abscissae(nodeIndex)[dimi], momentOrder[dimi]);
            }

            m += cmpt;
        }

        reconstructed(momentOrder) = m;
    }

    checkMomentConservation
    (
        reconstructed,
        moments,
        momentOrders,
        tolerance,
        what,
        knownFailures
    );
}


//- Run a case through both inversions
void testCase
(
    const word& name,
    const velocityQuadrature& source,
    const scalar tolerance,
    const labelListList& plusKnownFailures = labelListList()
)
{
    Info<< "\n\nTesting " << name << endl;

    testInversion<multivariateMomentInversions::CHyQMOM>
    (
        "CHyQMOM, " + name,
        source,
        tolerance
    );

    testInversion<multivariateMomentInversions::CHyQMOMPlus>
    (
        "CHyQMOMPlus, " + name,
        source,
        tolerance,
        plusKnownFailures
    );
}


//- Invert a two-dimensional velocity distribution whose first direction
//  carries no variance.
//
//  invert3D settles every degenerate combination in a branch of its own and
//  never hands invert2D a degenerate first direction, so the branch of
//  invert2D that takes one, which writes wDir1 directly, is reached only by
//  a distribution of two velocity dimensions.
//
//  That branch writes wDir1[1] into a list sized from what the univariate
//  inversion returned, and CHyQMOM reads three nodes from that inversion.
//  This holds because hyperbolicMomentInversion fixes nNodes to three; the
//  base class allows one node for a degenerate set and none for a vanishing
//  one. Every moment must come back, to 1e-10 of the largest moment.
template<class inversionType>
void testTwoDimensionalDegenerate(const word& what)
{
    Info<< "\n\nTesting " << what
        << ", two dimensions with a degenerate first direction" << endl;

    const labelListList momentOrders(inversionType::getMomentOrders(2));
    const labelListList nodeIndexes(inversionType::getNodeIndexes(2));

    multivariateMomentSet moments
    (
        momentOrders.size(),
        momentOrders,
        List<supportType>(2, supportType::R),
        SMALL,
        SMALL
    );

    // A delta at the origin in the first direction, and three nodes of
    // unit variance in the second. Every moment of the first direction is
    // exactly zero, so its central variance is exactly zero rather than the
    // round-off of a difference.
    moments(0, 0) = 1.0;
    moments(1, 0) = 0.0;
    moments(2, 0) = 0.0;
    moments(3, 0) = 0.0;
    moments(4, 0) = 0.0;
    moments(1, 1) = 0.0;
    moments(0, 1) = 0.0;
    moments(0, 2) = 1.0;
    moments(0, 3) = 0.0;
    moments(0, 4) = 3.0;

    dictionary dict;
    inversionType inverter(dict, momentOrders, nodeIndexes, {0, 1});

    inverter.invert(moments);

    const mappedScalarList& weights = inverter.weights();
    const mappedVectorList& abscissae = inverter.velocityAbscissae();

    mappedList<scalar> reconstructed(momentOrders.size(), momentOrders, Zero);

    forAll(momentOrders, mi)
    {
        const labelList& momentOrder = momentOrders[mi];
        scalar m = 0.0;

        forAll(nodeIndexes, nodei)
        {
            const labelList& nodeIndex = nodeIndexes[nodei];
            scalar cmpt = weights(nodeIndex);

            for (label dimi = 0; dimi < 2; dimi++)
            {
                cmpt *= pow(abscissae(nodeIndex)[dimi], momentOrder[dimi]);
            }

            m += cmpt;
        }

        reconstructed(momentOrder) = m;
    }

    checkMomentConservation
    (
        reconstructed,
        moments,
        momentOrders,
        1e-10,
        what + ", two dimensions with a degenerate first direction"
    );
}


int main()
{
    // Three nodes of unit variance and no skewness, so that a direction
    // built from them is realizable up to fourth order
    const scalar root3 = Foam::sqrt(scalar(3));
    const scalarList wActive({1.0/6.0, 2.0/3.0, 1.0/6.0});
    const scalarList xActive({-root3, scalar(0), root3});

    // A degenerate direction is a single node away from the origin, so that
    // an abscissa left at zero is not mistaken for the mean it should carry
    const scalarList wFrozen({1.0});

    const scalar tolerance = 1e-10;

    // Every direction active, which is the branch the other tests cover
    testCase
    (
        "no degenerate direction",
        velocityQuadrature
        (
            {wActive, wActive, wActive},
            {xActive, xActive, xActive},
            0.3, -0.2, 0.4
        ),
        tolerance
    );

    // One degenerate direction at a time
    testCase
    (
        "degenerate z direction",
        velocityQuadrature
        (
            {wActive, wActive, wFrozen},
            {xActive, xActive, {2.5}},
            0.3
        ),
        tolerance
    );

    testCase
    (
        "degenerate x direction",
        velocityQuadrature
        (
            {wFrozen, wActive, wActive},
            {{-1.75}, xActive, xActive},
            0, 0, 0.4
        ),
        tolerance
    );

    testCase
    (
        "degenerate y direction",
        velocityQuadrature
        (
            {wActive, wFrozen, wActive},
            {xActive, {3.25}, xActive},
            0, -0.2
        ),
        tolerance
    );

    // Two degenerate directions
    testCase
    (
        "degenerate x and y directions",
        velocityQuadrature
        (
            {wFrozen, wFrozen, wActive},
            {{-1.75}, {3.25}, xActive}
        ),
        tolerance
    );

    // Two degenerate directions whose single node is at the origin. A node
    // away from zero leaves the central variance of its direction at the
    // round-off of mu*mu - mu*mu, of either sign. Here every moment of the
    // degenerate directions is exactly zero, so is the central variance,
    // and so is the second moment it is compared with: a variance of zero
    // is within the round-off of a difference of zero.
    testCase
    (
        "degenerate x and y directions at the origin",
        velocityQuadrature
        (
            {wFrozen, wFrozen, wActive},
            {{0.0}, {0.0}, xActive}
        ),
        tolerance
    );

    testCase
    (
        "degenerate x and z directions",
        velocityQuadrature
        (
            {wFrozen, wActive, wFrozen},
            {{-1.75}, xActive, {2.5}}
        ),
        tolerance
    );

    // Every direction degenerate, which leaves a single velocity
    testCase
    (
        "every direction degenerate",
        velocityQuadrature
        (
            {wFrozen, wFrozen, wFrozen},
            {{-1.75}, {3.25}, {2.5}}
        ),
        tolerance
    );

    // Degenerate directions with a variance of round-off: a mean far from
    // zero, 1e4 times the spread of the active direction, and a variance of
    // 4 eps of the second moment, of either sign, added to the moments. It
    // is within the round-off of the difference, and the direction is
    // degenerate. Of order 1e-7 m2/s2, the variance is not small in its
    // units: taken for a spread, it would put nodes at sqrt(eps) of the
    // mean. First y and z degenerate, the branch of invert3D that hands
    // invert2D a degenerate second direction; then every direction, where
    // the last one is inverted alone.
    const scalar eps = std::numeric_limits<scalar>::epsilon();

    {
        velocityQuadrature roundOff
        (
            {wActive, wFrozen, wFrozen},
            {xActive, {1.0e4}, {-7.5e3}}
        );

        roundOff.noise = vector(0, 4*eps, -4*eps);

        testCase
        (
            "degenerate y and z directions, variance of round-off",
            roundOff,
            tolerance
        );
    }

    {
        velocityQuadrature roundOff
        (
            {wFrozen, wFrozen, wFrozen},
            {{-1.25e4}, {1.0e4}, {7.5e3}}
        );

        roundOff.noise = vector(-4*eps, 4*eps, 4*eps);

        testCase
        (
            "every direction degenerate, variance of round-off",
            roundOff,
            tolerance
        );
    }

    testTwoDimensionalDegenerate<multivariateMomentInversions::CHyQMOM>
    (
        "CHyQMOM"
    );

    testTwoDimensionalDegenerate<multivariateMomentInversions::CHyQMOMPlus>
    (
        "CHyQMOMPlus"
    );

    Info<< "\n\nEnd\n" << endl;

    return 0;
}


// ************************************************************************* //
