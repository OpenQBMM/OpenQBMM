/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 OpenQBMM contributors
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
    Test-ConditionalGQMOMMomentInversion

Description
    Checks the conditional GQMOM multivariate moment inversion:

    1. Primary coordinate scaling on RPlus at physical length scale (~1e-4 m)
       with conditional Gauss inversion on ZeroOne.
    2. Conditional GQMOM inversion with added quadrature nodes in the
       secondary ZeroOne coordinate (reproducing all transported moments with
       all conditional abscissae in [0, 1]).
    3. Degenerate zero-variance conditional distribution falling back cleanly
       to a single active node at the conditional mean.
    4. Conditional mean clipping and nClipped() reporting.
    5. Unrealizable primary moment set returning false.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "supportType.H"
#include "conditionalGQMOMMomentInversion.H"
#include "multivariateMomentTest.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{

mappedList<scalar> reconstructMoments
(
    const multivariateMomentInversion& inverter,
    const labelListList& momentOrders,
    const labelListList& nodeIndexes
)
{
    const mappedScalarList& weights = inverter.weights();
    const mappedList<scalarList>& abscissae = inverter.abscissae();

    mappedList<scalar> reconstructed(momentOrders.size(), momentOrders, Zero);

    forAll(momentOrders, mi)
    {
        const labelList& order = momentOrders[mi];
        scalar m = 0.0;

        forAll(nodeIndexes, nodei)
        {
            const labelList& nodeIndex = nodeIndexes[nodei];
            m += weights(nodeIndex)
                *pow(abscissae(nodeIndex)[0], order[0])
                *pow(abscissae(nodeIndex)[1], order[1]);
        }

        reconstructed(order) = m;
    }

    return reconstructed;
}


void testScaledPrimaryAndConditionalGauss()
{
    Info<< "Checking scaled primary RPlus + conditional ZeroOne Gauss" << endl;

    // Two primary nodes at crystal length scale ~1e-4 m
    const scalarList w0({1.0e9, 5.0e8});
    const scalarList L0({1.0e-4, 2.5e-4});

    // Conditional distributions on [0, 1] for each primary node
    const List<scalarList> p1({{0.65, 0.35}, {0.3, 0.7}});
    const List<scalarList> x1({{0.15, 0.55}, {0.25, 0.8}});

    const labelListList momentOrders
    ({
        {0, 0}, {1, 0}, {2, 0}, {3, 0},
        {0, 1}, {1, 1},
        {0, 2}, {1, 2},
        {0, 3}, {1, 3}
    });

    const labelListList nodeIndexes({{0, 0}, {0, 1}, {1, 0}, {1, 1}});
    const labelList velocityIndexes({-1});

    multivariateMomentSet moments
    (
        momentOrders.size(),
        momentOrders,
        List<supportType>({supportType::RPlus, supportType::ZeroOne}),
        SMALL,
        SMALL
    );

    forAll(momentOrders, mi)
    {
        const labelList& order = momentOrders[mi];
        scalar m = 0.0;

        forAll(w0, i)
        {
            scalar cond = 0.0;

            forAll(p1[i], j)
            {
                cond += p1[i][j]*pow(x1[i][j], order[1]);
            }

            m += w0[i]*pow(L0[i], order[0])*cond;
        }

        moments(order) = m;
    }

    dictionary dict
    (
        IStringStream
        (
            "supports (RPlus ZeroOne);"
            "basicQuadrature0 { univariateMomentInversion Gauss; }"
            "basicQuadrature1 { univariateMomentInversion Gauss; }"
        )()
    );

    multivariateMomentInversions::conditionalGQMOM inverter
    (
        dict, momentOrders, nodeIndexes, velocityIndexes
    );

    if (!inverter.invert(moments))
    {
        FatalErrorInFunction
            << "conditionalGQMOM inversion failed for scaled RPlus + ZeroOne."
            << exit(FatalError);
    }

    const mappedList<scalar> reconstructed
    (
        reconstructMoments(inverter, momentOrders, nodeIndexes)
    );

    checkMomentConservation
    (
        reconstructed,
        moments,
        momentOrders,
        1e-10,
        "conditionalGQMOM scaled RPlus + ZeroOne Gauss"
    );
}


void testConditionalBetaGQMOM()
{
    Info<< "Checking conditional Beta-GQMOM with added secondary nodes" << endl;

    const scalarList w0({0.6, 0.4});
    const scalarList L0({1.2e-4, 3.0e-4});

    // Exact Beta(alpha, beta) moments on [0, 1]: m_k = prod_{r=0}^{k-1} (a+r)/(a+b+r)
    const scalarList alpha({2.0, 4.0});
    const scalarList beta({5.0, 2.0});

    const labelListList momentOrders
    ({
        {0, 0}, {1, 0}, {2, 0}, {3, 0},
        {0, 1}, {1, 1},
        {0, 2}, {1, 2},
        {0, 3}, {1, 3}
    });

    // 2 primary nodes x 3 secondary GQMOM nodes (1 additional node per branch)
    const labelListList nodeIndexes
    ({
        {0, 0}, {0, 1}, {0, 2},
        {1, 0}, {1, 1}, {1, 2}
    });

    const labelList velocityIndexes({-1});

    multivariateMomentSet moments
    (
        momentOrders.size(),
        momentOrders,
        List<supportType>({supportType::RPlus, supportType::ZeroOne}),
        SMALL,
        SMALL
    );

    forAll(momentOrders, mi)
    {
        const labelList& order = momentOrders[mi];
        scalar m = 0.0;

        forAll(w0, i)
        {
            scalar betaMoment = 1.0;

            for (label r = 0; r < order[1]; r++)
            {
                betaMoment *= (alpha[i] + r)/(alpha[i] + beta[i] + r);
            }

            m += w0[i]*pow(L0[i], order[0])*betaMoment;
        }

        moments(order) = m;
    }

    dictionary dict
    (
        IStringStream
        (
            "supports (RPlus ZeroOne);"
            "basicQuadrature0 { univariateMomentInversion Gauss; }"
            "basicQuadrature1"
            "{"
            "    univariateMomentInversion GQMOM;"
            "    nAdditionalQuadraturePoints 1;"
            "}"
        )()
    );

    multivariateMomentInversions::conditionalGQMOM inverter
    (
        dict, momentOrders, nodeIndexes, velocityIndexes
    );

    if (!inverter.invert(moments))
    {
        FatalErrorInFunction
            << "conditionalGQMOM Beta-GQMOM inversion failed."
            << exit(FatalError);
    }

    const mappedScalarList& weights = inverter.weights();
    const mappedList<scalarList>& abscissae = inverter.abscissae();

    label nPositiveNodes = 0;

    forAll(nodeIndexes, nodei)
    {
        const labelList& idx = nodeIndexes[nodei];
        const scalar w = weights(idx);
        const scalar L = abscissae(idx)[0];
        const scalar x = abscissae(idx)[1];

        if (w < -SMALL)
        {
            FatalErrorInFunction
                << "Negative quadrature weight " << w << " at node " << idx
                << exit(FatalError);
        }

        if (w > SMALL)
        {
            nPositiveNodes++;

            if (L <= 0 || x < -SMALL || x > 1.0 + SMALL)
            {
                FatalErrorInFunction
                    << "Node " << idx << " outside (RPlus, ZeroOne): L=" << L
                    << ", x=" << x << exit(FatalError);
            }
        }
    }

    if (nPositiveNodes != 6)
    {
        FatalErrorInFunction
            << "Expected 6 active GQMOM nodes (2 x 3), got " << nPositiveNodes
            << exit(FatalError);
    }

    const mappedList<scalar> reconstructed
    (
        reconstructMoments(inverter, momentOrders, nodeIndexes)
    );

    checkMomentConservation
    (
        reconstructed,
        moments,
        momentOrders,
        1e-10,
        "conditionalGQMOM Beta-GQMOM"
    );
}


void testZeroVarianceFallbackAndClipping()
{
    Info<< "Checking zero-variance single-node fallback and support clipping"
        << endl;

    const scalarList w0({0.4, 0.6});
    const scalarList L0({1.0e-4, 2.0e-4});
    const scalarList xMean({0.25, 0.75});

    const labelListList momentOrders
    ({
        {0, 0}, {1, 0}, {2, 0}, {3, 0},
        {0, 1}, {1, 1},
        {0, 2}, {1, 2},
        {0, 3}, {1, 3}
    });

    const labelListList nodeIndexes
    ({
        {0, 0}, {0, 1}, {0, 2},
        {1, 0}, {1, 1}, {1, 2}
    });

    const labelList velocityIndexes({-1});

    multivariateMomentSet moments
    (
        momentOrders.size(),
        momentOrders,
        List<supportType>({supportType::RPlus, supportType::ZeroOne}),
        SMALL,
        SMALL
    );

    forAll(momentOrders, mi)
    {
        const labelList& order = momentOrders[mi];
        scalar m = 0.0;

        forAll(w0, i)
        {
            m += w0[i]*pow(L0[i], order[0])*pow(xMean[i], order[1]);
        }

        moments(order) = m;
    }

    dictionary dict
    (
        IStringStream
        (
            "supports (RPlus ZeroOne);"
            "basicQuadrature0 { univariateMomentInversion Gauss; }"
            "basicQuadrature1"
            "{"
            "    univariateMomentInversion GQMOM;"
            "    nAdditionalQuadraturePoints 1;"
            "}"
        )()
    );

    multivariateMomentInversions::conditionalGQMOM inverter
    (
        dict, momentOrders, nodeIndexes, velocityIndexes
    );

    if (!inverter.invert(moments))
    {
        FatalErrorInFunction
            << "conditionalGQMOM failed on zero-variance conditional state."
            << exit(FatalError);
    }

    const mappedList<scalar> reconstructed
    (
        reconstructMoments(inverter, momentOrders, nodeIndexes)
    );

    checkMomentConservation
    (
        reconstructed,
        moments,
        momentOrders,
        1e-10,
        "conditionalGQMOM zero-variance fallback"
    );

    multivariateMomentSet perturbed(moments);
    perturbed({0, 2}) -= 1e-12;
    if (!inverter.invert(perturbed) || inverter.beyondMomentSpace())
    {
        FatalErrorInFunction
            << "Round-off in conditional variance was reported as invalid."
            << exit(FatalError);
    }

    perturbed({0, 2}) -= 0.01;
    if
    (
        !inverter.invert(perturbed)
     || !inverter.beyondMomentSpace()
     || inverter.momentSpaceExcess() <= 0
     || !inverter.invert(moments)
     || inverter.beyondMomentSpace()
    )
    {
        FatalErrorInFunction
            << "Incorrect negative variance diagnostic or stale state."
            << exit(FatalError);
    }

    // Perturb conditional mean above 1 to verify clipping & nClipped()
    moments({0, 1}) = w0[0]*0.25 + w0[1]*1.05;
    moments({1, 1}) = w0[0]*L0[0]*0.25 + w0[1]*L0[1]*1.05;

    if (!inverter.invert(moments))
    {
        FatalErrorInFunction
            << "conditionalGQMOM failed when clipping out-of-support mean."
            << exit(FatalError);
    }

    if (inverter.nClipped() != 1)
    {
        FatalErrorInFunction
            << "Expected nClipped() == 1, got " << inverter.nClipped()
            << exit(FatalError);
    }

    // Boundary-mean conditional states (e.g. pure nuclei at x = 0 alongside
    // impure seeds) must not trigger false beyondMomentSpace() warnings due to
    // Vandermonde round-off when mean*(1 - mean) vanishes.
    {
        const scalarList bw({1.0e5, 1.0e9});
        const scalarList bL({5.0e-6, 1.5e-4});
        const scalarList bx({0.0, 0.2857142857142857});

        multivariateMomentSet boundaryMoments(moments);

        forAll(momentOrders, mi)
        {
            const labelList& order = momentOrders[mi];
            scalar m = 0.0;

            forAll(bw, i)
            {
                m += bw[i]*pow(bL[i], order[0])*pow(bx[i], order[1]);
            }

            boundaryMoments(order) = m;
        }

        if (!inverter.invert(boundaryMoments) || inverter.beyondMomentSpace())
        {
            FatalErrorInFunction
                << "Boundary-mean conditional state (x = 0) triggered "
                << "failure or false beyondMomentSpace() diagnostic "
                << "(excess = " << inverter.momentSpaceExcess() << ")."
                << exit(FatalError);
        }

        const mappedList<scalar> boundaryReconstructed
        (
            reconstructMoments(inverter, momentOrders, nodeIndexes)
        );

        checkMomentConservation
        (
            boundaryReconstructed,
            boundaryMoments,
            momentOrders,
            1e-10,
            "conditionalGQMOM boundary-mean (x = 0)"
        );
    }

    // Unrealizable primary moments (negative first moment on RPlus) must
    // return false
    multivariateMomentSet badMoments(moments);
    badMoments({1, 0}) = -1.0;

    if (inverter.invert(badMoments))
    {
        FatalErrorInFunction
            << "conditionalGQMOM inverted an unrealizable primary moment set."
            << exit(FatalError);
    }
}

} // End anonymous namespace


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    testScaledPrimaryAndConditionalGauss();
    testConditionalBetaGQMOM();
    testZeroVarianceFallbackAndClipping();

    Info<< "\nEnd\n" << endl;

    return 0;
}


// ************************************************************************* //
