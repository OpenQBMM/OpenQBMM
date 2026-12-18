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


void checkRelativeMomentConservation
(
    const mappedList<scalar>& reconstructed,
    const multivariateMomentSet& expected,
    const labelListList& momentOrders,
    const scalar relTol,
    const word& labelName
)
{
    forAll(momentOrders, mi)
    {
        const labelList& order = momentOrders[mi];
        const scalar expVal = expected(order);
        const scalar recVal = reconstructed(order);
        const scalar relErr =
            mag(recVal - expVal)/max(mag(expVal), scalar(SMALL));

        if (relErr > relTol)
        {
            FatalErrorInFunction
                << labelName << ": moment " << order
                << " relative error " << relErr
                << " exceeds tolerance " << relTol
                << " (expected " << expVal << ", reconstructed " << recVal
                << ")." << exit(FatalError);
        }
    }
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

    checkRelativeMomentConservation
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

    checkRelativeMomentConservation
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

    checkRelativeMomentConservation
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

        checkRelativeMomentConservation
        (
            boundaryReconstructed,
            boundaryMoments,
            momentOrders,
            1e-10,
            "conditionalGQMOM boundary-mean (x = 0)"
        );
    }

    // All-zero vacuum moment set must return true with zero weights
    {
        multivariateMomentSet zeroMoments(moments);

        forAll(zeroMoments, mi)
        {
            zeroMoments[mi] = 0.0;
        }

        if (!inverter.invert(zeroMoments) || inverter.beyondMomentSpace())
        {
            FatalErrorInFunction
                << "All-zero vacuum moment set was rejected."
                << exit(FatalError);
        }

        forAll(nodeIndexes, ni)
        {
            if (inverter.weights()(nodeIndexes[ni]) != 0.0)
            {
                FatalErrorInFunction
                    << "All-zero vacuum moment set produced nonzero weight."
                    << exit(FatalError);
            }
        }

        // Zero mass with nonzero higher mixed moment must still be rejected
        zeroMoments({0, 1}) = 1.0;

        if (inverter.invert(zeroMoments))
        {
            FatalErrorInFunction
                << "Zero mass with nonzero higher moment was accepted."
                << exit(FatalError);
        }
    }

    // ZeroOne conditional moments (1, 0.5, 0.6, 0.7) have positive variance
    // but violate m2 <= m1 and must report beyondMomentSpace() == true
    {
        const labelListList singlePrimOrders
        ({
            {0, 0}, {1, 0},
            {0, 1}, {0, 2}, {0, 3}
        });
        const labelListList singlePrimNodes({{0, 0}, {0, 1}});

        multivariateMomentSet z1Bad
        (
            singlePrimOrders.size(),
            singlePrimOrders,
            List<supportType>({supportType::RPlus, supportType::ZeroOne}),
            SMALL,
            SMALL
        );
        z1Bad({0, 0}) = 1.0;
        z1Bad({1, 0}) = 1.0;
        z1Bad({0, 1}) = 0.5;
        z1Bad({0, 2}) = 0.6;
        z1Bad({0, 3}) = 0.7;

        dictionary z1Dict
        (
            IStringStream
            (
                "supports (RPlus ZeroOne);"
                "basicQuadrature0 { univariateMomentInversion Gauss; }"
                "basicQuadrature1 { univariateMomentInversion Gauss; }"
            )()
        );

        multivariateMomentInversions::conditionalGQMOM z1Inverter
        (
            z1Dict, singlePrimOrders, singlePrimNodes, velocityIndexes
        );

        if (!z1Inverter.invert(z1Bad) || !z1Inverter.beyondMomentSpace())
        {
            FatalErrorInFunction
                << "ZeroOne conditional m2 > m1 failed to flag "
                << "beyondMomentSpace()." << exit(FatalError);
        }
    }

    // Outlier branch at large secondary abscissa must neither collapse a
    // realizable main branch nor mask a genuine negative variance on it
    {
        const labelListList rOrders
        ({
            {0, 0}, {1, 0}, {2, 0}, {3, 0},
            {0, 1}, {1, 1},
            {0, 2}, {1, 2}
        });
        const labelListList rNodes({{0, 0}, {0, 1}, {1, 0}, {1, 1}});

        const scalar wMain = 1.0 - 1e-6;
        const scalar wOut = 1e-6;
        const scalar LMain = 1.0;
        const scalar LOut = 2.0;

        multivariateMomentSet rMoments
        (
            rOrders.size(),
            rOrders,
            List<supportType>({supportType::RPlus, supportType::R}),
            SMALL,
            SMALL
        );

        forAll(rOrders, mi)
        {
            const label p = rOrders[mi][0];
            const label q = rOrders[mi][1];
            const scalar mMain =
                0.5*wMain*pow(LMain, p)*(pow(0.0, q) + pow(0.1, q));
            const scalar mOut = wOut*pow(LOut, p)*pow(1e6, q);
            rMoments(rOrders[mi]) = mMain + mOut;
        }

        dictionary rDict
        (
            IStringStream
            (
                "supports (RPlus R);"
                "basicQuadrature0 { univariateMomentInversion Gauss; }"
                "basicQuadrature1"
                "{"
                "    univariateMomentInversion GQMOM;"
                "    nAdditionalQuadraturePoints 1;"
                "}"
            )()
        );

        multivariateMomentInversions::conditionalGQMOM rInverter
        (
            rDict, rOrders, rNodes, velocityIndexes
        );

        if (!rInverter.invert(rMoments) || rInverter.beyondMomentSpace())
        {
            FatalErrorInFunction
                << "Outlier-branch realizable test failed or flagged "
                << "beyondMomentSpace()." << exit(FatalError);
        }

        // Branch 0 must retain both distinct nodes (0 and 0.1)
        const scalar w00 = rInverter.weights()({0, 0});
        const scalar w01 = rInverter.weights()({0, 1});

        if (w00 <= 0.4 || w01 <= 0.4)
        {
            FatalErrorInFunction
                << "Outlier branch collapsed main branch variance: w00="
                << w00 << ", w01=" << w01 << exit(FatalError);
        }

        // A genuine negative variance (-0.0025) on branch 0 must be flagged
        multivariateMomentSet rNeg(rMoments);
        rNeg({0, 2}) -= wMain*0.005;
        rNeg({1, 2}) -= wMain*LMain*0.005;

        if (!rInverter.invert(rNeg) || !rInverter.beyondMomentSpace())
        {
            FatalErrorInFunction
                << "Genuine negative variance (-0.0025) was masked by "
                << "outlier branch." << exit(FatalError);
        }
    }

    // GaussRadau fixed primary endpoint must stay in physical coordinates
    {
        const labelListList radauOrders
        ({
            {0, 0}, {1, 0}, {2, 0},
            {0, 1}, {1, 1}
        });
        const labelListList radauNodes({{0, 0}, {1, 0}});

        const scalar wA = 0.4;
        const scalar wB = 0.6;
        const scalar LA = 1.0e-4;
        const scalar LB = 3.0e-4;

        multivariateMomentSet radauMoments
        (
            radauOrders.size(),
            radauOrders,
            List<supportType>({supportType::RPlus, supportType::ZeroOne}),
            SMALL,
            SMALL
        );
        radauMoments({0, 0}) = wA + wB;
        radauMoments({1, 0}) = wA*LA + wB*LB;
        radauMoments({2, 0}) = wA*sqr(LA) + wB*sqr(LB);
        radauMoments({0, 1}) = wA*0.2 + wB*0.8;
        radauMoments({1, 1}) = wA*LA*0.2 + wB*LB*0.8;

        dictionary radauDict
        (
            IStringStream
            (
                "supports (RPlus ZeroOne);"
                "basicQuadrature0"
                "{"
                "    univariateMomentInversion GaussRadau;"
                "    minKnownAbscissa 1e-4;"
                "}"
                "basicQuadrature1 { univariateMomentInversion Gauss; }"
            )()
        );

        multivariateMomentInversions::conditionalGQMOM radauInverter
        (
            radauDict, radauOrders, radauNodes, velocityIndexes
        );

        if (!radauInverter.invert(radauMoments))
        {
            FatalErrorInFunction
                << "GaussRadau primary inversion failed." << exit(FatalError);
        }

        const scalar L0Inv = radauInverter.abscissae()({0, 0})[0];
        const scalar L1Inv = radauInverter.abscissae()({1, 0})[0];

        if
        (
            min(mag(L0Inv - LA), mag(L1Inv - LA)) > 1e-10*LA
        )
        {
            FatalErrorInFunction
                << "GaussRadau fixed abscissa was distorted by scaling: "
                << L0Inv << ", " << L1Inv << exit(FatalError);
        }
    }

    // 3 conditional moments with 1 declared conditional node (zero variance)
    // must not abort due to conditionalMoments_ sizing
    {
        const labelListList oneCondOrders
        ({
            {0, 0}, {1, 0},
            {0, 1}, {0, 2}
        });
        const labelListList oneCondNodes({{0, 0}});

        multivariateMomentSet oneCondMoments
        (
            oneCondOrders.size(),
            oneCondOrders,
            List<supportType>({supportType::RPlus, supportType::ZeroOne}),
            SMALL,
            SMALL
        );
        oneCondMoments({0, 0}) = 1.0;
        oneCondMoments({1, 0}) = 1e-4;
        oneCondMoments({0, 1}) = 0.4;
        oneCondMoments({0, 2}) = 0.16;

        dictionary oneCondDict
        (
            IStringStream
            (
                "supports (RPlus ZeroOne);"
                "basicQuadrature0 { univariateMomentInversion Gauss; }"
                "basicQuadrature1 { univariateMomentInversion Gauss; }"
            )()
        );

        multivariateMomentInversions::conditionalGQMOM oneCondInverter
        (
            oneCondDict, oneCondOrders, oneCondNodes, velocityIndexes
        );

        if (!oneCondInverter.invert(oneCondMoments))
        {
            FatalErrorInFunction
                << "Single-node conditional zero-variance state with 3 "
                << "conditional moments failed." << exit(FatalError);
        }
    }

    // Exceeding declared primary node capacity must return false
    {
        const labelListList capOrders
        ({
            {0, 0}, {1, 0}, {2, 0}, {3, 0},
            {0, 1}
        });
        const labelListList capNodes({{0, 0}});

        multivariateMomentSet capMoments
        (
            capOrders.size(),
            capOrders,
            List<supportType>({supportType::RPlus, supportType::ZeroOne}),
            SMALL,
            SMALL
        );
        capMoments({0, 0}) = 1.0;
        capMoments({1, 0}) = 0.5*1.0 + 0.5*2.0;
        capMoments({2, 0}) = 0.5*1.0 + 0.5*4.0;
        capMoments({3, 0}) = 0.5*1.0 + 0.5*8.0;
        capMoments({0, 1}) = 0.5;

        dictionary capDict
        (
            IStringStream
            (
                "supports (RPlus ZeroOne);"
                "basicQuadrature0 { univariateMomentInversion Gauss; }"
                "basicQuadrature1 { univariateMomentInversion Gauss; }"
            )()
        );

        multivariateMomentInversions::conditionalGQMOM capInverter
        (
            capDict, capOrders, capNodes, velocityIndexes
        );

        if (capInverter.invert(capMoments))
        {
            FatalErrorInFunction
                << "Inversion silently truncated primary nodes exceeding "
                << "declared capacity." << exit(FatalError);
        }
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
