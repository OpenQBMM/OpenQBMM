/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2016-2018 by Alberto Passalacqua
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

Application
    Test-UnivariateMomentInversion

Description
    Checks the univariate moment inversions Gauss, Gauss-Radau,
    Gauss-Lobatto and the generalized quadrature (GQMOM) on moment sets
    whose quadrature is known:

    - the quadratures of a Dirac delta, of the uniform distribution on
      [0, 1] (Gauss, Gauss-Radau, Gauss-Lobatto), of the standard normal
      distribution, of the uniform distribution and of a size distribution
      continued with the gamma closure, and of half a beta(3, 2)
      distribution continued with the beta closure (GQMOM), against
      tabulated weights and abscissae;
    - GQMOM on an odd number of moments, on the moments of its model
      distributions, three of them included, on a moment set of null
      variance, on sets with three realizable moments, and on a mean at
      one of [0, 1];
    - the invariance of every rule under a change of scale of the abscissa;
    - the refusal of an empty interval by Gauss-Lobatto;
    - moment sets on the boundary of the moment space of [0, 1] and beyond
      it, and the effect of boundaryTolerance;
    - zetaTolerance on R+: a population of one size to round-off comes back
      as one node at its mean, whatever the scale of the abscissa, two
      sizes as two nodes where a third would be of round-off, and a second
      size as a node of its own only where its zeta_1 over the mean, the
      squared coefficient of variation, exceeds the tolerance;
    - GQMOM on an interior moment set after a boundary one.

    Run from this directory, which holds quadraturePropertiesGauss,
    quadraturePropertiesRadau, quadraturePropertiesLobatto and
    quadraturePropertiesGQMOM.

\*---------------------------------------------------------------------------*/

#include "IOmanip.H"
#include "IFstream.H"
#include "OFstream.H"
#include "scalarMatrices.H"
#include "IOdictionary.H"
#include "supportType.H"
#include "univariateMomentSet.H"
#include "univariateMomentInversion.H"
#include "newUnivariateMomentInversion.C"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- Compare weights and abscissae with the expected ones, entry by entry, to
//  an absolute tolerance; a difference stops the test
void compareQuadrature
(
    scalarList& expectedWeights,
    scalarList& computedWeights,
    scalarList& expectedAbscissae,
    scalarList& computedAbscissae,
    const scalar tolerance = 1.0e-14
)
{
    Info<< "\n" << endl;

    Info<< "Comparing quadrature weights and abscissae with tolerance "
        << tolerance << "\n" << endl;

    if (expectedWeights.size() != computedWeights.size())
    {
        FatalErrorInFunction
            << "Weights vectors have different size: "
            << endl
            << "  Size of computed weights vector: " << computedWeights.size()
            << endl
            << "  Size of expected weights vector: " << expectedWeights.size()
            << endl
            << exit(FatalError);
    }

    if (expectedAbscissae.size() != computedAbscissae.size())
    {
        FatalErrorInFunction
            << "Abscissae vectors have different size: "
            << endl
            << "  Size of computed abscissae vector: "
            << computedAbscissae.size() << endl
            << "  Size of expected abscissae vector: "
            << expectedAbscissae.size()
            << endl
            << exit(FatalError);
    }

    forAll(expectedWeights, weightsi)
    {
        scalar magDiff
            = mag(expectedWeights[weightsi] - computedWeights[weightsi]);

        Info<< "  expectedWeights[" << weightsi << "] = "
            << expectedWeights[weightsi]
            << ", computedWeights[" << weightsi << "] = "
            << computedWeights[weightsi]
            << endl;

        if (magDiff >= tolerance)
        {
            FatalErrorInFunction
                << "Values of the quadrature weights do not match: "
                << endl
                << "  Position: " << weightsi
                << endl
                << "  Expected weight value " << expectedWeights[weightsi]
                << endl
                << "  Computed weight value " << computedWeights[weightsi]
                << endl
                << "  Magnitude of the difference " << magDiff
                << endl
                << exit(FatalError);
        }
    }

    Info<< "\nQuadrature weights match.\n" << endl;

    forAll(expectedAbscissae, abscissai)
    {
        scalar magDiff
            = mag(expectedAbscissae[abscissai] - computedAbscissae[abscissai]);

        Info<< "  expectedAbscissae[" << abscissai << "] = "
            << expectedAbscissae[abscissai]
            << ", computedAbscissae[" << abscissai << "] = "
            << computedAbscissae[abscissai]
            << endl;

        if (magDiff >= tolerance)
        {
            FatalErrorInFunction
                << "Values of the quadrature abscissae do not match: "
                << endl
                << "  Position: " << abscissai
                << endl
                << "  Expected abscissa value " << expectedAbscissae[abscissai]
                << endl
                << "  Computed abscissa value " << computedAbscissae[abscissai]
                << endl
                << "  Magnitude of the difference " << magDiff
                << endl
                << exit(FatalError);
        }
    }

    Info<< "\nQuadrature abscissae match.\n" << endl;
}

void showInputMoments(univariateMomentSet& inputMoments, string quadratureName)
{
    Info<< "\nTesting " << quadratureName << " quadrature\n" << endl;

    forAll(inputMoments, mi)
    {
        Info<< "  inputMoments[" << mi << "] = " << inputMoments[mi] << endl;
    }

    Info<< "\n" << endl;
}

//- Invert m with the rule of dict and compare its quadrature with the
//  expected weights and abscissae (compareQuadrature)
void testQuadrature
(
    univariateMomentSet& m,
    dictionary& dict,
    scalarList& expectedWeights,
    scalarList& expectedAbscissae,
    string quadratureName,
    label nMaxNodes = 0,
    const scalar tolerance = 1.0e-14
)
{
    showInputMoments(m, quadratureName);

    autoPtr<univariateMomentInversion> inversion
    (
        univariateMomentInversion::New(dict, nMaxNodes)
    );

    inversion().invert(m);

    scalarList weights(inversion().weights());
    scalarList abscissae(inversion().abscissae());

    Info << "Weights: " << weights << endl;
    Info << "Abscissae: " << abscissae << endl;
    Info << "Zetas: " << m.zetas() << endl;

    compareQuadrature
    (
        expectedWeights,
        weights,
        expectedAbscissae,
        abscissae,
        tolerance
    );

    m.update(weights, abscissae);

    Info<< "\nMoments computed from quadrature\n" << endl;

    forAll(m, mi)
    {
        Info<< "  Moment " << mi << " = " << m[mi] << endl;
    }
}

//- GQMOM on seven moments, an odd number: the exact moments of a gamma
//  distribution of shape 2 and scale 1, m_n = (n + 1)!, strictly
//  realizable. GQMOM takes the number of regular nodes, (nMoments - 1)/2 =
//  3, from the number of realizable moments, asks for nMaxNodes - 3
//  additional nodes and extends the recurrence to nMaxNodes = 5 nodes; the
//  quadrature must reproduce all seven moments, to 1e-10 relative to each.
void testOddMomentCountGQMOM(dictionary& dict)
{
    scalarList inputMoments({1.0, 2.0, 6.0, 24.0, 120.0, 720.0, 5040.0});

    const label nMoments = inputMoments.size();
    const label nMaxNodes = 5;

    autoPtr<univariateMomentInversion> inversion
    (
        univariateMomentInversion::New(dict, nMaxNodes)
    );

    // The moment set reserves the additional nodes the quadrature asks for
    const label nAdditionalPoints =
        inversion().nAdditionalQuadraturePoints(nMoments);

    Info<< "\nTesting GQMOM with an odd number of moments\n" << endl;
    Info<< "  Number of moments = " << nMoments << endl;
    Info<< "  Number of additional quadrature points = "
        << nAdditionalPoints << endl;

    if (nAdditionalPoints != nMaxNodes - nMoments/2)
    {
        FatalErrorInFunction
            << "The number of additional quadrature points of GQMOM is not "
            << "the one an odd number of moments determines." << nl
            << "    Number of additional quadrature points: "
            << nAdditionalPoints << ", expected " << nMaxNodes - nMoments/2
            << nl << exit(FatalError);
    }

    univariateMomentSet m
    (
        inputMoments,
        supportType::RPlus,
        SMALL,
        0.0,
        nAdditionalPoints
    );

    showInputMoments(m, "GQMOM, odd number of moments");

    const label nRealizableMoments = m.nRealizableMoments(false);

    if (nRealizableMoments != nMoments)
    {
        FatalErrorInFunction
            << "This test needs a fully realizable moment vector." << nl
            << "    Number of realizable moments: " << nRealizableMoments
            << ", expected " << nMoments << nl
            << exit(FatalError);
    }

    inversion().invert(m);

    Info<< "\nVerifying the number of quadrature nodes...";

    if (inversion().nNodes() != nMaxNodes)
    {
        FatalErrorInFunction
            << "GQMOM did not extend the quadrature to the requested number "
            << "of nodes." << nl
            << "    Number of quadrature nodes: " << inversion().nNodes()
            << ", expected " << nMaxNodes << nl
            << exit(FatalError);
    }

    Info<< "OK" << endl;

    // The (nMoments - 1)/2 regular nodes preserve the moments of order
    // below nMoments - 1; the last moment fixes the first coefficient of
    // the closure of the recurrence, so it is preserved too. The
    // additional nodes change none of them.
    const scalarList& weights(inversion().weights());
    const scalarList& abscissae(inversion().abscissae());

    const scalar tolerance = 1.0e-10;

    Info<< "\nVerifying moment conservation with tolerance " << tolerance
        << "\n" << endl;

    for (label mi = 0; mi < nMoments; mi++)
    {
        scalar momentFromQuadrature = 0.0;

        forAll(weights, nodei)
        {
            momentFromQuadrature += weights[nodei]*pow(abscissae[nodei], mi);
        }

        Info<< "  moment " << mi << " from quadrature = "
            << momentFromQuadrature << ", expected " << inputMoments[mi]
            << endl;

        if
        (
            mag(momentFromQuadrature - inputMoments[mi])
          > tolerance*max(mag(inputMoments[mi]), SMALL)
        )
        {
            FatalErrorInFunction
                << "The quadrature does not reproduce the moments it is "
                << "built from." << nl
                << "    Moment order: " << mi << nl
                << "    Moment from quadrature: " << momentFromQuadrature << nl
                << "    Expected: " << inputMoments[mi] << nl
                << exit(FatalError);
        }
    }

    Info<< endl;
}


//- GQMOM continues the recurrence of the moments with that of the
//  orthogonal polynomials of a model distribution, so given the moments of
//  that distribution it returns its Gauss quadrature, which reproduces its
//  moments up to order 2 nNodes - 1. Checked for the Gaussian, gamma,
//  lognormal and beta models, with 3, 6 and 7 moments and 1 and 3
//  additional nodes: every moment up to order 2 nNodes - 1 against the
//  exact one, to 1e-9 relative. Three moments are the fewest the
//  recurrence is continued from, the mean and the variance alone.
void testModelDistributionsGQMOM()
{
    Info<< "\nTesting that GQMOM reproduces its model distributions\n"
        << endl;

    struct Model
    {
        word name;
        supportType support;
        string entries;
        scalarList moments;
    };

    const label nExact = 14;

    List<Model> models(4);

    // Gaussian of mean 0.3 and standard deviation 1.2
    models[0] = {"Gaussian", supportType::R, "nu 1;", scalarList(nExact)};
    models[0].moments[0] = 1;
    models[0].moments[1] = 0.3;

    // Gamma of shape 3 and scale 0.5, lognormal of mu = 0 and sigma = 0.3,
    // beta(2, 5)
    models[1] =
    {
        "gamma", supportType::RPlus, "ndfTypeRPlus gamma;",
        scalarList(nExact)
    };
    models[2] =
    {
        "lognormal", supportType::RPlus, "ndfTypeRPlus lognormal;",
        scalarList(nExact)
    };
    models[3] = {"beta", supportType::ZeroOne, "", scalarList(nExact)};

    models[1].moments[0] = 1;
    models[3].moments[0] = 1;

    for (label k = 0; k < nExact; k++)
    {
        if (k > 1)
        {
            models[0].moments[k] =
                0.3*models[0].moments[k - 1]
              + (k - 1)*sqr(1.2)*models[0].moments[k - 2];
        }

        if (k > 0)
        {
            models[1].moments[k] = models[1].moments[k - 1]*(3.0 + k - 1)*0.5;

            models[3].moments[k] =
                models[3].moments[k - 1]*(2.0 + k - 1)/(7.0 + k - 1);
        }

        models[2].moments[k] = Foam::exp(0.5*sqr(0.3*k));
    }

    for (const Model& model : models)
    {
        for (const label nMoments : {3, 6, 7})
        {
            for (const label nAdditional : {1, 3})
            {
                const label nNodes = nMoments/2 + nAdditional;

                dictionary dict
                (
                    IStringStream
                    (
                        "univariateMomentInversion GQMOM; " + model.entries
                    )()
                );

                autoPtr<univariateMomentInversion> inversion
                (
                    univariateMomentInversion::New(dict, nNodes)
                );

                scalarList inputMoments(nMoments);

                forAll(inputMoments, mi)
                {
                    inputMoments[mi] = model.moments[mi];
                }

                univariateMomentSet m
                (
                    inputMoments,
                    model.support,
                    SMALL,
                    SMALL,
                    inversion().nAdditionalQuadraturePoints(nMoments)
                );

                inversion().invert(m);

                const scalarList& weights(inversion().weights());
                const scalarList& abscissae(inversion().abscissae());

                if (inversion().nNodes() != nNodes)
                {
                    FatalErrorInFunction
                        << "GQMOM did not extend the quadrature of the "
                        << model.name << " distribution." << nl
                        << "    Number of quadrature nodes: "
                        << inversion().nNodes() << ", expected " << nNodes
                        << nl << exit(FatalError);
                }

                scalar largest = 0;

                for (label mi = 0; mi < 2*nNodes; mi++)
                {
                    scalar momentFromQuadrature = 0.0;

                    forAll(weights, nodei)
                    {
                        momentFromQuadrature +=
                            weights[nodei]*pow(abscissae[nodei], mi);
                    }

                    // Relative difference, absolute below 1e-3, where the
                    // moments of high order of beta(2, 5) fall
                    const scalar difference =
                        mag(momentFromQuadrature - model.moments[mi])
                       /max(mag(model.moments[mi]), scalar(1e-3));

                    largest = max(largest, difference);
                }

                Info<< "  " << model.name << ", " << nMoments
                    << " moments, " << nNodes << " nodes: moments up to "
                    << "order " << 2*nNodes - 1
                    << " within " << largest << endl;

                if (largest > 1e-9)
                {
                    FatalErrorInFunction
                        << "GQMOM does not reproduce the " << model.name
                        << " distribution it continues the recurrence "
                        << "relationship with." << nl
                        << "    Number of moments: " << nMoments << nl
                        << "    Number of nodes: " << nNodes << nl
                        << "    Largest relative difference of a moment: "
                        << largest << nl
                        << exit(FatalError);
                }
            }
        }
    }

    Info<< endl;
}


//- GQMOM on moment sets with three realizable moments, which determine the
//  mean and the variance. Continued, with m_0, m_1 and m_2 reproduced to
//  1e-12 relative:
//  - four moments over R+ whose third-order one is below its bound, 3.9
//    for m_2^2/m_1 = 4, with the gamma and with the lognormal closure: two
//    nodes;
//  - a variance 1e18 times the square of the mean over R+, with the gamma
//    closure, whose 1 + alpha is below the round-off of alpha: two nodes.
//  Not continued:
//  - three moments with one node declared: one node at the mean;
//  - two pure streams over [0, 1], m_1 = m_2, whose second canonical moment
//    is one: the nodes at zero and at one of the inversion on the boundary,
//    which reproduce the three moments;
//  - a mean above one over [0, 1] with m_1 < m_2 < m_1^2, whose second
//    canonical moment is the ratio of two negative numbers: one node at
//    one;
//  - a mean within boundaryTolerance of one over [0, 1]: one node at the
//    mean;
//  - a null variance over R+, and a variance at smallZeta of the set, which
//    the set counts on the boundary of the moment space: one node at the
//    mean.
//  In every one of them the lists of weights and abscissae are of the size
//  of the nodes returned.
//  A set of three moments inverted after a boundary one by the same
//  inversion gets the nodes a fresh inversion gives it, to 1e-14.
//  The lognormal closure at a relative variance of 2^-27, near the square
//  root of round-off, where the powers of eta less one keep half of their
//  digits if they are formed from eta: with q = eta^2 = 1 + 2^-27,
//  zeta_3/zeta_1 = q^2 and zeta_4/zeta_2 = q (q + 1), to 1e-12 relative.
void testThreeRealizableMomentsGQMOM()
{
    Info<< "\nTesting GQMOM on three realizable moments\n" << endl;

    struct Case
    {
        string name;
        supportType support;
        string entries;
        scalarList moments;
        scalar smallZeta;
        label nMaxNodes;
        label nExpectedNodes;
        label nReproduced;

        // The abscissa of the one node, where it is not the mean; negative
        // where it is not checked
        scalar onlyNode;
    };

    // 2^-10, so that the zeta_2 of the last set is smallZeta to the bit
    const scalar twoToMinusTen = 0.0009765625;

    List<Case> cases(9);

    cases[0] =
    {
        "R+, third-order moment below its bound, gamma", supportType::RPlus,
        "ndfTypeRPlus gamma;", scalarList({1.0, 1.0, 2.0, 3.9}),
        0.0, 2, 2, 3, -1
    };
    cases[1] =
    {
        "R+, third-order moment below its bound, lognormal",
        supportType::RPlus, "ndfTypeRPlus lognormal;",
        scalarList({1.0, 1.0, 2.0, 3.9}), 0.0, 2, 2, 3, -1
    };
    cases[2] =
    {
        "R+, one node declared", supportType::RPlus, "",
        scalarList({1.0, 1.0, 2.0}), 0.0, 1, 1, 2, -1
    };
    cases[3] =
    {
        "[0, 1], two pure streams", supportType::ZeroOne, "",
        scalarList({1.0, 0.3, 0.3}), 0.0, 3, 2, 3, -1
    };
    cases[4] =
    {
        "[0, 1], mean above one", supportType::ZeroOne, "",
        scalarList({1.0, 1.001, 1.0015}), 0.0, 3, 1, 1, 1.0
    };
    cases[5] =
    {
        "[0, 1], mean within boundaryTolerance of one", supportType::ZeroOne,
        "", scalarList({1.0, 1.0 - 1e-13, 1.0 - 1.5e-13}), 0.0, 3, 1, 2, -1
    };
    cases[6] =
    {
        "R+, null variance", supportType::RPlus, "",
        scalarList({1.0, 2.0, 4.0}), 0.0, 3, 1, 2, -1
    };
    cases[7] =
    {
        "R+, variance at smallZeta", supportType::RPlus, "",
        scalarList({1.0, 1.0, 1.0 + twoToMinusTen}), twoToMinusTen,
        3, 1, 2, -1
    };

    cases[8] =
    {
        "R+, variance far above the square of the mean, gamma",
        supportType::RPlus, "ndfTypeRPlus gamma;",
        scalarList({1.0, 1e-9, 1.0}), 0.0, 2, 2, 3, -1
    };

    for (const Case& c : cases)
    {
        dictionary dict
        (
            IStringStream("univariateMomentInversion GQMOM; " + c.entries)()
        );

        autoPtr<univariateMomentInversion> inversion
        (
            univariateMomentInversion::New(dict, c.nMaxNodes)
        );

        univariateMomentSet m
        (
            c.moments,
            c.support,
            SMALL,
            c.smallZeta,
            inversion().nAdditionalQuadraturePoints(c.moments.size())
        );

        const label nRealizableMoments = m.nRealizableMoments(false);

        if (nRealizableMoments != 3)
        {
            FatalErrorInFunction
                << "This test needs a moment vector with three realizable "
                << "moments." << nl
                << "    Moment set: " << c.name << nl
                << "    Number of realizable moments: " << nRealizableMoments
                << nl << exit(FatalError);
        }

        inversion().invert(m);

        const scalarList& weights(inversion().weights());
        const scalarList& abscissae(inversion().abscissae());

        if (inversion().nNodes() != c.nExpectedNodes)
        {
            FatalErrorInFunction
                << "GQMOM did not return the expected number of nodes." << nl
                << "    Moment set: " << c.name << nl
                << "    Number of quadrature nodes: " << inversion().nNodes()
                << ", expected " << c.nExpectedNodes << nl
                << exit(FatalError);
        }

        // The lists hold the nodes returned and no entry beyond them
        if
        (
            weights.size() != inversion().nNodes()
         || abscissae.size() != inversion().nNodes()
        )
        {
            FatalErrorInFunction
                << "The lists of GQMOM are not of the size of the nodes it "
                << "returned." << nl
                << "    Moment set: " << c.name << nl
                << "    Number of quadrature nodes: " << inversion().nNodes()
                << nl
                << "    Size of the weights: " << weights.size() << nl
                << "    Size of the abscissae: " << abscissae.size() << nl
                << exit(FatalError);
        }

        if (c.onlyNode >= 0 && abscissae[0] != c.onlyNode)
        {
            FatalErrorInFunction
                << "GQMOM did not hold the node in the support." << nl
                << "    Moment set: " << c.name << nl
                << "    Abscissa: " << abscissae[0] << ", expected "
                << c.onlyNode << nl
                << exit(FatalError);
        }

        scalar largest = 0;

        for (label mi = 0; mi < c.nReproduced; mi++)
        {
            scalar momentFromQuadrature = 0.0;

            for (label nodei = 0; nodei < inversion().nNodes(); nodei++)
            {
                momentFromQuadrature +=
                    weights[nodei]*pow(abscissae[nodei], mi);
            }

            largest =
                max
                (
                    largest,
                    mag(momentFromQuadrature - c.moments[mi])
                   /mag(c.moments[mi])
                );
        }

        Info<< "  " << c.name.c_str() << ": " << inversion().nNodes()
            << " nodes, moments up to order " << c.nReproduced - 1
            << " within " << largest << endl;

        if (largest > 1e-12)
        {
            FatalErrorInFunction
                << "The quadrature does not reproduce the moments it is "
                << "built from." << nl
                << "    Moment set: " << c.name << nl
                << "    Largest relative difference of a moment: " << largest
                << nl << exit(FatalError);
        }
    }

    // Three moments of beta(2, 5) after two pure streams, by one inversion
    {
        dictionary dict
        (
            IStringStream("univariateMomentInversion GQMOM;")()
        );

        const label nMaxNodes = 3;
        const scalarList interior({1.0, 2.0/7.0, 3.0/28.0});

        autoPtr<univariateMomentInversion> used
        (
            univariateMomentInversion::New(dict, nMaxNodes)
        );

        autoPtr<univariateMomentInversion> fresh
        (
            univariateMomentInversion::New(dict, nMaxNodes)
        );

        const label nAdditional = used().nAdditionalQuadraturePoints(3);

        univariateMomentSet streams
        (
            scalarList({1.0, 0.3, 0.3}), supportType::ZeroOne, SMALL, 0.0,
            nAdditional
        );

        univariateMomentSet mUsed
        (
            interior, supportType::ZeroOne, SMALL, 0.0, nAdditional
        );

        univariateMomentSet mFresh
        (
            interior, supportType::ZeroOne, SMALL, 0.0, nAdditional
        );

        used().invert(streams);
        used().invert(mUsed);
        fresh().invert(mFresh);

        scalar largest = 0;

        if (used().nNodes() == fresh().nNodes())
        {
            for (label nodei = 0; nodei < fresh().nNodes(); nodei++)
            {
                largest =
                    max
                    (
                        largest,
                        max
                        (
                            mag
                            (
                                used().weights()[nodei]
                              - fresh().weights()[nodei]
                            ),
                            mag
                            (
                                used().abscissae()[nodei]
                              - fresh().abscissae()[nodei]
                            )
                        )
                    );
            }
        }

        Info<< "  [0, 1], three moments after two pure streams: "
            << used().nNodes() << " nodes, within " << largest
            << " of a fresh inversion" << endl;

        if
        (
            used().nNodes() != nMaxNodes
         || fresh().nNodes() != nMaxNodes
         || largest > 1e-14
        )
        {
            FatalErrorInFunction
                << "GQMOM does not give a set of three moments inverted "
                << "after a boundary one the nodes of a fresh inversion."
                << nl
                << "    Number of quadrature nodes: " << used().nNodes()
                << ", of a fresh inversion " << fresh().nNodes()
                << ", expected " << nMaxNodes << nl
                << "    Largest difference of a weight or an abscissa: "
                << largest << nl
                << exit(FatalError);
        }
    }

    // The lognormal closure at a relative variance near the square root of
    // round-off
    {
        dictionary dict
        (
            IStringStream
            (
                "univariateMomentInversion GQMOM; ndfTypeRPlus lognormal;"
            )()
        );

        const label nMaxNodes = 3;
        const scalar relativeVariance = pow(scalar(2), -27);
        const scalar q = 1.0 + relativeVariance;

        autoPtr<univariateMomentInversion> inversion
        (
            univariateMomentInversion::New(dict, nMaxNodes)
        );

        univariateMomentSet m
        (
            scalarList({1.0, 1.0, q}),
            supportType::RPlus,
            SMALL,
            0.0,
            inversion().nAdditionalQuadraturePoints(3)
        );

        inversion().invert(m);

        const scalarList& zetas(m.zetas());

        const scalar oddDifference = mag(zetas[2]/zetas[0]/sqr(q) - 1.0);
        const scalar evenDifference =
            mag(zetas[3]/zetas[1]/(q*(q + 1.0)) - 1.0);

        Info<< "  R+, lognormal, relative variance " << relativeVariance
            << ": " << inversion().nNodes() << " nodes, zeta_3/zeta_1 within "
            << oddDifference << ", zeta_4/zeta_2 within " << evenDifference
            << endl;

        if
        (
            inversion().nNodes() != nMaxNodes
         || oddDifference > 1e-12
         || evenDifference > 1e-12
        )
        {
            FatalErrorInFunction
                << "GQMOM does not continue the zeta_k of a lognormal "
                << "distribution of small variance with its law." << nl
                << "    Number of quadrature nodes: " << inversion().nNodes()
                << ", expected " << nMaxNodes << nl
                << "    Relative difference of zeta_3/zeta_1: "
                << oddDifference << nl
                << "    Relative difference of zeta_4/zeta_2: "
                << evenDifference << nl
                << exit(FatalError);
        }
    }

    Info<< endl;
}


//- GQMOM on four realizable moments over [0, 1] with the mean within
//  boundaryTolerance of one: the measure 1 - Y, with the moments of Y
//  2^-43 (1, 0.5, 0.3). The canonical moments beyond the first are ratios
//  of numbers of that size, so the recurrence is not continued: the two
//  nodes of the Gauss rule, in lists of two, which reproduce the four
//  moments to 1e-12 relative.
void testMeanAtOneGQMOM()
{
    Info<< "\nTesting GQMOM on a mean at one of [0, 1]\n" << endl;

    const scalar eps = pow(scalar(2), -43);
    const label nMaxNodes = 3;

    const scalarList inputMoments
    ({
        1.0, 1.0 - eps, 1.0 - 1.5*eps, 1.0 - 1.8*eps
    });

    dictionary dict(IStringStream("univariateMomentInversion GQMOM;")());

    autoPtr<univariateMomentInversion> inversion
    (
        univariateMomentInversion::New(dict, nMaxNodes)
    );

    univariateMomentSet m
    (
        inputMoments,
        supportType::ZeroOne,
        SMALL,
        0.0,
        inversion().nAdditionalQuadraturePoints(inputMoments.size())
    );

    const label nRealizableMoments = m.nRealizableMoments(false);

    if (nRealizableMoments != 4)
    {
        FatalErrorInFunction
            << "This test needs a moment vector with four realizable "
            << "moments." << nl
            << "    Number of realizable moments: " << nRealizableMoments
            << nl << exit(FatalError);
    }

    inversion().invert(m);

    const scalarList& weights(inversion().weights());
    const scalarList& abscissae(inversion().abscissae());

    scalar largest = 0;

    forAll(inputMoments, mi)
    {
        scalar momentFromQuadrature = 0.0;

        for (label nodei = 0; nodei < inversion().nNodes(); nodei++)
        {
            momentFromQuadrature += weights[nodei]*pow(abscissae[nodei], mi);
        }

        largest =
            max
            (
                largest,
                mag(momentFromQuadrature - inputMoments[mi])
               /mag(inputMoments[mi])
            );
    }

    Info<< "  " << inversion().nNodes() << " nodes, moments up to order 3 "
        << "within " << largest << endl;

    if
    (
        inversion().nNodes() != 2
     || weights.size() != 2
     || abscissae.size() != 2
     || largest > 1e-12
    )
    {
        FatalErrorInFunction
            << "GQMOM did not keep the Gauss rule of a set over [0, 1] with "
            << "its mean at one." << nl
            << "    Number of quadrature nodes: " << inversion().nNodes()
            << ", expected 2" << nl
            << "    Largest relative difference of a moment: " << largest
            << nl << exit(FatalError);
    }

    Info<< endl;
}


//- GQMOM on a moment vector that is a Dirac delta to within round-off, of
//  null variance. The model distributions that extend the recurrence are
//  singular there: the gamma coefficient divides by m0 m2 - m1^2 and the
//  lognormal one by eta^(2n) - 1, both null at null variance. Round-off in
//  the zeta_k leaves four realizable moments, so their number alone does
//  not exclude the extension. GQMOM must fall back to Gauss: two nodes, no
//  additional one, reproducing m0 and m1 to 1e-12 relative.
void testDegenerateVarianceGQMOM
(
    dictionary& dict,
    const word& ndfType
)
{
    dict.set("ndfTypeRPlus", ndfType);

    scalarList inputMoments
    ({
        1.0000000019725894, 1.0100000019923152, 1.0201000020122384,
        1.0303015020323618, 1.040606028719355,  1.0510151359381159
    });

    // smallZeta is null, its default, so the zeta_k of round-off count and
    // the set has four realizable moments
    univariateMomentSet m(inputMoments, supportType::RPlus, SMALL, 0.0, 1);

    showInputMoments(m, "GQMOM, " + ndfType + ", null variance");

    const label nRealizableMoments = m.nRealizableMoments(false);

    if (nRealizableMoments != 4)
    {
        FatalErrorInFunction
            << "This test needs a moment vector with four realizable "
            << "moments, otherwise the number of realizable moments alone "
            << "would exclude the extension of the recurrence." << nl
            << "    Number of realizable moments: " << nRealizableMoments
            << nl << exit(FatalError);
    }

    autoPtr<univariateMomentInversion> inversion
    (
        univariateMomentInversion::New(dict, 4)
    );

    inversion().invert(m);

    // Four realizable moments give two regular nodes, and no additional one
    Info<< "\nVerifying the fall back to Gauss...";

    if (inversion().nNodes() != 2)
    {
        FatalErrorInFunction
            << "GQMOM did not fall back to Gauss on a moment vector with "
            << "null variance." << nl
            << "    Number of quadrature nodes: " << inversion().nNodes()
            << ", expected 2" << nl
            << exit(FatalError);
    }

    Info<< "OK" << endl;

    // The quadrature reproduces the moments of order zero and one
    const scalarList& weights(inversion().weights());
    const scalarList& abscissae(inversion().abscissae());

    for (label mi = 0; mi < 2; mi++)
    {
        scalar moment = 0;

        for (label nodei = 0; nodei < inversion().nNodes(); nodei++)
        {
            moment += weights[nodei]*pow(abscissae[nodei], mi);
        }

        const scalar magDiff = mag(moment - inputMoments[mi]);

        Info<< "  moment " << mi << " from quadrature = " << moment
            << ", expected " << inputMoments[mi] << endl;

        if (magDiff > 1.0e-12*mag(inputMoments[mi]))
        {
            FatalErrorInFunction
                << "The quadrature does not reproduce moment " << mi << nl
                << "    Computed: " << moment << nl
                << "    Expected: " << inputMoments[mi] << nl
                << exit(FatalError);
        }
    }

    Info<< "\n" << endl;
}


//- Invert one distribution written at several scales of its abscissa,
//  x -> s x with s = 1e-6, 1e-18 and 1e6: the weights must be those at
//  s = 1 and the abscissae s times those at s = 1, to 1e-12 relative to the
//  largest entry of each list.
//
//  It holds because smallZeta, the threshold on the zeta_k of the
//  realizability check, defaults to zero: the zeta_k carry the units of the
//  abscissa, and a positive threshold would call degenerate a distribution
//  small enough in its own units however spread it is.
//
//  The abscissae at which a rule fixes a node scale with the coordinate:
//  they are given in the units of s = 1 and scaled into the dictionary.
//  Gauss-Radau reads the lower one, Gauss-Lobatto both, Gauss and GQMOM
//  neither.
void testScaleInvariance
(
    dictionary& dict,
    const word& quadratureName,
    const label nMaxNodes = 0,
    const scalar minKnownAbscissa = 0,
    const scalar maxKnownAbscissa = 1
)
{
    // Six moments of a quadrature of three nodes, which the inversion
    // reproduces exactly
    const scalarList w({0.2, 0.5, 0.3});
    const scalarList x({0.5, 1.5, 3.0});
    const label nMoments = 6;

    Info<< "\nTesting the scale invariance of " << quadratureName.c_str()
        << "\n" << endl;

    // The quadrature of the distribution written at one scale of its
    // abscissa, copied out of the inverter so that two can be compared
    auto quadratureAt = [&](const scalar scale)
    {
        dictionary scaledDict(dict);
        scaledDict.set("minKnownAbscissa", scale*minKnownAbscissa);
        scaledDict.set("maxKnownAbscissa", scale*maxKnownAbscissa);

        autoPtr<univariateMomentInversion> inversion
        (
            univariateMomentInversion::New(scaledDict, nMaxNodes)
        );

        const label nAdditionalPoints =
            inversion().nAdditionalQuadraturePoints(nMoments);

        scalarList moments(nMoments, Zero);

        forAll(moments, k)
        {
            forAll(w, i)
            {
                moments[k] += w[i]*pow(scale*x[i], k);
            }
        }

        univariateMomentSet m
        (
            moments,
            supportType::RPlus,
            inversion().smallM0(),
            inversion().smallZeta(),
            nAdditionalPoints
        );

        inversion().invert(m);

        return Tuple2<scalarList, scalarList>
        (
            inversion().weights(),
            inversion().abscissae()
        );
    };

    const Tuple2<scalarList, scalarList> reference(quadratureAt(1.0));

    Info<< "  at a scale of 1: weights " << reference.first()
        << ", abscissae " << reference.second() << endl;

    const scalar tolerance = 1.0e-12;

    // A micron written in metres, the volume of a micron-sized particle
    // written in cubic metres, and a scale as far the other way
    for (const scalar scale : {1.0e-6, 1.0e-18, 1.0e6})
    {
        const Tuple2<scalarList, scalarList> q(quadratureAt(scale));

        const scalarList& weights = q.first();
        const scalarList& abscissae = q.second();

        if
        (
            weights.size() != reference.first().size()
         || abscissae.size() != reference.second().size()
        )
        {
            FatalErrorInFunction
                << quadratureName << " builds a different number of nodes "
                << "when the abscissa is scaled by " << scale << "." << nl
                << "    Number of nodes: " << weights.size()
                << ", expected " << reference.first().size() << nl
                << exit(FatalError);
        }

        // Each list is measured against its largest entry rather than entry
        // by entry: a node at zero, as Gauss-Lobatto places, would otherwise
        // be held to no error at all.
        scalar weightScale = 0;
        scalar abscissaScale = 0;

        forAll(weights, nodei)
        {
            weightScale = max(weightScale, mag(reference.first()[nodei]));
            abscissaScale = max(abscissaScale, mag(reference.second()[nodei]));
        }

        scalar worstWeight = 0;
        scalar worstAbscissa = 0;

        forAll(weights, nodei)
        {
            worstWeight =
                max
                (
                    worstWeight,
                    mag(weights[nodei] - reference.first()[nodei])
                   /max(weightScale, SMALL)
                );

            worstAbscissa =
                max
                (
                    worstAbscissa,
                    mag(abscissae[nodei]/scale - reference.second()[nodei])
                   /max(abscissaScale, SMALL)
                );
        }

        Info<< "  at a scale of " << scale << ": the weights differ by "
            << worstWeight << " and the abscissae by " << worstAbscissa
            << endl;

        if (worstWeight > tolerance || worstAbscissa > tolerance)
        {
            FatalErrorInFunction
                << quadratureName << " does not invert the same distribution "
                << "to the same quadrature when the units of its abscissa "
                << "change." << nl
                << "    Scale: " << scale << nl
                << "    Weights: " << weights << nl
                << "    Weights at a scale of one: " << reference.first() << nl
                << "    Abscissae over the scale: " << abscissae/scale << nl
                << "    Abscissae at a scale of one: " << reference.second()
                << nl
                << "    Tolerance: " << tolerance << nl
                << exit(FatalError);
        }
    }

    Info<< "\n" << quadratureName.c_str()
        << " inverts the same quadrature at every scale.\n" << endl;
}


//- Gauss-Lobatto fixes a node at each of two abscissae read from its
//  dictionary. On an empty interval (both ends equal, or in the wrong
//  order) the system for the last coefficients of the recurrence is
//  singular, so the quadrature must refuse the dictionary at construction.
//
//  With exceptions on, any fatal error is caught, so the refusal must come
//  from the source of the Gauss-Lobatto quadrature itself.
void testLobattoRefusesAnEmptyInterval(dictionary& dict)
{
    Info<< "\nTesting that Gauss-Lobatto refuses an empty interval\n" << endl;

    // Both at zero; equal and away from zero; and the wrong way round
    const List<Pair<scalar>> intervals
    ({
        Pair<scalar>(0.0, 0.0),
        Pair<scalar>(1.5, 1.5),
        Pair<scalar>(3.5, 0.0)
    });

    for (const Pair<scalar>& interval : intervals)
    {
        dictionary lobattoDict(dict);
        lobattoDict.set("minKnownAbscissa", interval.first());
        lobattoDict.set("maxKnownAbscissa", interval.second());

        // The refusal is of a dictionary, which is an IO error
        const bool throwing = FatalError.throwing(true);
        const bool throwingIO = FatalIOError.throwing(true);

        bool refusedHere = false;
        string refusedElsewhere;

        try
        {
            univariateMomentInversion::New(lobattoDict);
        }
        catch (const Foam::error& err)
        {
            if (err.sourceFileName().find("gaussLobatto") != string::npos)
            {
                refusedHere = true;
            }
            else
            {
                refusedElsewhere = err.sourceFileName();
            }
        }

        FatalError.throwing(throwing);
        FatalIOError.throwing(throwingIO);

        Info<< "  minKnownAbscissa " << interval.first()
            << ", maxKnownAbscissa " << interval.second() << ": ";

        if (refusedHere)
        {
            Info<< "refused" << endl;
            continue;
        }

        if (!refusedElsewhere.empty())
        {
            FatalErrorInFunction
                << "Gauss-Lobatto did not refuse an empty interval itself: "
                << "building it failed in " << refusedElsewhere.c_str()
                << "." << nl
                << "    minKnownAbscissa: " << interval.first() << nl
                << "    maxKnownAbscissa: " << interval.second() << nl
                << exit(FatalError);
        }

        FatalErrorInFunction
            << "Gauss-Lobatto was built from a dictionary whose interval is "
            << "empty instead of refusing it." << nl
            << "    minKnownAbscissa: " << interval.first() << nl
            << "    maxKnownAbscissa: " << interval.second() << nl
            << exit(FatalError);
    }

    Info<< "\nGauss-Lobatto refuses an empty interval.\n" << endl;
}


//- A moment set on the boundary of the moment space of [0, 1] has a single
//  measure, which every rule must return. A mixture fraction has such a set
//  wherever a cell holds a pure stream, at zero or at one: two pure streams
//  have m_k = m_1 for every k > 0, and one node at their mean would mix
//  them. Six moments are taken from given atoms, at both ends, at one end
//  with interior ones, and interior only, and the inversion must return the
//  atoms to 1e-14.
void testBoundaryOfTheUnitInterval(dictionary& dict, const string& name)
{
    Info<< "\nTesting " << name << " on the boundary of the moment space "
        << "of [0, 1]\n" << endl;

    const List<Tuple2<scalarList, scalarList>> measures
    ({
        {scalarList({0.7, 0.3}), scalarList({0, 1})},
        {scalarList({0.7, 0.3}), scalarList({0, 0.6})},
        {scalarList({0.7, 0.3}), scalarList({0.4, 1})},
        {scalarList({0.5, 0.3, 0.2}), scalarList({0, 0.5, 1})},
        {scalarList({0.5, 0.3, 0.2}), scalarList({0, 0.3, 0.8})},
        {scalarList({0.5, 0.3, 0.2}), scalarList({0.3, 0.8, 1})},
        {scalarList({0.7, 0.3}), scalarList({0.2, 0.7})}
    });

    for (const auto& measure : measures)
    {
        scalarList expectedWeights(measure.first());
        scalarList expectedAbscissae(measure.second());

        scalarList inputMoments(6, Zero);

        forAll(inputMoments, mi)
        {
            forAll(expectedWeights, nodei)
            {
                inputMoments[mi] +=
                    expectedWeights[nodei]*pow(expectedAbscissae[nodei], mi);
            }
        }

        univariateMomentSet m
        (
            inputMoments, supportType::ZeroOne, SMALL, SMALL
        );

        testQuadrature
        (
            m,
            dict,
            expectedWeights,
            expectedAbscissae,
            name + ", atoms at " + Foam::name(expectedAbscissae[0]) + " ... "
          + Foam::name(expectedAbscissae.last())
        );
    }
}


//- Two streams that are almost pure, a mixture fraction of 1e-6 and of
//  1 - 1e-6, have a second canonical moment within 4e-6 of one. With the
//  default boundaryTolerance (1e-12) they are not on the boundary of the
//  moment space at that order, and come back where they are, to 1e-9. With
//  a boundaryTolerance of 1e-4 they are taken as pure: nodes at zero and at
//  one, with the weights that keep m0 and m1, to 1e-14.
void testBoundaryTolerance()
{
    Info<< "\nTesting the boundaryTolerance entry on [0, 1]\n" << endl;

    const scalar eps = 1e-6;
    const scalarList streamWeights({0.7, 0.3});
    const scalarList streamAbscissae({eps, 1 - eps});

    scalarList inputMoments(6, Zero);

    forAll(inputMoments, mi)
    {
        forAll(streamWeights, nodei)
        {
            inputMoments[mi] +=
                streamWeights[nodei]*pow(streamAbscissae[nodei], mi);
        }
    }

    for (const scalar tolerance : {scalar(-1), scalar(1e-4)})
    {
        const bool named = tolerance > 0;

        dictionary dict
        (
            IStringStream
            (
                "univariateMomentInversion Gauss;"
              + string
                (
                    named
                  ? " boundaryTolerance " + Foam::name(tolerance) + ";"
                  : ""
                )
            )()
        );

        autoPtr<univariateMomentInversion> inversion
        (
            univariateMomentInversion::New(dict)
        );

        univariateMomentSet m
        (
            inputMoments, supportType::ZeroOne, SMALL, SMALL
        );

        inversion().invert(m);

        const scalarList& weights(inversion().weights());
        const scalarList& abscissae(inversion().abscissae());

        Info<< "  boundaryTolerance " << inversion().boundaryTolerance()
            << ": weights " << weights << ", abscissae " << abscissae
            << endl;

        bool ok = (inversion().nNodes() == 2);

        if (ok && named)
        {
            // Pure streams, with the mass and the mean of the moments
            ok =
                mag(abscissae[0]) < 1e-14
             && mag(abscissae[1] - 1) < 1e-14
             && mag(weights[0] + weights[1] - inputMoments[0]) < 1e-14
             && mag(weights[1] - inputMoments[1]) < 1e-14;
        }
        else if (ok)
        {
            // The streams where they are. The inversion of two nodes this
            // close to the ends of the interval keeps about nine digits.
            ok =
                mag(abscissae[0] - eps) < 1e-9
             && mag(abscissae[1] - (1 - eps)) < 1e-9
             && mag(weights[0] - 0.7) < 1e-9
             && mag(weights[1] - 0.3) < 1e-9;
        }

        if (!ok)
        {
            FatalErrorInFunction
                << "The quadrature of two almost pure streams is not the "
                << "one the boundaryTolerance asks for." << nl
                << "    boundaryTolerance: "
                << inversion().boundaryTolerance() << nl
                << "    Weights: " << weights << nl
                << "    Abscissae: " << abscissae << nl
                << exit(FatalError);
        }
    }

    Info<< endl;
}


//- Moments on [0, 1] that no measure has: a canonical moment beyond an end
//  of the interval, which transport or a source term gives a cell that is
//  filling or emptying. The inversion returns the measure of the moments
//  below the one beyond, and flags the set (boundaryBeyond).
//
//  Two pure streams, of weights 0.7 at zero and 0.3 at one, have m_k = 0.3
//  for every k > 0 and p_2 = 1, on the boundary. Raising m_2 above m_1 asks
//  for more spread than the unit interval allows, p_2 > 1; lowering m_2
//  below m_1^2 asks for a negative variance, p_2 < 0. For each set, the
//  moment set and the inversion must agree on the flag, the boundary order
//  (2) and the end, and the quadrature must have the expected number of
//  nodes and reproduce m0 and m1 to 1e-14.
//- The tolerance on zeta_k over the mean, on R+
void testZetaTolerance(const dictionary& gaussDict)
{
    Info<< "\nTesting zetaTolerance on R+\n" << endl;

    auto invert = [&]
    (
        const scalarList& moments,
        const scalar tolerance,
        scalarList& weights,
        scalarList& abscissae
    )
    {
        dictionary dict(gaussDict);
        dict.set("zetaTolerance", tolerance);

        autoPtr<univariateMomentInversion> inversion
        (
            univariateMomentInversion::New(dict, 3)
        );

        univariateMomentSet m(moments, supportType::RPlus, SMALL, 0.0, 0);

        inversion().invert(m);

        weights = inversion().weights();
        abscissae = inversion().abscissae();

        return inversion().nNodes();
    };

    auto momentsOf = []
    (
        const scalarList& weights,
        const scalarList& abscissae,
        const label nMoments
    )
    {
        scalarList moments(nMoments, Zero);

        forAll(moments, k)
        {
            forAll(weights, i)
            {
                moments[k] += weights[i]*pow(abscissae[i], k);
            }
        }

        return moments;
    };

    scalarList w;
    scalarList x;

    // One size, its moments those of round-off: m_k = m_0 mean^k but for
    // the last digits. Without the tolerance the zeta_k of round-off count,
    // and at the first scale the inversion returns more than one node; at
    // the second, the mass of a bubble of 2 mm in kilograms, round-off
    // happens to leave one. With the tolerance it is one at any scale.
    for (const scalar scale : {1.0, 5.9e-9})
    {
        const scalarList unscaled
        ({
            1.0000000019725894, 1.0100000019923152, 1.0201000020122384,
            1.0303015020323618, 1.040606028719355,  1.0510151359381159
        });

        scalarList oneSize(unscaled);

        forAll(oneSize, k)
        {
            oneSize[k] *= pow(scale, k);
        }

        const scalar mean = oneSize[1]/oneSize[0];

        const label nWithout = invert(oneSize, 0, w, x);
        const label nWith = invert(oneSize, 1e-9, w, x);

        Info<< "  one size, mean " << mean << ": " << nWithout
            << " nodes without the tolerance, " << nWith << " with 1e-9"
            << endl;

        if
        (
            (scale == 1.0 && nWithout < 2)
         || nWith != 1
         || mag(w[0] - oneSize[0]) > 1e-12*oneSize[0]
         || mag(x[0] - mean) > 1e-12*mean
        )
        {
            FatalErrorInFunction
                << "A population of one size does not come back as one "
                << "node at its mean with zetaTolerance = 1e-9." << nl
                << "    Scale of the abscissa: " << scale << nl
                << "    Nodes without the tolerance: " << nWithout << nl
                << "    Nodes with it: " << nWith << nl
                << "    Weights: " << w << nl
                << "    Abscissae: " << x << nl
                << exit(FatalError);
        }
    }

    // Two sizes, the second a thousandth of the first by number: their six
    // moments are those of two nodes, a third being of round-off
    {
        const scalarList wTwo({0.999, 0.001});
        const scalarList xTwo({1.0, 3.375});
        const scalarList twoSizes(momentsOf(wTwo, xTwo, 6));

        const label nNodes = invert(twoSizes, 1e-9, w, x);

        Info<< "  two sizes: " << nNodes << " nodes with 1e-9, weights "
            << w << ", abscissae " << x << endl;

        if (nNodes != 2)
        {
            FatalErrorInFunction
                << "Two sizes do not come back as two nodes with "
                << "zetaTolerance = 1e-9." << nl
                << "    Nodes: " << nNodes << nl
                << exit(FatalError);
        }

        forAll(wTwo, i)
        {
            if
            (
                mag(w[i] - wTwo[i]) > 1e-9
             || mag(x[i] - xTwo[i]) > 1e-6
            )
            {
                FatalErrorInFunction
                    << "The two nodes are not those of the two sizes." << nl
                    << "    Weights: " << w << ", expected " << wTwo << nl
                    << "    Abscissae: " << x << ", expected " << xTwo << nl
                    << exit(FatalError);
            }
        }

        // zeta_1 over the mean is the variance over the square of the
        // mean, 5.6e-3 here: a tolerance above it takes the two sizes for
        // one, at their mean, a tolerance below it does not
        const scalar mean = twoSizes[1]/twoSizes[0];
        const scalar cv2 =
            (twoSizes[2]/twoSizes[0] - sqr(mean))/sqr(mean);

        const label nBelow = invert(twoSizes, 0.5*cv2, w, x);
        const label nAbove = invert(twoSizes, 2*cv2, w, x);

        Info<< "  variance over the square of the mean " << cv2 << ": "
            << nBelow << " nodes with half of it as tolerance, " << nAbove
            << " with twice" << endl;

        if
        (
            nBelow != 2
         || nAbove != 1
         || mag(w[0] - twoSizes[0]) > 1e-12
         || mag(x[0] - mean) > 1e-12*mean
        )
        {
            FatalErrorInFunction
                << "The second size is not a node of its own exactly where "
                << "the variance over the square of the mean exceeds "
                << "zetaTolerance." << nl
                << "    Nodes with half of it: " << nBelow << nl
                << "    Nodes with twice: " << nAbove << nl
                << exit(FatalError);
        }
    }

    Info<< "OK" << endl;
}


void testBeyondTheUnitInterval()
{
    Info<< "\nTesting moments beyond the moment space of [0, 1]\n" << endl;

    const scalar m1 = 0.3;

    struct Set
    {
        string name;
        scalar m2;
        bool beyond;
        bool atOne;
        label nNodes;
    };

    const List<Set> sets
    ({
        {"two pure streams", m1, false, true, 2},
        {"a variance above the interval", m1*(1.0 + 1e-6), true, true, 2},
        {"a negative variance", sqr(m1)*(1.0 - 1e-6), true, false, 1}
    });

    for (const Set& set : sets)
    {
        scalarList inputMoments(6, m1);
        inputMoments[0] = 1;
        inputMoments[2] = set.m2;

        dictionary dict
        (
            IStringStream("univariateMomentInversion Gauss;")()
        );

        autoPtr<univariateMomentInversion> inversion
        (
            univariateMomentInversion::New(dict)
        );

        univariateMomentSet m
        (
            inputMoments, supportType::ZeroOne, SMALL, SMALL
        );

        inversion().invert(m);

        const scalarList& weights(inversion().weights());
        const scalarList& abscissae(inversion().abscissae());

        Info<< "  " << set.name.c_str() << ": beyond the moment space "
            << inversion().boundaryBeyond() << ", canonical moment of order "
            << m.boundaryOrder() << " at "
            << (m.boundaryAtOne() ? "one" : "zero") << nl
            << "    weights " << weights << ", abscissae " << abscissae
            << endl;

        // The moment set and the inversion say the same thing
        if
        (
            m.boundaryBeyond() != set.beyond
         || inversion().boundaryBeyond() != set.beyond
         || m.boundaryOrder() != 2
         || m.boundaryAtOne() != set.atOne
        )
        {
            FatalErrorInFunction
                << "The moment set is not classified as it should be." << nl
                << "    Moments: " << inputMoments << nl
                << "    Beyond the moment space: " << m.boundaryBeyond()
                << ", expected " << set.beyond << nl
                << "    Order of the canonical moment at an end: "
                << m.boundaryOrder() << ", expected 2" << nl
                << "    At one: " << m.boundaryAtOne() << ", expected "
                << set.atOne << nl
                << exit(FatalError);
        }

        // The quadrature is the measure of the moments below the one that
        // no measure has: the moments of order zero and one, here, which it
        // keeps, while the second is taken to the end of the interval
        if (weights.size() != set.nNodes)
        {
            FatalErrorInFunction
                << "The measure of the moments below the one that is beyond "
                << "the moment space does not have the nodes it should." << nl
                << "    Number of nodes: " << weights.size()
                << ", expected " << set.nNodes << nl
                << exit(FatalError);
        }

        for (label mi = 0; mi < 2; mi++)
        {
            scalar momentFromQuadrature = 0;

            forAll(weights, nodei)
            {
                momentFromQuadrature +=
                    weights[nodei]*pow(abscissae[nodei], mi);
            }

            if (mag(momentFromQuadrature - inputMoments[mi]) > 1e-14)
            {
                FatalErrorInFunction
                    << "The quadrature does not reproduce the moments below "
                    << "the one that is beyond the moment space." << nl
                    << "    Moment order: " << mi << nl
                    << "    Moment from quadrature: " << momentFromQuadrature
                    << ", expected " << inputMoments[mi] << nl
                    << exit(FatalError);
            }
        }
    }

    // A cell of one stream with a trace of the other, as transport leaves
    // ahead of a front. The third canonical moment is the ratio of two
    // numbers of 1e-34 and comes out at -0.07, beyond its end, while the
    // third moment exceeds the bound the lower ones set by 1e-35 only. The
    // set must be on the boundary at order three, with an excess below
    // 1e-30, and not counted as beyond the moment space.
    {
        const scalarList traceMoments
        ({
            0.9999999997136946,
            4.655222689886193e-34,
            3.741793105503321e-34,
            2.953627231788662e-34
        });

        // smallZeta is zero, its default: a positive one ends the set at
        // its first zeta_k
        univariateMomentSet m
        (
            traceMoments, supportType::ZeroOne, SMALL, 0
        );

        Info<< "  a trace of a second stream: canonical moments "
            << m.canonicalMoments() << ", moment of order "
            << m.boundaryOrder() << " outside its interval by "
            << m.boundaryExcess() << endl;

        if
        (
            m.boundaryOrder() != 3
         || m.canonicalMoments()[2] > -1e-3
         || m.boundaryBeyond()
         || m.boundaryExcess() > 1e-30
        )
        {
            FatalErrorInFunction
                << "A trace of a second stream is taken for a moment set "
                << "beyond the moment space." << nl
                << "    Canonical moments: " << m.canonicalMoments() << nl
                << "    Beyond: " << m.boundaryBeyond() << ", by "
                << m.boundaryExcess() << nl
                << exit(FatalError);
        }
    }

    Info<< endl;
}


//- One GQMOM inversion inverts the cells of a mesh one after the other, so
//  its result for a cell must not depend on the cells before it. Two
//  streams that mix give cells on the boundary of the moment space of
//  [0, 1], atoms at zero and at one, beside interior cells. The inversion
//  of an interior set after a boundary one must equal, to 1e-14, that of a
//  fresh object. A set realizable to order zero only, an atom at one that
//  round-off puts beyond it, must give at least one node, inside [0, 1],
//  carrying m0 to 1e-14.
void testGQMOMAfterTheBoundary(dictionary& dict)
{
    Info<< "\nTesting that a GQMOM inversion does not depend on the sets it "
        << "inverted before\n" << endl;

    const label nMoments = 6;
    const label nAdditional = 1;
    const label nMaxNodes = nMoments/2 + nAdditional;

    auto momentsOf = [&](const scalarList& w, const scalarList& x)
    {
        scalarList m(nMoments, Zero);

        forAll(m, mi)
        {
            forAll(w, nodei)
            {
                m[mi] += w[nodei]*Foam::pow(x[nodei], mi);
            }
        }

        return m;
    };

    // The six moments of half a beta(3, 2) distribution
    const scalarList interior
    ({
        1.0/2.0, 3.0/10.0, 1.0/5.0, 1.0/7.0, 3.0/28.0, 1.0/12.0
    });

    const scalarList boundary
    (
        momentsOf(scalarList({0.7, 0.3}), scalarList({0, 1}))
    );

    // An atom at one whose first moment round-off put 1e-10 beyond it
    scalarList beyond(nMoments, 1.0);
    beyond[1] = 1.0 + 1e-10;

    auto newSet = [&](const scalarList& m)
    {
        return univariateMomentSet
        (
            m, supportType::ZeroOne, SMALL, SMALL, nAdditional
        );
    };

    // What a fresh inversion gives for the interior set
    autoPtr<univariateMomentInversion> fresh
    (
        univariateMomentInversion::New(dict, nMaxNodes)
    );

    univariateMomentSet mFresh(newSet(interior));
    fresh().invert(mFresh);

    scalarList expectedWeights(fresh().weights());
    scalarList expectedAbscissae(fresh().abscissae());
    const label nExpected = fresh().nNodes();

    expectedWeights.setSize(nExpected);
    expectedAbscissae.setSize(nExpected);

    autoPtr<univariateMomentInversion> inversion
    (
        univariateMomentInversion::New(dict, nMaxNodes)
    );

    univariateMomentSet mBoundary(newSet(boundary));
    inversion().invert(mBoundary);

    univariateMomentSet mInterior(newSet(interior));
    inversion().invert(mInterior);

    if (inversion().nNodes() != nExpected)
    {
        FatalErrorInFunction
            << "After a set on the boundary of the moment space GQMOM gives "
            << inversion().nNodes() << " nodes to an interior set, for which "
            << "a fresh inversion gives " << nExpected << "." << nl
            << exit(FatalError);
    }

    scalarList weights(inversion().weights());
    scalarList abscissae(inversion().abscissae());

    weights.setSize(nExpected);
    abscissae.setSize(nExpected);

    compareQuadrature
    (
        expectedWeights, weights, expectedAbscissae, abscissae, 1e-14
    );

    // The set beyond the interval at order one, after both
    univariateMomentSet mBeyond(newSet(beyond));
    inversion().invert(mBeyond);

    scalar w = 0;
    bool inside = true;

    for (label nodei = 0; nodei < inversion().nNodes(); nodei++)
    {
        w += inversion().weights()[nodei];

        const scalar x = inversion().abscissae()[nodei];

        inside = inside && x >= 0 && x <= 1;
    }

    Info<< "  Atom beyond one: " << inversion().nNodes() << " nodes, "
        << "weight " << w << endl;

    if (inversion().nNodes() < 1 || mag(w - beyond[0]) > 1e-14 || !inside)
    {
        FatalErrorInFunction
            << "A set realizable to order zero only does not give a node "
            << "that carries its zero-order moment inside [0, 1]." << nl
            << "    Nodes: " << inversion().nNodes() << nl
            << "    Total weight: " << w << nl
            << exit(FatalError);
    }

    Info<< "\nThe inversion does not depend on the sets before it.\n" << endl;
}


//- An odd number of moments, 2k + 1, on [0, 1] with p_2k at one or beyond:
//  the measure of the set has k + 1 nodes, at both ends, which a Gauss
//  quadrature of k nodes does not hold. Gauss, and GQMOM with no additional
//  node, return the k nodes of their ordinary path, which keep the moments
//  of order 0 to 2k - 1 to 1e-12. The inversion reports a moment beyond its
//  bound as the moment set does: for the sets with the last moment beyond
//  it and not for those with it at one. Gauss-Radau, which holds k + 1
//  nodes, keeps the measure of the set: the nodes at both ends.
void testOddMomentCountOnTheBoundary()
{
    Info<< "\nTesting an odd number of moments on the boundary of [0, 1]\n"
        << endl;

    // Three moments of two pure streams, and five of atoms at 0, 0.5 and 1
    scalarList streams({1.0, 0.3, 0.3});

    scalarList atoms(5, Zero);
    {
        const scalarList w({0.3, 0.5, 0.2});
        const scalarList x({0.0, 0.5, 1.0});

        forAll(atoms, mi)
        {
            forAll(w, nodei)
            {
                atoms[mi] += w[nodei]*pow(x[nodei], mi);
            }
        }
    }

    // The same sets with the last moment beyond its bound
    scalarList streamsBeyond(streams);
    streamsBeyond.last() *= 1.0 + 1e-6;

    scalarList atomsBeyond(atoms);
    atomsBeyond.last() *= 1.0 + 1e-6;

    const List<scalarList> sets({streams, streamsBeyond, atoms, atomsBeyond});
    const boolList beyond({false, true, false, true});
    const wordList types({"Gauss", "GQMOM"});

    forAll(sets, seti)
    {
        const scalarList& inputMoments = sets[seti];
        const label k = inputMoments.size()/2;

        for (const word& type : types)
        {
            dictionary dict
            (
                IStringStream("univariateMomentInversion " + type + ";")()
            );

            autoPtr<univariateMomentInversion> inversion
            (
                univariateMomentInversion::New(dict, k)
            );

            univariateMomentSet m
            (
                inputMoments, supportType::ZeroOne, SMALL, SMALL
            );

            inversion().invert(m);

            const scalarList& weights(inversion().weights());
            const scalarList& abscissae(inversion().abscissae());

            Info<< "  " << type << ", moments " << inputMoments << nl
                << "    weights " << weights << ", abscissae " << abscissae
                << ", beyond " << inversion().boundaryBeyond() << endl;

            if
            (
                weights.size() != k
             || inversion().boundaryBeyond() != m.boundaryBeyond()
             || inversion().boundaryBeyond() != beyond[seti]
             || (beyond[seti] && inversion().boundaryExcess() < 1e-8)
            )
            {
                FatalErrorInFunction
                    << type << " returned " << weights.size()
                    << " nodes, expected " << k << ", or does not report "
                    << "the moment beyond its bound as the moment set does"
                    << nl << "    Moments: " << inputMoments << nl
                    << "    Beyond: " << inversion().boundaryBeyond()
                    << ", expected " << beyond[seti] << nl
                    << exit(FatalError);
            }

            for (label mi = 0; mi < 2*k; mi++)
            {
                scalar moment = 0;

                forAll(weights, nodei)
                {
                    moment += weights[nodei]*pow(abscissae[nodei], mi);
                }

                if (mag(moment - inputMoments[mi]) > 1e-12)
                {
                    FatalErrorInFunction
                        << type << " does not keep the moment of order "
                        << mi << ": " << moment << ", expected "
                        << inputMoments[mi] << nl
                        << "    Moments: " << inputMoments << nl
                        << exit(FatalError);
                }
            }
        }

        // Gauss-Radau holds k + 1 nodes and keeps the measure at both ends
        {
            const scalarList expectedWeights
            (
                k == 1 ? scalarList({0.7, 0.3}) : scalarList({0.3, 0.5, 0.2})
            );
            const scalarList expectedAbscissae
            (
                k == 1 ? scalarList({0.0, 1.0}) : scalarList({0.0, 0.5, 1.0})
            );

            dictionary dict
            (
                IStringStream("univariateMomentInversion GaussRadau;")()
            );

            autoPtr<univariateMomentInversion> inversion
            (
                univariateMomentInversion::New(dict)
            );

            univariateMomentSet m
            (
                inputMoments, supportType::ZeroOne, SMALL, SMALL
            );

            inversion().invert(m);

            const scalarList& weights(inversion().weights());
            const scalarList& abscissae(inversion().abscissae());

            Info<< "  GaussRadau, moments " << inputMoments << nl
                << "    weights " << weights << ", abscissae " << abscissae
                << endl;

            bool measure = (weights.size() == k + 1);

            for (label nodei = 0; measure && nodei < k + 1; nodei++)
            {
                measure =
                    mag(abscissae[nodei] - expectedAbscissae[nodei]) < 1e-10
                 && mag(weights[nodei] - expectedWeights[nodei]) < 1e-10;
            }

            if (!measure)
            {
                FatalErrorInFunction
                    << "Gauss-Radau does not return the measure at both ends"
                    << nl << "    Moments: " << inputMoments << nl
                    << exit(FatalError);
            }
        }
    }
}


int main(int argc, char *argv[])
{
    Info<< setprecision(16);

    Info<< "Testing univariateMomentInversion\n" << endl;
    Info<< "---------------------------------\n" << endl;

    Info<< "Reading quadraturePropertiesGauss\n" << endl;

    dictionary quadraturePropertiesGauss
    (
        IFstream("quadraturePropertiesGauss")()
    );

    Info<< "Reading quadraturePropertiesRadau\n" << endl;

    dictionary quadraturePropertiesRadau
    (
        IFstream("quadraturePropertiesRadau")()
    );

    Info<< "Reading quadraturePropertiesLobatto\n" << endl;

    dictionary quadraturePropertiesLobatto
    (
        IFstream("quadraturePropertiesLobatto")()
    );

    dictionary quadraturePropertiesGQMOM
    (
        IFstream("quadraturePropertiesGQMOM")()
    );

    // The tabulated quadratures, compared to 1e-14 but where stated
    // otherwise. Test 1 - m = (1, 1, 1, 1), a Dirac delta at one: one node
    // of unit weight at one
    scalarList inputMoments1(4, 1.0);

    univariateMomentSet mGaussTest1
    (
        inputMoments1, supportType::RPlus, SMALL, SMALL
    );

    scalarList expectedWeightsTest1(1, 1.0);
    scalarList expectedAbscissaeTest1(1, 1.0);

    testQuadrature
    (
        mGaussTest1,
        quadraturePropertiesGauss,
        expectedWeightsTest1,
        expectedAbscissaeTest1,
        "Gauss"
    );

    // Test 2 - Gauss, ten moments of the uniform distribution on [0, 1],
    // m_k = 1/(k + 1). The expected values are those of the library, the
    // five-point Gauss-Legendre rule on [0, 1] to within 1e-12
    scalarList inputMoments2(10);

    for (label mi = 1; mi < inputMoments2.size() + 1; mi++)
    {
        inputMoments2[mi - 1] = 1.0/scalar(mi);
    }

    univariateMomentSet mGaussTest2
    (
        inputMoments2, supportType::RPlus, SMALL, SMALL
    );

    scalarList expectedWeightsTest2(5);

    expectedWeightsTest2[0] = 0.1184634425280107;
    expectedWeightsTest2[1] = 0.2393143352499202;
    expectedWeightsTest2[2] = 0.2844444444446074;
    expectedWeightsTest2[3] = 0.2393143352495329;
    expectedWeightsTest2[4] = 0.1184634425279286;

    scalarList expectedAbscissaeTest2(5);

    expectedAbscissaeTest2[0] = 0.04691007703061419;
    expectedAbscissaeTest2[1] = 0.2307653449471704;
    expectedAbscissaeTest2[2] = 0.5000000000002638;
    expectedAbscissaeTest2[3] = 0.7692346550530993;
    expectedAbscissaeTest2[4] = 0.9530899229694018;

    testQuadrature
    (
        mGaussTest2,
        quadraturePropertiesGauss,
        expectedWeightsTest2,
        expectedAbscissaeTest2,
        "Gauss"
    );

    // Test 3 - Gauss-Radau, eleven moments of the uniform distribution on
    // [0, 1], six nodes, one fixed at zero. The expected values are those of
    // the library, the Gauss-Radau rule on [0, 1] to within 1e-11
    scalarList inputMoments3(11);

    for (label mi = 1; mi < inputMoments3.size() + 1; mi++)
    {
        inputMoments3[mi - 1] = 1.0/scalar(mi);
    }

    univariateMomentSet mGaussTest3
    (
        inputMoments3, supportType::RPlus, SMALL, SMALL, 1
    );

    scalarList expectedWeightsTest3(6);

    expectedWeightsTest3[0] = 0.02777777777722189;
    expectedWeightsTest3[1] = 0.1598203766073751;
    expectedWeightsTest3[2] = 0.2426935942324191;
    expectedWeightsTest3[3] = 0.2604633915958309;
    expectedWeightsTest3[4] = 0.2084506671586522;
    expectedWeightsTest3[5] = 0.1007941926285008;

    scalarList expectedAbscissaeTest3(6);

    expectedAbscissaeTest3[0] = 0.0;
    expectedAbscissaeTest3[1] = 0.09853508579692917;
    expectedAbscissaeTest3[2] = 0.30453572664167;
    expectedAbscissaeTest3[3] = 0.562025189747392;
    expectedAbscissaeTest3[4] = 0.8019865821232577;
    expectedAbscissaeTest3[5] = 0.9601901429478156;

    testQuadrature
    (
        mGaussTest3,
        quadraturePropertiesRadau,
        expectedWeightsTest3,
        expectedAbscissaeTest3,
        "Gauss-Radau"
    );

    // Test 4 - Gauss-Lobatto, twelve moments of the uniform distribution on
    // [0, 1], seven nodes, two fixed at zero and one. The expected values are
    // those of the library, the Gauss-Lobatto rule on [0, 1] to within 1e-10
    scalarList inputMoments4(12);

    for (label mi = 1; mi < inputMoments4.size() + 1; mi++)
    {
        inputMoments4[mi - 1] = 1.0/scalar(mi);
    }

    univariateMomentSet mGaussTest4
    (
        inputMoments4, supportType::RPlus, SMALL, SMALL, 2
    );

    scalarList expectedWeightsTest4(7);

    expectedWeightsTest4[0] = 0.02380952380528316;
    expectedWeightsTest4[1] = 0.1384130236614941;
    expectedWeightsTest4[2] = 0.215872690592007;
    expectedWeightsTest4[3] = 0.2438095238141702;
    expectedWeightsTest4[4] = 0.2158726906203832;
    expectedWeightsTest4[5] = 0.1384130236945297;
    expectedWeightsTest4[6] = 0.02380952381213262;

    scalarList expectedAbscissaeTest4(7);

    expectedAbscissaeTest4[0] = 0.0;
    expectedAbscissaeTest4[1] = 0.08488805184722899;
    expectedAbscissaeTest4[2] = 0.2655756032333322;
    expectedAbscissaeTest4[3] = 0.499999999964492;
    expectedAbscissaeTest4[4] = 0.734424396710906;
    expectedAbscissaeTest4[5] = 0.9151119481304069;
    expectedAbscissaeTest4[6] = 1.0;

    testQuadrature
    (
        mGaussTest4,
        quadraturePropertiesLobatto,
        expectedWeightsTest4,
        expectedAbscissaeTest4,
        "Gauss-Lobatto"
    );

    // Test 5 - GQMOM on R, ten moments of the standard normal distribution
    // continued with the Gaussian closure to ten nodes: the expected values
    // are the ten-point Gauss-Hermite rule of that distribution, to 1e-14
    scalarList inputMoments5(10);

    inputMoments5[0] = 1.0;
    inputMoments5[1] = 0.0;
    inputMoments5[2] = 1.0;
    inputMoments5[3] = 0.0;
    inputMoments5[4] = 3.0;
    inputMoments5[5] = 0.0;
    inputMoments5[6] = 15.0;
    inputMoments5[7] = 0.0;
    inputMoments5[8] = 105.0;
    inputMoments5[9] = 0.0;
    univariateMomentSet mGaussTest5
    (
        inputMoments5, supportType::R, SMALL, SMALL, 5
    );

    scalarList expectedWeightsTest5(10, 0);

    expectedWeightsTest5[0] = 4.310652630718267e-06;
    expectedWeightsTest5[1] = 0.0007580709343122131;
    expectedWeightsTest5[2] = 0.01911158050077029;
    expectedWeightsTest5[3] = 0.1354837029802678;
    expectedWeightsTest5[4] = 0.3446423349320191;
    expectedWeightsTest5[5] = 0.3446423349320191;
    expectedWeightsTest5[6] = 0.1354837029802678;
    expectedWeightsTest5[7] = 0.01911158050077032;
    expectedWeightsTest5[8] = 0.0007580709343122137;
    expectedWeightsTest5[9] = 4.310652630718305e-06;

    scalarList expectedAbscissaeTest5(10, 0);

    expectedAbscissaeTest5[0] = -4.859462828332314;
    expectedAbscissaeTest5[1] = -3.581823483551925;
    expectedAbscissaeTest5[2] = -2.484325841638955;
    expectedAbscissaeTest5[3] = -1.465989094391158;
    expectedAbscissaeTest5[4] = -0.4849357075154974;
    expectedAbscissaeTest5[5] = 0.4849357075154979;
    expectedAbscissaeTest5[6] = 1.465989094391158;
    expectedAbscissaeTest5[7] = 2.484325841638951;
    expectedAbscissaeTest5[8] = 3.581823483551929;
    expectedAbscissaeTest5[9] = 4.85946282833231;

    testQuadrature
    (
        mGaussTest5,
        quadraturePropertiesGQMOM,
        expectedWeightsTest5,
        expectedAbscissaeTest5,
        "GQMOM",
        10
    );


    // Test 6 - GQMOM on R+, ten moments of the uniform distribution on
    // [0, 1] continued with the gamma closure. There is no distribution to
    // compare with here: the values are those of the library, which an
    // independent implementation of the closure reproduces within 1e-13
    scalarList inputMoments6(10);

    for (label mi = 1; mi < inputMoments6.size() + 1; mi++)
    {
        inputMoments6[mi - 1] = 1.0/scalar(mi);
    }

    univariateMomentSet mGaussTest6
    (
        inputMoments6, supportType::RPlus, SMALL, SMALL, 5
    );

    scalarList expectedWeightsTest6(10, 0);

    expectedWeightsTest6[0] = 0.03574921508537977;
    expectedWeightsTest6[1] = 0.09764650480516522;
    expectedWeightsTest6[2] = 0.1335134824107895;
    expectedWeightsTest6[3] = 0.1711684758894725;
    expectedWeightsTest6[4] = 0.1739860954488611;
    expectedWeightsTest6[5] = 0.1846183515715966;
    expectedWeightsTest6[6] = 0.1258528258568286;
    expectedWeightsTest6[7] = 0.07737017771086979;
    expectedWeightsTest6[8] = 9.485835768519413e-05;
    expectedWeightsTest6[9] = 1.286335127130966e-08;

    scalarList expectedAbscissaeTest6(10, 0);

    expectedAbscissaeTest6[0] = 0.01173191370526111;
    expectedAbscissaeTest6[1] = 0.08158521262637455;
    expectedAbscissaeTest6[2] = 0.19579690748922;
    expectedAbscissaeTest6[3] = 0.3519887349879595;
    expectedAbscissaeTest6[4] = 0.5232910050784757;
    expectedAbscissaeTest6[5] = 0.7063902877127978;
    expectedAbscissaeTest6[6] = 0.8652881472160519;
    expectedAbscissaeTest6[7] = 0.9662037783685198;
    expectedAbscissaeTest6[8] = 1.168841180426465;
    expectedAbscissaeTest6[9] = 1.557454260967021;

    testQuadrature
    (
        mGaussTest6,
        quadraturePropertiesGQMOM,
        expectedWeightsTest6,
        expectedAbscissaeTest6,
        "GQMOM",
        10
    );

    // Test 7 - GQMOM on [0, 1], ten moments of half a beta(3, 2)
    // distribution. The beta closure continues the canonical moments of a
    // beta distribution with its own, so the ten nodes have to be the
    // Gauss-Jacobi quadrature of the distribution, which is what the
    // expected values are: the roots of its orthogonal polynomial of degree
    // ten and their weights, found in 50-digit arithmetic. The tolerance is
    // 1e-10, the round-off of the inversion of the ten moments.
    scalarList inputMoments7(10);

    inputMoments7[0] = 1.0/2.0;
    inputMoments7[1] = 3.0/10.0;
    inputMoments7[2] = 1.0/5.0;
    inputMoments7[3] = 1.0/7.0;
    inputMoments7[4] = 3.0/28.0;
    inputMoments7[5] = 1.0/12.0;
    inputMoments7[6] = 1.0/15.0;
    inputMoments7[7] = 3.0/55.0;
    inputMoments7[8] = 1.0/22.0;
    inputMoments7[9] = 1.0/26.0;

    univariateMomentSet mGaussTest7
    (
        inputMoments7, supportType::ZeroOne, SMALL, SMALL, 5
    );

    scalarList expectedWeightsTest7(10, 0);

    expectedWeightsTest7[0] = 0.00068702139102659208;
    expectedWeightsTest7[1] = 0.0064586770258096169;
    expectedWeightsTest7[2] = 0.024345252568145796;
    expectedWeightsTest7[3] = 0.056039175927690692;
    expectedWeightsTest7[4] = 0.09124606902902116;
    expectedWeightsTest7[5] = 0.11138498147045331;
    expectedWeightsTest7[6] = 0.10302860406764124;
    expectedWeightsTest7[7] = 0.069784170667645445;
    expectedWeightsTest7[8] = 0.030879685378606001;
    expectedWeightsTest7[9] = 0.0061463624739601487;

    scalarList expectedAbscissaeTest7(10, 0);

    expectedAbscissaeTest7[0] = 0.045250819584869484;
    expectedAbscissaeTest7[1] = 0.11844557799902641;
    expectedAbscissaeTest7[2] = 0.21738337124495932;
    expectedAbscissaeTest7[3] = 0.33538225149794593;
    expectedAbscissaeTest7[4] = 0.46441332586337908;
    expectedAbscissaeTest7[5] = 0.59568735822134655;
    expectedAbscissaeTest7[6] = 0.72025977492520121;
    expectedAbscissaeTest7[7] = 0.82964157493925428;
    expectedAbscissaeTest7[8] = 0.91637761443392429;
    expectedAbscissaeTest7[9] = 0.97454963563791952;

    testQuadrature
    (
        mGaussTest7,
        quadraturePropertiesGQMOM,
        expectedWeightsTest7,
        expectedAbscissaeTest7,
        "GQMOM",
        10,
        1e-10
    );

    // Test 8 - GQMOM on R+, six moments of a size distribution continued
    // with the gamma closure to ten nodes. As in test 6, the values are
    // those of the library, which an independent implementation of the
    // closure reproduces within 1e-13
    scalarList inputMoments8(6);

    inputMoments8[0] = 1.0;
    inputMoments8[1] = 1.13;
    inputMoments8[2] = 1.294;
    inputMoments8[3] = 1.5;
    inputMoments8[4] = 1.760;
    inputMoments8[5] = 2.090237;

    univariateMomentSet mGaussTest8
    (
        inputMoments8, supportType::RPlus, SMALL, SMALL, 7
    );

    scalarList expectedWeightsTest8(10, 0);

    expectedWeightsTest8[0] = 0.0001145883267614276;
    expectedWeightsTest8[1] = 0.0005787834611732504;
    expectedWeightsTest8[2] = 0.001257810942851072;
    expectedWeightsTest8[3] = 0.002468605049123289;
    expectedWeightsTest8[4] = 0.006133629917009222;
    expectedWeightsTest8[5] = 0.04525029932978637;
    expectedWeightsTest8[6] = 0.6772160600741152;
    expectedWeightsTest8[7] = 0.01487128917248305;
    expectedWeightsTest8[8] = 0.2521057336899993;
    expectedWeightsTest8[9] = 3.200036698790736e-06;

    scalarList expectedAbscissaeTest8(10, 0);

    expectedAbscissaeTest8[0] = 0.01622663939565731;
    expectedAbscissaeTest8[1] = 0.120727017195681;
    expectedAbscissaeTest8[2] = 0.2806738802943011;
    expectedAbscissaeTest8[3] = 0.4914640938694472;
    expectedAbscissaeTest8[4] = 0.7300805681269149;
    expectedAbscissaeTest8[5] = 0.971389438417085;
    expectedAbscissaeTest8[6] = 1.072903445254138;
    expectedAbscissaeTest8[7] = 1.231311738714221;
    expectedAbscissaeTest8[8] = 1.328905703996068;
    expectedAbscissaeTest8[9] = 1.534061102207788;

    testQuadrature
    (
        mGaussTest8,
        quadraturePropertiesGQMOM,
        expectedWeightsTest8,
        expectedAbscissaeTest8,
        "GQMOM",
        10
    );

    testOddMomentCountGQMOM(quadraturePropertiesGQMOM);
    testModelDistributionsGQMOM();
    testThreeRealizableMomentsGQMOM();
    testMeanAtOneGQMOM();

    testDegenerateVarianceGQMOM(quadraturePropertiesGQMOM, "gamma");
    testDegenerateVarianceGQMOM(quadraturePropertiesGQMOM, "lognormal");

    testScaleInvariance(quadraturePropertiesGauss, "Gauss");
    testScaleInvariance(quadraturePropertiesRadau, "Gauss-Radau");
    testScaleInvariance
    (
        quadraturePropertiesLobatto, "Gauss-Lobatto", 0, 0, 3.5
    );

    testLobattoRefusesAnEmptyInterval(quadraturePropertiesLobatto);
    testScaleInvariance(quadraturePropertiesGQMOM, "GQMOM", 5);

    testBoundaryTolerance();

    testZetaTolerance(quadraturePropertiesGauss);

    testBeyondTheUnitInterval();

    testOddMomentCountOnTheBoundary();

    testBoundaryOfTheUnitInterval(quadraturePropertiesGauss, "Gauss");
    testBoundaryOfTheUnitInterval(quadraturePropertiesRadau, "Gauss-Radau");
    testBoundaryOfTheUnitInterval
    (
        quadraturePropertiesLobatto, "Gauss-Lobatto"
    );

    testGQMOMAfterTheBoundary(quadraturePropertiesGQMOM);

    Info<< "\nEnd\n" << endl;

    return 0;
}


// ************************************************************************* //
