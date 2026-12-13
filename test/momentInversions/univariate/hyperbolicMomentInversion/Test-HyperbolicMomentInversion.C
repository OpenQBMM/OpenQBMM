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
    Test-HyperbolicMomentInversion

Description
    Checks the hyperbolic moment inversion (HyQMOM) on small variances.

    The variance \f$c_2 = m_2/m_0 - (m_1/m_0)^2\f$ is a difference. Where
    it is within the round-off of that difference,
    \f$c_2 \le\f$ varianceTolerance \f$m_2/m_0\f$, the population has no
    spread and its nodes are at the mean; above it the variance is kept,
    however small. Checked, with floating point exceptions trapped:

    - a variance of 1e-200 about a mean of zero, whose square underflows,
      returns its second moment;
    - a skewed set of variance 1e-14 about a mean of zero returns its
      third and fourth moments;
    - invert(c2, q, eta), on the variance and the standardised moments of
      a set, gives the nodes of invert on the set;
    - a variance of round-off, of either sign, about a mean of one gives
      every node at the mean;
    - the obsolete entry etaMin is read and not used.

    A moment of order k returned by the nodes is compared with the one set
    to a tolerance times \f$m_0 \sigma^k\f$, \f$\sigma\f$ the root mean
    square of the abscissa, the size of a moment of that order.

\*---------------------------------------------------------------------------*/

#include <limits>

#include "argList.H"
#include "IOmanip.H"
#include "dictionary.H"
#include "sigFpe.H"
#include "supportType.H"
#include "univariateMomentSet.H"
#include "hyperbolicMomentInversion.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

const scalar eps = std::numeric_limits<scalar>::epsilon();

label nChecks = 0;
label nFailed = 0;

//- Count a check and report it
void check(const bool passed, const string& what)
{
    nChecks++;

    if (!passed)
    {
        nFailed++;
    }

    Info<< "    " << (passed ? "passed" : "FAILED") << ": " << what.c_str()
        << endl;
}


//- x to the power k
scalar power(const scalar x, const label k)
{
    scalar p = 1;

    for (label i = 0; i < k; i++)
    {
        p *= x;
    }

    return p;
}


//- Moments of orders 0 to 4 of a set of nodes
scalarList moments(const UList<scalar>& w, const UList<scalar>& x)
{
    scalarList m(5, Zero);

    forAll(m, k)
    {
        forAll(w, i)
        {
            m[k] += w[i]*power(x[i], k);
        }
    }

    return m;
}


//- Three skewed nodes of total weight m0, of the mean and the variance
//  given
void skewedNodes
(
    const scalar m0,
    const scalar mean,
    const scalar variance,
    scalarField& w,
    scalarField& x
)
{
    const scalarField w0(scalarList({0.2, 0.5, 0.3}));
    const scalarField x0(scalarList({-1.3, 0.1, 1.9}));

    scalar mu = 0;
    scalar c2 = 0;

    forAll(w0, i)
    {
        mu += w0[i]*x0[i];
    }

    forAll(w0, i)
    {
        c2 += w0[i]*sqr(x0[i] - mu);
    }

    w = m0*w0;
    x.setSize(3);

    forAll(x0, i)
    {
        x[i] = mean + (x0[i] - mu)*Foam::sqrt(variance/c2);
    }
}


//- Invert the moments, and check that the nodes return the moments of the
//  orders given, each to the tolerance times m0 sigma^k
void checkMoments
(
    hyperbolicMomentInversion& inverter,
    const scalarList& m,
    const labelList& orders,
    const scalar tolerance,
    const string& what
)
{
    univariateMomentSet set(m, supportType::R, SMALL, SMALL);
    inverter.invert(set);

    const scalarList returned
    (
        moments(inverter.weights(), inverter.abscissae())
    );

    const scalar sigma = Foam::sqrt(m[2]/m[0]);

    bool passed = true;

    forAll(orders, i)
    {
        const label k = orders[i];
        const scalar scale = m[0]*power(sigma, k);
        const scalar error = mag(returned[k] - m[k]);

        Info<< "    m" << k << " = " << returned[k] << ", set " << m[k]
            << ", error/(m0 sigma^k) = " << error/max(scale, VSMALL)
            << endl;

        passed = passed && error <= tolerance*scale;
    }

    check(passed, what);
}


//- Invert the moments, and check that every node of positive weight is at
//  the mean, to the tolerance times the mean
void checkAtMean
(
    hyperbolicMomentInversion& inverter,
    const scalarList& m,
    const scalar tolerance,
    const string& what
)
{
    univariateMomentSet set(m, supportType::R, SMALL, SMALL);
    inverter.invert(set);

    const scalar mean = m[1]/m[0];

    scalar distance = 0;

    forAll(inverter.weights(), i)
    {
        Info<< "    node " << i << ": w = " << inverter.weights()[i]
            << ", x = " << inverter.abscissae()[i] << endl;

        if (inverter.weights()[i] > 0)
        {
            distance = max(distance, mag(inverter.abscissae()[i] - mean));
        }
    }

    Info<< "    largest distance of a node from the mean = " << distance
        << endl;

    check(distance <= tolerance*mag(mean), what);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    // The argument list switches the trapping of floating point exceptions
    // on, as in a solver
    argList::noBanner();
    argList::noParallel();
    argList args(argc, argv);

    Info<< setprecision(16);

    check(sigFpe::active(), "floating point exceptions are trapped");

    const dictionary dict;


    // A variance of 1e-200 about a mean of zero: its square, and so the
    // fourth moment of a Gaussian, 3e-400, underflow to zero. The variance
    // is resolved, and the set is inverted on ratios that do not form the
    // square: the second moment comes back, to round-off
    {
        Info<< nl << "Variance 1e-200, mean 0" << endl;

        hyperbolicMomentInversion inverter(dict);

        checkMoments
        (
            inverter,
            scalarList({1, 0, 1e-200, 0, 0}),
            labelList({0, 1, 2}),
            1e-12,
            "the moments of orders 0 to 2 of a variance of 1e-200"
        );
    }


    // A skewed set of variance 1e-14 about a mean of zero: the five moments
    // of three nodes, which the three nodes of the inversion reproduce
    scalarField wSmall;
    scalarField xSmall;
    skewedNodes(1.5, 0, 1e-14, wSmall, xSmall);

    const scalarList mSmall(moments(wSmall, xSmall));

    {
        Info<< nl << "Skewed set, variance 1e-14, mean 0" << endl;

        hyperbolicMomentInversion inverter(dict);

        checkMoments
        (
            inverter,
            mSmall,
            labelList({0, 1, 2, 3, 4}),
            1e-12,
            "the moments of orders 0 to 4 of a skewed set of variance 1e-14"
        );
    }


    // invert(c2, q, eta) is the inversion of a set of unit weight and zero
    // mean. It gives the nodes of invert on the set of the variance and
    // standardised moments given: on such a set to round-off, 1e-15, the
    // two doing the same arithmetic; on one of another weight and mean,
    // these taken out, to 1e-12, the round-off of the central moments the
    // set forms from the raw ones, of relative size eps (mean/sigma)^4,
    // 3e-14 here
    {
        Info<< nl << "invert(c2, q, eta) against invert on the set" << endl;

        const scalarList m0s({1, 2.5});
        const scalarList means({0, 0.7});
        const scalarList tolerances({1e-15, 1e-12});

        forAll(m0s, ci)
        {
            const scalar m0 = m0s[ci];
            const scalar mean = means[ci];

            scalarField w;
            scalarField x;
            skewedNodes(m0, mean, 0.04, w, x);

            // The standardised moments of the distribution, from its nodes
            const scalarList c(moments(w/m0, x - mean));
            const scalar q = (c[3]/c[2])/Foam::sqrt(c[2]);
            const scalar eta = (c[4]/c[2])/c[2];

            hyperbolicMomentInversion inverter(dict);

            univariateMomentSet set
            (
                moments(w, x), supportType::R, SMALL, SMALL
            );
            inverter.invert(set);

            const scalarList wSet(inverter.weights());
            const scalarList xSet(inverter.abscissae());

            inverter.invert(c[2], q, eta);

            scalar error = 0;

            forAll(wSet, i)
            {
                Info<< "    node " << i << ": w/m0 = " << wSet[i]/m0
                    << ", " << inverter.weights()[i]
                    << "; (x - mean)/sigma = "
                    << (xSet[i] - mean)/Foam::sqrt(c[2]) << ", "
                    << inverter.abscissae()[i]/Foam::sqrt(c[2]) << endl;

                error = max(error, mag(wSet[i]/m0 - inverter.weights()[i]));

                error =
                    max
                    (
                        error,
                        mag(xSet[i] - mean - inverter.abscissae()[i])
                       /Foam::sqrt(c[2])
                    );
            }

            Info<< "    largest difference = " << error << endl;

            check
            (
                error <= tolerances[ci],
                "invert(c2, q, eta) gives the nodes of the set of m0 = "
              + name(m0) + ", mean = " + name(mean)
            );
        }
    }


    // A variance of round-off, of either sign, about a mean of one: the set
    // has no spread, and every node is at the mean. An inversion that took
    // the round-off for a variance would put nodes at sqrt(eps) of the
    // mean, 1.5e-8, far beyond the tolerance of 1e-12
    {
        Info<< nl << "Variance of round-off, mean 1" << endl;

        hyperbolicMomentInversion inverter(dict);

        checkAtMean
        (
            inverter,
            scalarList({1, 1, 1 + 4*eps, 1 + 6*eps, 1 + 12*eps}),
            1e-12,
            "a positive variance of round-off about a mean of one: the "
            "nodes are at the mean"
        );

        checkAtMean
        (
            inverter,
            scalarList({1, 1, 1 - 4*eps, 1 - 6*eps, 1 - 12*eps}),
            1e-12,
            "a negative variance of round-off about a mean of one: the "
            "nodes are at the mean"
        );
    }


    // The obsolete entry etaMin is read with a warning, and not used: with
    // an etaMin of one the skewed set of variance 1e-14 would lose its
    // third and fourth moments
    {
        Info<< nl << "Obsolete entry etaMin" << endl;

        dictionary obsolete;
        obsolete.add("etaMin", 1.0);

        hyperbolicMomentInversion inverter(obsolete);

        checkMoments
        (
            inverter,
            mSmall,
            labelList({0, 1, 2, 3, 4}),
            1e-12,
            "etaMin 1 is not used"
        );
    }

    Info<< nl << nChecks - nFailed << " of " << nChecks << " checks passed"
        << nl << endl;

    if (nFailed)
    {
        FatalErrorInFunction
            << nFailed << " checks failed" << exit(FatalError);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
