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
    Test-CHyQMOMVariance

Description
    Checks the test of the variance of the CHyQMOM and CHyQMOM+ inversions.

    A direction has no spread where its variance, the difference
    \f$c = \langle u^2 \rangle - \langle u \rangle^2\f$, is within the
    round-off of that difference, \f$c \le\f$ varianceTolerance
    \f$\langle u^2 \rangle\f$, 1e-12 by default; above it the variance is
    kept, however small. The test has no unit. Checked, with floating point
    exceptions trapped:

    - an isotropic Gaussian of variance 1e-12 m2/s2 and zero mean, in three
      and two dimensions, returns its second and fourth moments; so does
      one about a mean of the order of 1e-5 m/s, whose variance is 6e-3 of
      the second moment; one of variance 1e-20 about a mean of 1 m/s,
      within the round-off, has every node at the mean;
    - a distribution of 27 nodes, skewed and correlated, with its
      velocities scaled by 1e-6 and 1e+6 returns the same weights and its
      abscissae scaled;
    - one warm direction and two cold ones, and two warm and one cold, give
      the same quadrature whichever axis is warm or cold, at three scales
      of the velocity; a cold direction, of variance exactly zero or of
      round-off of either sign about a mean far from zero, comes back as one
      node at its mean, and the round-off gives the quadrature of the exact
      zero;
    - the obsolete entry varMin is read and not used.

    A moment of order k returned by the nodes is compared with the one set
    to a tolerance times \f$m_0 s^k\f$, s the largest root mean square
    velocity of a direction: the size of a moment of that order.

\*---------------------------------------------------------------------------*/

#include <limits>

#include "argList.H"
#include "IOmanip.H"
#include "dictionary.H"
#include "sigFpe.H"
#include "DynamicList.H"
#include "mappedLists.H"
#include "supportType.H"
#include "multivariateMomentSet.H"
#include "CHyQMOMMomentInversion.H"
#include "CHyQMOMPlusMomentInversion.H"

using namespace Foam;

typedef multivariateMomentInversions::CHyQMOM CHyQMOM;
typedef multivariateMomentInversions::CHyQMOMPlus CHyQMOMPlus;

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


//- A velocity distribution of discrete nodes, in two or three dimensions
class velocityNodes
{
public:

    //- Number of velocity dimensions
    label nDims;

    //- Weights
    DynamicList<scalar> w;

    //- Velocities
    DynamicList<vector> u;


    //- Construct empty, with the number of dimensions given
    explicit velocityNodes(const label nDimsIn)
    :
        nDims(nDimsIn)
    {}


    //- Add a node
    void add(const scalar wi, const vector& ui)
    {
        w.push_back(wi);
        u.push_back(ui);
    }

    //- Moment of the given order
    scalar moment(const labelList& order) const
    {
        scalar m = 0;

        forAll(w, i)
        {
            scalar p = w[i];

            forAll(order, d)
            {
                p *= power(u[i][d], order[d]);
            }

            m += p;
        }

        return m;
    }

    //- Moment of order k of direction d
    scalar moment(const label d, const label k) const
    {
        labelList order(nDims, Zero);
        order[d] = k;

        return moment(order);
    }

    //- Total weight
    scalar m0() const
    {
        return moment(labelList(nDims, Zero));
    }

    //- Mean velocity
    vector mean() const
    {
        vector U(Zero);

        for (label d = 0; d < nDims; d++)
        {
            U[d] = moment(d, 1)/m0();
        }

        return U;
    }

    //- Central moment of order k of direction d
    scalar central(const label d, const label k) const
    {
        const scalar U = mean()[d];

        scalar c = 0;

        forAll(w, i)
        {
            c += w[i]*power(u[i][d] - U, k);
        }

        return c/m0();
    }

    //- Largest root mean square velocity of a direction
    scalar speed() const
    {
        scalar s2 = 0;

        for (label d = 0; d < nDims; d++)
        {
            s2 = max(s2, moment(d, 2)/m0());
        }

        return Foam::sqrt(s2);
    }

    //- The nodes with their velocities scaled by lambda
    velocityNodes scaled(const scalar lambda) const
    {
        velocityNodes nodes(*this);

        forAll(nodes.u, i)
        {
            nodes.u[i] *= lambda;
        }

        return nodes;
    }

    //- The nodes with component d of the velocity moved to perm[d]
    velocityNodes permuted(const labelList& perm) const
    {
        velocityNodes nodes(*this);

        forAll(u, i)
        {
            forAll(perm, d)
            {
                nodes.u[i][perm[d]] = u[i][d];
            }
        }

        return nodes;
    }
};


//- Moments of an isotropic Gaussian of zero mean, in closed form
class isotropicGaussian
{
public:

    //- Number of velocity dimensions
    label nDims;

    //- Variance of every direction
    scalar variance;


    isotropicGaussian(const label nDimsIn, const scalar varianceIn)
    :
        nDims(nDimsIn),
        variance(varianceIn)
    {}


    //- Moment of the given order: the product over the directions of
    //  (k - 1)!! variance^(k/2) for an even order k, zero for an odd one
    scalar moment(const labelList& order) const
    {
        scalar m = 1;

        forAll(order, d)
        {
            const label k = order[d];

            if (k % 2)
            {
                return 0;
            }

            for (label j = k - 1; j > 0; j -= 2)
            {
                m *= j;
            }

            m *= power(variance, k/2);
        }

        return m;
    }
};


//- The moments of a set of nodes with the pure moments of orders two to
//  four of direction d multiplied by 1 + noise[d]: a variance of
//  noise[d] <u_d^2> where the nodes have none
class noisyMoments
{
public:

    //- The nodes
    const velocityNodes& nodes;

    //- Relative change of the pure moments of each direction
    vector noise;


    noisyMoments(const velocityNodes& nodesIn, const vector& noiseIn)
    :
        nodes(nodesIn),
        noise(noiseIn)
    {}


    scalar moment(const labelList& order) const
    {
        label d = -1;
        label nActive = 0;

        forAll(order, i)
        {
            if (order[i] > 0)
            {
                nActive++;
                d = i;
            }
        }

        const scalar m = nodes.moment(order);

        if (nActive == 1 && order[d] >= 2)
        {
            return m*(1 + noise[d]);
        }

        return m;
    }
};


//- Tensor product of the nodes of each direction, of total weight m0, the
//  second and third directions sheared onto the first and the third onto
//  the second: v = y + aVU u, w = z + aWU u + aWV v
velocityNodes tensorProduct
(
    const scalar m0,
    const List<scalarList>& w,
    const List<scalarList>& x,
    const scalar aVU = 0,
    const scalar aWU = 0,
    const scalar aWV = 0
)
{
    velocityNodes nodes(3);

    forAll(x[0], i)
    {
        forAll(x[1], j)
        {
            forAll(x[2], k)
            {
                const scalar u = x[0][i];
                const scalar v = x[1][j] + aVU*u;
                const scalar wc = x[2][k] + aWU*u + aWV*v;

                nodes.add(m0*w[0][i]*w[1][j]*w[2][k], vector(u, v, wc));
            }
        }
    }

    return nodes;
}


//- The three nodes per direction of the Gauss-Hermite rule, for a Gaussian
//  of the variance given about the mean given: their moments are those of
//  the Gaussian up to the fifth order
velocityNodes gaussianNodes
(
    const label nDims,
    const scalar variance,
    const vector& mean
)
{
    const scalar a = Foam::sqrt(3*variance);
    const scalarList wG({1.0/6.0, 2.0/3.0, 1.0/6.0});

    if (nDims == 3)
    {
        return tensorProduct
        (
            1,
            List<scalarList>(3, wG),
            List<scalarList>
            ({
                scalarList({mean.x() - a, mean.x(), mean.x() + a}),
                scalarList({mean.y() - a, mean.y(), mean.y() + a}),
                scalarList({mean.z() - a, mean.z(), mean.z() + a})
            })
        );
    }

    velocityNodes nodes(2);
    const scalarList xG({-a, 0, a});

    forAll(wG, i)
    {
        forAll(wG, j)
        {
            nodes.add
            (
                wG[i]*wG[j],
                vector(mean.x() + xG[i], mean.y() + xG[j], 0)
            );
        }
    }

    return nodes;
}


//- Invert the moments of the method of a source, and return the nodes
template<class inversionType, class sourceType>
velocityNodes invertMoments
(
    const sourceType& source,
    const label nDims,
    const dictionary& dict = dictionary()
)
{
    const labelListList momentOrders(inversionType::getMomentOrders(nDims));
    const labelListList nodeIndexes(inversionType::getNodeIndexes(nDims));

    multivariateMomentSet moments
    (
        momentOrders.size(),
        momentOrders,
        List<supportType>(nDims, supportType::R),
        SMALL,
        SMALL
    );

    forAll(momentOrders, mi)
    {
        moments(momentOrders[mi]) = source.moment(momentOrders[mi]);
    }

    inversionType inverter(dict, momentOrders, nodeIndexes, identity(nDims));

    if (!inverter.invert(moments))
    {
        FatalErrorInFunction
            << "The inversion failed." << nl
            << exit(FatalError);
    }

    velocityNodes nodes(nDims);

    forAll(nodeIndexes, nodei)
    {
        nodes.add
        (
            inverter.weights()(nodeIndexes[nodei]),
            inverter.velocityAbscissae()(nodeIndexes[nodei])
        );
    }

    return nodes;
}


//- Check that the nodes return every moment of the method, each to the
//  tolerance times m0 s^k
template<class sourceType>
void checkMoments
(
    const velocityNodes& nodes,
    const sourceType& source,
    const labelListList& orders,
    const scalar tolerance,
    const string& what
)
{
    const label nDims = nodes.nDims;
    const scalar m0 = source.moment(labelList(nDims, Zero));

    scalar s2 = 0;

    for (label d = 0; d < nDims; d++)
    {
        labelList order(nDims, Zero);
        order[d] = 2;
        s2 = max(s2, source.moment(order)/m0);
    }

    const scalar s = Foam::sqrt(s2);

    bool passed = true;
    scalar largest = 0;

    forAll(orders, mi)
    {
        const scalar scale = m0*power(s, sum(orders[mi]));

        const scalar error =
            mag(nodes.moment(orders[mi]) - source.moment(orders[mi]));

        passed = passed && error <= tolerance*scale;
        largest = max(largest, error/scale);
    }

    Info<< "    moments of the method: largest error/(m0 s^k) = " << largest
        << endl;

    check(passed, what + ": the moments of the method");
}


//- Check the variance and the fourth central moment of every direction
//  against those of a Gaussian, each to the tolerance relative to it
void checkGaussian
(
    const velocityNodes& nodes,
    const scalar variance,
    const scalar tolerance,
    const string& what
)
{
    bool passed = true;

    scalarList c2(nodes.nDims);
    scalarList c4(nodes.nDims);

    for (label d = 0; d < nodes.nDims; d++)
    {
        c2[d] = nodes.central(d, 2)/variance;
        c4[d] = nodes.central(d, 4)/(3*sqr(variance));

        passed =
            passed
         && mag(c2[d] - 1) <= tolerance
         && mag(c4[d] - 1) <= tolerance;
    }

    Info<< "    variances/sigma^2 = " << c2 << nl
        << "    fourth central moments/(3 sigma^4) = " << c4 << endl;

    check(passed, what + ": the variances and fourth central moments");
}


//- Check that every node of positive weight is at the mean of each of the
//  directions given, to the tolerance times the mean
void checkAtMean
(
    const velocityNodes& nodes,
    const labelList& directions,
    const vector& mean,
    const scalar tolerance,
    const string& what
)
{
    bool passed = true;
    scalar largest = 0;

    forAll(nodes.w, i)
    {
        if (nodes.w[i] > 0)
        {
            forAll(directions, j)
            {
                const label d = directions[j];
                const scalar distance = mag(nodes.u[i][d] - mean[d]);

                passed = passed && distance <= tolerance*mag(mean[d]);
                largest = max(largest, distance/max(mag(mean[d]), VSMALL));
            }
        }
    }

    Info<< "    largest distance of a node from the mean/|mean| = "
        << largest << endl;

    check(passed, what);
}


//- Check that the nodes of a distribution with its velocities scaled by
//  lambda are those of the distribution with their velocities scaled: the
//  weights to the tolerance times m0, the velocities, scaled back, to the
//  tolerance times s
void checkScaled
(
    const velocityNodes& nodes,
    const velocityNodes& reference,
    const scalar lambda,
    const scalar tolerance,
    const string& what
)
{
    const scalar m0 = reference.m0();
    const scalar s = reference.speed();

    bool passed = (nodes.w.size() == reference.w.size());
    scalar dw = 0;
    scalar du = 0;

    forAll(reference.w, i)
    {
        if (!passed)
        {
            break;
        }

        const scalar errorW = mag(nodes.w[i] - reference.w[i]);
        const scalar errorU = mag(nodes.u[i]/lambda - reference.u[i]);

        passed = passed && errorW <= tolerance*m0 && errorU <= tolerance*s;

        dw = max(dw, errorW/m0);
        du = max(du, errorU/s);
    }

    Info<< "    largest difference of a weight/m0 = " << dw
        << ", of a velocity/(lambda s) = " << du << endl;

    check(passed, what);
}


//- The nodes of positive weight, those at the same velocity, to the
//  tolerance times s, merged into one
velocityNodes merged(const velocityNodes& nodes, const scalar tolerance)
{
    velocityNodes distinct(nodes.nDims);

    const scalar du = tolerance*nodes.speed();

    forAll(nodes.w, i)
    {
        if (!(nodes.w[i] > 0))
        {
            continue;
        }

        label j = 0;

        while (j < distinct.w.size() && mag(distinct.u[j] - nodes.u[i]) > du)
        {
            j++;
        }

        if (j < distinct.w.size())
        {
            distinct.w[j] += nodes.w[i];
        }
        else
        {
            distinct.add(nodes.w[i], nodes.u[i]);
        }
    }

    return distinct;
}


//- Check that two quadratures are the same: as many distinct nodes, each at
//  the velocity of one of the other, to the tolerance times s, with its
//  weight, to the tolerance times m0
void checkSameQuadrature
(
    const velocityNodes& nodes,
    const velocityNodes& reference,
    const scalar tolerance,
    const string& what
)
{
    const velocityNodes a(merged(nodes, tolerance));
    const velocityNodes b(merged(reference, tolerance));

    const scalar m0 = reference.m0();
    const scalar s = reference.speed();

    bool passed = (a.w.size() == b.w.size());
    scalar dw = 0;
    scalar du = 0;

    forAll(a.w, i)
    {
        if (!passed)
        {
            break;
        }

        label nearest = 0;

        forAll(b.w, j)
        {
            if (mag(a.u[i] - b.u[j]) < mag(a.u[i] - b.u[nearest]))
            {
                nearest = j;
            }
        }

        const scalar errorU = mag(a.u[i] - b.u[nearest]);
        const scalar errorW = mag(a.w[i] - b.w[nearest]);

        passed = passed && errorU <= tolerance*s && errorW <= tolerance*m0;

        du = max(du, errorU/s);
        dw = max(dw, errorW/m0);
    }

    Info<< "    distinct nodes: " << a.w.size() << " and " << b.w.size()
        << ", largest difference of a velocity/s = " << du
        << ", of a weight/m0 = " << dw << endl;

    check(passed, what);
}


//- An isotropic Gaussian, given by its moments or by its nodes, inverted:
//  the moments of the method returned to the tolerance times m0 s^k, the
//  variances and fourth central moments to centralTolerance of theirs
template<class inversionType, class sourceType>
void testGaussian
(
    const word& method,
    const string& what,
    const sourceType& source,
    const label nDims,
    const scalar variance,
    const scalar tolerance,
    const scalar centralTolerance,
    const dictionary& dict = dictionary()
)
{
    Info<< nl << method << ", " << what.c_str() << ", " << nDims << "D"
        << endl;

    const velocityNodes nodes
    (
        invertMoments<inversionType>(source, nDims, dict)
    );

    const string name(method + ", " + what + ", " + Foam::name(nDims) + "D");

    checkMoments
    (
        nodes,
        source,
        inversionType::getMomentOrders(nDims),
        tolerance,
        name
    );

    checkGaussian(nodes, variance, centralTolerance, name);
}


//- A distribution and its velocities scaled by lambda: the nodes of the
//  second are those of the first, scaled
template<class inversionType>
void testScale
(
    const word& method,
    const velocityNodes& source,
    const scalar tolerance
)
{
    const velocityNodes reference(invertMoments<inversionType>(source, 3));

    for (const scalar lambda : {1e-6, 1e6})
    {
        Info<< nl << method << ", 27 skewed and correlated nodes, velocities"
            << " scaled by " << lambda << endl;

        const velocityNodes scaledSource(source.scaled(lambda));

        const velocityNodes nodes
        (
            invertMoments<inversionType>(scaledSource, 3)
        );

        const string name
        (
            method + ", velocities scaled by " + Foam::name(lambda)
        );

        checkMoments
        (
            nodes,
            scaledSource,
            inversionType::getMomentOrders(3),
            tolerance,
            name
        );

        checkScaled
        (
            nodes,
            reference,
            lambda,
            tolerance,
            name + ": the weights, and the abscissae scaled"
        );
    }
}


//- A distribution with warm and cold directions, its components moved by
//  each of the permutations given and the round-off given added to the
//  pure moments of its cold directions: whichever the permutation, the
//  same quadrature, every cold direction at its mean, and with round-off
//  the quadrature of the exact zero
template<class inversionType>
void testSymmetry
(
    const word& method,
    const string& what,
    const velocityNodes& canonical,
    const labelList& cold,
    const List<labelList>& perms,
    const List<vector>& noises,
    const scalar tolerance
)
{
    for (const scalar lambda : {scalar(1), pow(2.0, -20), pow(2.0, 20)})
    {
        const velocityNodes source(canonical.scaled(lambda));
        const vector mean(source.mean());

        // The quadrature of the exact zero, in the order of canonical
        velocityNodes exact(3);

        forAll(noises, ni)
        {
            velocityNodes first(3);

            forAll(perms, pi)
            {
                const labelList& perm = perms[pi];

                labelList inverse(3);

                forAll(perm, d)
                {
                    inverse[perm[d]] = d;
                }

                vector noise(Zero);

                forAll(perm, d)
                {
                    noise[perm[d]] = noises[ni][d];
                }

                const velocityNodes moved(source.permuted(perm));
                const noisyMoments moments(moved, noise);

                const string name
                (
                    method + ", " + what + ", velocities times "
                  + Foam::name(lambda) + ", round-off "
                  + Foam::name(noises[ni].x()/eps) + " "
                  + Foam::name(noises[ni].y()/eps) + " "
                  + Foam::name(noises[ni].z()/eps) + " eps, axes "
                  + Foam::name(perm[0]) + Foam::name(perm[1])
                  + Foam::name(perm[2])
                );

                Info<< nl << name.c_str() << endl;

                const velocityNodes returned
                (
                    invertMoments<inversionType>(moments, 3)
                );

                checkMoments
                (
                    returned,
                    moments,
                    inversionType::getMomentOrders(3),
                    tolerance,
                    name
                );

                const velocityNodes nodes(returned.permuted(inverse));

                checkAtMean
                (
                    nodes,
                    cold,
                    mean,
                    tolerance,
                    name + ": the cold directions at their mean"
                );

                if (pi == 0)
                {
                    first = nodes;
                }
                else
                {
                    checkSameQuadrature
                    (
                        nodes,
                        first,
                        tolerance,
                        name + ": the quadrature of axes 012"
                    );
                }
            }

            if (ni == 0)
            {
                exact = first;
            }
            else
            {
                checkSameQuadrature
                (
                    first,
                    exact,
                    tolerance,
                    method + ", " + what + ", velocities times "
                  + Foam::name(lambda)
                  + ": the round-off gives the quadrature of the exact zero"
                );
            }
        }
    }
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


    // An isotropic Gaussian of variance 1e-12 m2/s2: a spread of 1e-6 m/s,
    // resolved however small. About a mean of zero its moments are set in
    // closed form, and the second and fourth moments come back to
    // round-off, 1e-12 of m0 s^k and of the central moments. About a mean
    // of the order of 1e-5 m/s the variance is 6e-3 of the second moment,
    // and its moments are those of the nodes of Gauss-Hermite: the central
    // moments the inversion forms from the raw ones carry a round-off of
    // the order of eps (<u^2>/c)^(k/2), 1e-11 at the fourth order, and are
    // checked to 1e-9. Of variance 1e-20 about a mean of 1 m/s, its variance is not
    // resolved, and every node is at the mean: an inversion that took the
    // round-off for a variance would put nodes at sqrt(eps), 1.5e-8, of
    // the mean
    for (const label nDims : {3, 2})
    {
        const isotropicGaussian gaussian(nDims, 1e-12);

        const velocityNodes warm
        (
            gaussianNodes(nDims, 1e-12, vector(0.7, -1.1, 1.3)*1e-5)
        );

        const velocityNodes unresolved
        (
            gaussianNodes(nDims, 1e-20, vector(1, 1, 1))
        );

        const labelList directions(identity(nDims));

        testGaussian<CHyQMOM>
        (
            "CHyQMOM", "Gaussian of variance 1e-12, mean 0", gaussian,
            nDims, 1e-12, 1e-12, 1e-12
        );

        testGaussian<CHyQMOMPlus>
        (
            "CHyQMOMPlus", "Gaussian of variance 1e-12, mean 0", gaussian,
            nDims, 1e-12, 1e-12, 1e-12
        );

        testGaussian<CHyQMOM>
        (
            "CHyQMOM", "Gaussian of variance 1e-12, mean 1e-5", warm,
            nDims, 1e-12, 1e-12, 1e-9
        );

        testGaussian<CHyQMOMPlus>
        (
            "CHyQMOMPlus", "Gaussian of variance 1e-12, mean 1e-5", warm,
            nDims, 1e-12, 1e-12, 1e-9
        );

        {
            const string name
            (
                "CHyQMOM, Gaussian of variance 1e-20, mean 1, "
              + Foam::name(nDims) + "D"
            );

            Info<< nl << name.c_str() << endl;

            const velocityNodes nodes
            (
                invertMoments<CHyQMOM>(unresolved, nDims)
            );

            checkMoments
            (
                nodes,
                unresolved,
                CHyQMOM::getMomentOrders(nDims),
                1e-12,
                name
            );

            checkAtMean
            (
                nodes,
                directions,
                unresolved.mean(),
                1e-12,
                name + ": every node at the mean"
            );
        }

        {
            const string name
            (
                "CHyQMOMPlus, Gaussian of variance 1e-20, mean 1, "
              + Foam::name(nDims) + "D"
            );

            Info<< nl << name.c_str() << endl;

            const velocityNodes nodes
            (
                invertMoments<CHyQMOMPlus>(unresolved, nDims)
            );

            checkMoments
            (
                nodes,
                unresolved,
                CHyQMOMPlus::getMomentOrders(nDims),
                1e-12,
                name
            );

            checkAtMean
            (
                nodes,
                directions,
                unresolved.mean(),
                1e-12,
                name + ": every node at the mean"
            );
        }
    }


    // Invariance to the scale of the velocities: 27 nodes, skewed in every
    // direction, correlated by shears, about a mean away from zero, at
    // velocities of the order of one and scaled by 1e-6 and 1e+6. The test
    // of the variance has no unit, so the weights are the same and the
    // abscissae scaled, to the round-off of the moments as the inversion
    // carries it, 1e-15 of m0 and s, checked to 1e-12
    {
        const velocityNodes skewed
        (
            tensorProduct
            (
                1.5,
                List<scalarList>
                ({
                    scalarList({0.2, 0.5, 0.3}),
                    scalarList({0.3, 0.45, 0.25}),
                    scalarList({0.35, 0.4, 0.25})
                }),
                List<scalarList>
                ({
                    scalarList({-0.9, 0.5, 2.3}),
                    scalarList({-1.4, 0.0, 1.1}),
                    scalarList({-0.7, 0.4, 1.8})
                }),
                0.3, -0.2, 0.4
            )
        );

        testScale<CHyQMOM>("CHyQMOM", skewed, 1e-12);
        testScale<CHyQMOMPlus>("CHyQMOMPlus", skewed, 1e-12);
    }


    // Symmetry in the axes. One warm direction, three skewed nodes, and two
    // cold ones, at -1.75 and 3.25; two warm directions, correlated, and a
    // cold one at -1.75. Every number is dyadic, so that the variance of a
    // cold direction is exactly zero, and so is it with the velocities
    // scaled by 2^20 and 2^-20, where the warm variance is 1e-12. The cold
    // directions are also given a variance of round-off, 4 eps of their
    // second moment, of either sign. The warm ones keep their order, which
    // the conditioning of CHyQMOM depends on. Every quadrature is the same,
    // to 1e-12 of m0 and s, as a variance of zero or of round-off gives
    // nodes exactly at the mean
    {
        const velocityNodes oneWarm
        (
            tensorProduct
            (
                2,
                List<scalarList>
                ({
                    scalarList({0.125, 0.5, 0.375}),
                    scalarList({1.0}),
                    scalarList({1.0})
                }),
                List<scalarList>
                ({
                    scalarList({-1.5, 0.25, 1.75}),
                    scalarList({-1.75}),
                    scalarList({3.25})
                })
            )
        );

        // The warm direction moved to x, y and z
        const List<labelList> oneWarmPerms
        ({
            labelList({0, 1, 2}),
            labelList({1, 0, 2}),
            labelList({2, 0, 1})
        });

        const List<vector> oneWarmNoises
        ({
            vector(0, 0, 0),
            vector(0, 4*eps, -4*eps),
            vector(0, -4*eps, 4*eps)
        });

        const velocityNodes twoWarm
        (
            tensorProduct
            (
                2,
                List<scalarList>
                ({
                    scalarList({0.125, 0.5, 0.375}),
                    scalarList({0.25, 0.5, 0.25}),
                    scalarList({1.0})
                }),
                List<scalarList>
                ({
                    scalarList({-1.5, 0.25, 1.75}),
                    scalarList({-1.25, 0.5, 2.0}),
                    scalarList({-1.75})
                }),
                0.375
            )
        );

        // The cold direction moved to z, y and x
        const List<labelList> twoWarmPerms
        ({
            labelList({0, 1, 2}),
            labelList({0, 2, 1}),
            labelList({1, 2, 0})
        });

        const List<vector> twoWarmNoises
        ({
            vector(0, 0, 0),
            vector(0, 0, 4*eps),
            vector(0, 0, -4*eps)
        });

        testSymmetry<CHyQMOM>
        (
            "CHyQMOM", "one warm direction", oneWarm, labelList({1, 2}),
            oneWarmPerms, oneWarmNoises, 1e-12
        );

        testSymmetry<CHyQMOMPlus>
        (
            "CHyQMOMPlus", "one warm direction", oneWarm, labelList({1, 2}),
            oneWarmPerms, oneWarmNoises, 1e-12
        );

        testSymmetry<CHyQMOM>
        (
            "CHyQMOM", "two warm directions", twoWarm, labelList({2}),
            twoWarmPerms, twoWarmNoises, 1e-12
        );

        testSymmetry<CHyQMOMPlus>
        (
            "CHyQMOMPlus", "two warm directions", twoWarm, labelList({2}),
            twoWarmPerms, twoWarmNoises, 1e-12
        );
    }


    // The obsolete entry varMin is read with a warning, and not used: a
    // varMin of one would give the Gaussian of variance 1e-12 no spread
    {
        dictionary obsolete;
        obsolete.add("varMin", 1.0);

        const isotropicGaussian gaussian(3, 1e-12);

        testGaussian<CHyQMOM>
        (
            "CHyQMOM", "varMin 1 not used", gaussian, 3, 1e-12, 1e-12,
            1e-12, obsolete
        );

        testGaussian<CHyQMOMPlus>
        (
            "CHyQMOMPlus", "varMin 1 not used", gaussian, 3, 1e-12, 1e-12,
            1e-12, obsolete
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
