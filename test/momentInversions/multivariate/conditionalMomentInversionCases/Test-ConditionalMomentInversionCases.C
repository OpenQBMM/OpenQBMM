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

Description
    Assertions shared by the tests of the multivariate moment inversions.

Application
    Test-ConditionalMomentInversionCases

Description
    Checks the conditional quadrature method of moments on the sets a
    transported distribution meets, with Gauss and with GQMOM:

    - pure streams, sizes that are one to round-off, nodes of no weight,
      odd numbers of moments;
    - two and three coordinates, the units of a coordinate, the threshold on
      the zero-order moment;
    - conditional means outside the support and at its end, and conditional
      moments of no distribution;
    - a set inverted after others;
    - the cases the inversion refuses when it is built.

    Every case is run, the failed ones are listed, and the test fails if any
    did.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "Random.H"
#include "supportType.H"
#include "mappedLists.H"
#include "addToRunTimeSelectionTable.H"
#include "gaussMomentInversion.H"
#include "conditionalMomentInversion.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

//- Gauss quadrature preceded by a node of zero weight, as a rule with a
//  prescribed abscissa returns where the distribution has nothing there
class zeroWeightFirstMomentInversion
:
    public gaussMomentInversion
{
    //- Whether the Gauss rule is being computed
    bool inverting_ = false;

public:

    TypeName("zeroWeightFirst");

    zeroWeightFirstMomentInversion
    (
        const dictionary& dict,
        const label nMaxNodes = 0
    )
    :
        gaussMomentInversion(dict, nMaxNodes)
    {}

    //- The nodes returned, the one of zero weight among them
    virtual void calcNQuadratureNodes(univariateMomentSet& moments)
    {
        gaussMomentInversion::calcNQuadratureNodes(moments);
        nNodes_ += inverting_ ? 0 : 1;
    }

    virtual void invert(univariateMomentSet& moments)
    {
        inverting_ = true;
        gaussMomentInversion::invert(moments);
        inverting_ = false;

        scalarList weights(nNodes_ + 1, Zero);
        scalarList abscissae(nNodes_ + 1, Zero);

        for (label nodei = 0; nodei < nNodes_; nodei++)
        {
            weights[nodei + 1] = weights_[nodei];
            abscissae[nodei + 1] = abscissae_[nodei];
        }

        weights_ = weights;
        abscissae_ = abscissae;
        nNodes_++;
    }
};

defineTypeNameAndDebug(zeroWeightFirstMomentInversion, 0);

addToRunTimeSelectionTable
(
    univariateMomentInversion,
    zeroWeightFirstMomentInversion,
    dictionary
);

} // End namespace Foam


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- A distribution made of points: the coordinates and the weight of each
struct pointDistribution
{
    DynamicList<scalar> weights;
    DynamicList<scalarList> points;

    void append(const scalar weight, const scalarList& point)
    {
        weights.append(weight);
        points.append(point);
    }

    scalar moment(const labelList& order) const
    {
        scalar m = 0;

        forAll(weights, i)
        {
            scalar term = weights[i];

            forAll(order, dimi)
            {
                term *= pow(points[i][dimi], order[dimi]);
            }

            m += term;
        }

        return m;
    }
};


//- The inversion of a case of the given number of pure moments and nodes in
//  every direction
struct inversionCase
{
    labelListList momentOrders;
    labelListList nodeIndexes;
    const labelList velocityIndexes;
    const List<supportType> supports;
    autoPtr<multivariateMomentInversions::conditional> inverter;

    static void combine
    (
        DynamicList<labelList>& lists,
        const labelList& n,
        const label dimi,
        labelList& pos
    )
    {
        if (dimi == n.size())
        {
            lists.append(pos);
            return;
        }

        for (label i = 0; i < n[dimi]; i++)
        {
            pos[dimi] = i;
            combine(lists, n, dimi + 1, pos);
        }
    }

    //- The moments of a conditional quadrature: of every direction, up to
    //  its own, with those of the directions before it up to their nodes
    static labelListList orders
    (
        const labelList& nMoments,
        const labelList& nNodes
    )
    {
        DynamicList<labelList> all;

        forAll(nMoments, dimi)
        {
            labelList n(nMoments.size(), label(1));

            for (label dimj = 0; dimj < dimi; dimj++)
            {
                n[dimj] = nNodes[dimj];
            }

            n[dimi] = nMoments[dimi];

            labelList pos(n.size(), Zero);
            DynamicList<labelList> lists;
            combine(lists, n, 0, pos);

            for (const labelList& order : lists)
            {
                if (!all.found(order))
                {
                    all.append(order);
                }
            }
        }

        return labelListList(all);
    }

    static dictionary inversionDict
    (
        const List<supportType>& supports,
        const wordList& rules,
        const string& entries
    )
    {
        OStringStream os;
        os  << "supports (";

        for (const supportType support : supports)
        {
            os  << ' ' << supportTypeToWord(support);
        }

        os  << " );";

        forAll(rules, dimi)
        {
            os  << "basicQuadrature" << dimi
                << " { univariateMomentInversion " << rules[dimi] << "; "
                << entries.c_str() << " }";
        }

        return dictionary(IStringStream(os.str())());
    }

    inversionCase
    (
        const List<supportType>& supportTypes,
        const wordList& rules,
        const labelList& nMoments,
        const labelList& nNodes,
        const string& entries = ""
    )
    :
        momentOrders(orders(nMoments, nNodes)),
        velocityIndexes({-1}),
        supports(supportTypes)
    {
        labelList pos(nNodes.size(), Zero);
        DynamicList<labelList> nodes;
        combine(nodes, nNodes, 0, pos);
        nodeIndexes = nodes;

        inverter.reset
        (
            new multivariateMomentInversions::conditional
            (
                inversionDict(supports, rules, entries),
                momentOrders,
                nodeIndexes,
                velocityIndexes
            )
        );
    }

    multivariateMomentSet emptySet() const
    {
        return multivariateMomentSet
        (
            momentOrders.size(),
            momentOrders,
            supports,
            SMALL,
            0,
            Zero
        );
    }

    multivariateMomentSet moments(const pointDistribution& points) const
    {
        multivariateMomentSet m(emptySet());

        for (const labelList& order : momentOrders)
        {
            m(order) = points.moment(order);
        }

        return m;
    }

    //- The nodes of the last inversion that carry weight
    pointDistribution nodes() const
    {
        pointDistribution points;

        for (const labelList& nodeIndex : nodeIndexes)
        {
            const scalar weight = inverter().weights()(nodeIndex);

            if (weight > 0)
            {
                points.append(weight, inverter().abscissae()(nodeIndex));
            }
        }

        return points;
    }

    //- Largest error of the moments below the given orders, over their value
    scalar error
    (
        const multivariateMomentSet& m,
        const labelList& held
    ) const
    {
        const pointDistribution points(nodes());

        scalar e = 0;

        for (const labelList& order : momentOrders)
        {
            bool asked = true;

            forAll(order, dimi)
            {
                asked = asked && order[dimi] < held[dimi];
            }

            if (asked)
            {
                const scalar d = mag(points.moment(order) - m(order));

                // Not a number is an error
                e = d <= GREAT*mag(m(order)) ? max(e, d/mag(m(order))) : GREAT;

                if (e >= GREAT)
                {
                    return e;
                }
            }
        }

        return e;
    }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

static label nFailed = 0;

void check(const bool passed, const string& what)
{
    Info<< (passed ? "  passed: " : "  FAILED: ") << what.c_str() << endl;

    if (!passed)
    {
        nFailed++;
    }
}


//- Run a case, an error that stops it counted as a failure
template<class Case>
void run(const char* name, const Case& testCase)
{
    Info<< nl << name << endl;

    const bool oldThrowing = FatalError.throwing(true);
    const bool oldIOThrowing = FatalIOError.throwing(true);

    try
    {
        testCase();
    }
    catch (const Foam::error& err)
    {
        check(false, string("stopped with: ") + err.message());
    }

    FatalError.throwing(oldThrowing);
    FatalIOError.throwing(oldIOThrowing);
}


//- Check that a case is refused when it is built, with the given message
template<class Case>
void refused(const string& message, const Case& build)
{
    string found("nothing");

    try
    {
        build();
    }
    catch (const Foam::error& err)
    {
        found = err.message();
    }

    check
    (
        found.find(message) != string::npos,
        "refused with \"" + message + "\""
    );
}


//- Two nodes of x, each with two of y
pointDistribution twoByTwo
(
    const scalar xScale = 1,
    const scalar yScale = 1,
    const scalar wScale = 1
)
{
    pointDistribution points;

    points.append(wScale*0.4*0.7, {xScale*1.0, yScale*0.2});
    points.append(wScale*0.4*0.3, {xScale*1.0, yScale*0.6});
    points.append(wScale*0.6*0.25, {xScale*2.5, yScale*0.3});
    points.append(wScale*0.6*0.75, {xScale*2.5, yScale*0.9});

    return points;
}


//- Points of x on R+, with y on [0, 1] of two laws mixed in a proportion
//  linear in x: its conditional moments are then linear in x, and those of
//  any quadrature of x that holds its first moments are realizable
pointDistribution linearMixture()
{
    const scalarList wx({0.1, 0.3, 0.3, 0.2, 0.1});
    const scalarList x({0.5, 1.0, 1.7, 2.6, 4.0});

    const scalarList y0({0.05, 0.2, 0.35, 0.5});
    const scalarList y1({0.4, 0.6, 0.75, 0.95});

    pointDistribution points;

    forAll(x, i)
    {
        const scalar lambda = 0.2 + 0.05*x[i];

        forAll(y0, j)
        {
            points.append(wx[i]*(1 - lambda)/4, {x[i], y0[j]});
            points.append(wx[i]*lambda/4, {x[i], y1[j]});
        }
    }

    return points;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    const supportType R = supportType::R;
    const supportType RPlus = supportType::RPlus;
    const supportType ZeroOne = supportType::ZeroOne;

    run("Two pure streams at each of two sizes", [&]()
    {
        inversionCase c({RPlus, ZeroOne}, {"Gauss", "Gauss"}, {4, 4}, {2, 2});

        Random rnd(1234);
        scalar e = 0;
        label nReported = 0;

        for (label i = 0; i < 1000; i++)
        {
            const scalar x0 = 1e-4*rnd.globalSample01<scalar>() + 1e-5;
            const scalar x1 = x0*(1.5 + 2*rnd.globalSample01<scalar>());
            const scalar w0 = 0.1 + rnd.globalSample01<scalar>();
            const scalar w1 = 0.1 + rnd.globalSample01<scalar>();
            const scalar p0 = 0.05 + 0.9*rnd.globalSample01<scalar>();
            const scalar p1 = 0.05 + 0.9*rnd.globalSample01<scalar>();

            pointDistribution points;
            points.append(w0*(1 - p0), {x0, 0});
            points.append(w0*p0, {x0, 1});
            points.append(w1*(1 - p1), {x1, 0});
            points.append(w1*p1, {x1, 1});

            const multivariateMomentSet m(c.moments(points));

            e = max(e, c.inverter->invert(m) ? c.error(m, {4, 4}) : GREAT);

            if (c.inverter->nClipped() || c.inverter->beyondMomentSpace())
            {
                nReported++;
            }
        }

        Info<< "  largest error = " << e << ", reported = " << nReported
            << endl;

        check(e < 1e-10, "every moment");
        check(nReported == 0, "no set reported");
    });

    // Round-off gives a population of one size nodes next to it. GQMOM adds
    // one more, and the solve over the three can leave a mean outside its
    // support, which is then counted; with zetaTolerance there is one node.
    run("One size, moments perturbed by round-off", [&]()
    {
        const wordList rules({"Gauss", "GQMOM", "GQMOM"});
        const List<string> entries({"", "", "zetaTolerance 1e-12;"});
        const scalarList tolerances({1e-10, 1e-7, 1e-10});

        const labelListList lowOrders({{0, 0}, {1, 0}, {0, 1}});

        forAll(rules, rulei)
        {
            inversionCase c
            (
                {RPlus, ZeroOne},
                {rules[rulei], "Gauss"},
                {4, 4},
                {rules[rulei] == "Gauss" ? 2 : 3, 2},
                entries[rulei]
            );

            Random rnd(4321);
            label nNotInverted = 0;
            label nReported = 0;
            scalar e = 0;

            for (label i = 0; i < 10000; i++)
            {
                const scalar x = 1e-4*(0.1 + rnd.globalSample01<scalar>());
                const scalar p = 0.1 + 0.8*rnd.globalSample01<scalar>();

                pointDistribution points;
                points.append(1 - p, {x, 0.2});
                points.append(p, {x, 0.8});

                multivariateMomentSet m(c.moments(points));

                forAll(m, mi)
                {
                    m[mi] *= 1 + 2e-15*(rnd.globalSample01<scalar>() - 0.5);
                }

                if (!c.inverter->invert(m))
                {
                    nNotInverted++;
                    continue;
                }

                if (c.inverter->nClipped())
                {
                    nReported++;
                    continue;
                }

                const pointDistribution nodes(c.nodes());

                for (const labelList& order : lowOrders)
                {
                    const scalar d = mag(nodes.moment(order) - m(order));
                    e = max(e, d <= GREAT ? d/m(order) : GREAT);
                }
            }

            const string what(rules[rulei] + " " + entries[rulei]);

            Info<< "  " << what.c_str() << " not inverted = " << nNotInverted
                << ", clipped = " << nReported
                << ", largest error of the others = " << e << endl;

            check(nNotInverted == 0, "every set inverted, " + what);
            check(nReported <= (rulei == 1 ? 10 : 0), "clipped, " + what);
            check
            (
                e < tolerances[rulei],
                "moments of order zero and one, " + what
            );
        }
    });

    run("First node of zero weight", [&]()
    {
        inversionCase c
        (
            {RPlus, ZeroOne}, {"zeroWeightFirst", "Gauss"}, {4, 4}, {3, 2}
        );

        const multivariateMomentSet m(c.moments(twoByTwo()));

        check
        (
            c.inverter->invert(m) && c.error(m, {4, 4}) < 1e-10,
            "every moment"
        );
    });

    // Gauss-Radau gives the end of the support, where there is nothing, a
    // node of the weight of round-off; the second coordinate has no bound
    run("First node of the weight of round-off", [&]()
    {
        inversionCase c
        (
            {RPlus, RPlus}, {"GaussRadau", "Gauss"}, {5, 4}, {3, 2}
        );

        Random rnd(77);
        scalar e = 0;

        for (label i = 0; i < 1000; i++)
        {
            const multivariateMomentSet m
            (
                c.moments
                (
                    twoByTwo
                    (
                        0.5 + rnd.globalSample01<scalar>(),
                        0.5 + rnd.globalSample01<scalar>()
                    )
                )
            );

            e = max(e, c.inverter->invert(m) ? c.error(m, {4, 4}) : GREAT);
        }

        Info<< "  largest error = " << e << endl;

        check(e < 1e-10, "every moment");
    });

    run("Odd numbers of moments", [&]()
    {
        const pointDistribution points(twoByTwo());

        {
            inversionCase c
            (
                {RPlus, ZeroOne}, {"Gauss", "Gauss"}, {5, 5}, {2, 2}
            );
            const multivariateMomentSet m(c.moments(points));

            check
            (
                c.inverter->invert(m) && c.error(m, {4, 4}) < 1e-10,
                "five and five moments, Gauss"
            );
        }

        {
            inversionCase c
            (
                {RPlus, RPlus}, {"Gauss", "GQMOM"}, {5, 3}, {2, 2}
            );
            const multivariateMomentSet m(c.moments(points));

            check
            (
                c.inverter->invert(m) && c.error(m, {4, 3}) < 1e-10,
                "three moments in the second direction, GQMOM"
            );
        }

        {
            inversionCase c
            (
                {RPlus, ZeroOne}, {"GQMOM", "GQMOM"}, {5, 5}, {3, 3}
            );
            const multivariateMomentSet m(c.moments(linearMixture()));

            check
            (
                c.inverter->invert(m) && c.error(m, {5, 5}) < 1e-10,
                "five and five moments, GQMOM"
            );
        }
    });

    run("GQMOM in the first, the second and both directions", [&]()
    {
        const pointDistribution points(linearMixture());

        for (const bool first : {false, true})
        {
            for (const bool second : {false, true})
            {
                if (!first && !second)
                {
                    continue;
                }

                const word rule0(first ? "GQMOM" : "Gauss");
                const word rule1(second ? "GQMOM" : "Gauss");
                const label n0 = first ? 3 : 2;
                const label n1 = second ? 4 : 2;

                inversionCase c
                (
                    {RPlus, ZeroOne}, {rule0, rule1}, {4, 4}, {n0, n1}
                );
                const multivariateMomentSet m(c.moments(points));

                const bool inverted = c.inverter->invert(m);

                check
                (
                    inverted && c.error(m, {4, 4}) < 1e-10,
                    "every moment, " + rule0 + " " + rule1
                );
                check
                (
                    c.nodes().weights.size() == n0*n1,
                    "as many nodes as declared, " + rule0 + " " + rule1
                );
            }
        }
    });

    run("Three coordinates", [&]()
    {
        pointDistribution points;

        const pointDistribution xy(twoByTwo());

        forAll(xy.weights, i)
        {
            const scalar x = xy.points[i][0];
            const scalar y = xy.points[i][1];

            points.append(0.3*xy.weights[i], {x, y, 0.5 + x*y});
            points.append(0.7*xy.weights[i], {x, y, 3 + y});
        }

        inversionCase c
        (
            {RPlus, RPlus, RPlus},
            {"Gauss", "Gauss", "Gauss"},
            {4, 4, 4},
            {2, 2, 2}
        );
        const multivariateMomentSet m(c.moments(points));

        check
        (
            c.inverter->invert(m) && c.error(m, {4, 4, 4}) < 1e-10,
            "every moment"
        );
    });

    run("Units of a coordinate", [&]()
    {
        for (const word rule : {"Gauss", "GQMOM"})
        {
            const label n = rule == "Gauss" ? 2 : 3;

            inversionCase c({RPlus, RPlus}, {rule, rule}, {4, 4}, {n, n});

            const bool inverted =
                c.inverter->invert(c.moments(twoByTwo()));
            const pointDistribution unit(c.nodes());

            for (const scalar scale : {1e-15, 1e-4, 1e6})
            {
                for (const label dimi : {0, 1})
                {
                    scalarList scales(2, scalar(1));
                    scales[dimi] = scale;

                    const bool scaledInverted = c.inverter->invert
                    (
                        c.moments(twoByTwo(scales[0], scales[1]))
                    );
                    const pointDistribution scaled(c.nodes());

                    scalar e = 0;

                    if
                    (
                        inverted && scaledInverted
                     && scaled.weights.size() == unit.weights.size()
                    )
                    {
                        forAll(unit.weights, i)
                        {
                            e = max
                            (
                                e,
                                mag(scaled.weights[i]/unit.weights[i] - 1)
                            );

                            forAll(scales, j)
                            {
                                e = max
                                (
                                    e,
                                    mag
                                    (
                                        scaled.points[i][j]
                                       /(scales[j]*unit.points[i][j])
                                      - 1
                                    )
                                );
                            }
                        }
                    }
                    else
                    {
                        e = GREAT;
                    }

                    OStringStream what;
                    what<< rule << ", coordinate " << dimi << " by " << scale
                        << ", error " << e;

                    check(e < 1e-10, what.str());
                }
            }
        }
    });

    run("smallM0 on a number density", [&]()
    {
        const pointDistribution points(twoByTwo(1e-4, 1, 1e8));

        inversionCase c({RPlus, ZeroOne}, {"Gauss", "Gauss"}, {4, 4}, {2, 2});
        inversionCase cSmall
        (
            {RPlus, ZeroOne}, {"Gauss", "Gauss"}, {4, 4}, {2, 2}, "smallM0 10;"
        );

        const multivariateMomentSet m(c.moments(points));

        const bool inverted =
            c.inverter->invert(m) && cSmall.inverter->invert(m);

        bool same = true;

        forAll(c.nodeIndexes, nodei)
        {
            same =
                same
             && c.inverter->weights()[nodei]
             == cSmall.inverter->weights()[nodei]
             && c.inverter->abscissae()[nodei]
             == cSmall.inverter->abscissae()[nodei];
        }

        check(inverted && same, "the nodes of the default");
    });

    run("Conditional means outside the support", [&]()
    {
        inversionCase c({RPlus, ZeroOne}, {"Gauss", "Gauss"}, {4, 4}, {2, 2});

        for (const scalar outside : {1.05, -0.05})
        {
            pointDistribution points;
            points.append(0.4, {1e-4, 0.25});
            points.append(0.6, {2e-4, outside});

            const bool inverted = c.inverter->invert(c.moments(points));
            const pointDistribution nodes(c.nodes());

            bool atEnd = inverted && nodes.weights.size() >= 2;
            label nAtEnd = 0;

            forAll(nodes.weights, i)
            {
                if (nodes.points[i][0] > 1.5e-4)
                {
                    nAtEnd++;
                    atEnd =
                        atEnd
                     && nodes.points[i][1] == (outside > 1 ? 1.0 : 0.0);
                }
            }

            OStringStream what;
            what<< "mean of " << outside;

            check(atEnd && nAtEnd == 1, what.str() + ", one node at the end");
            check(c.inverter->nClipped() == 1, what.str() + ", counted once");
        }
    });

    run("Conditional means at the end of the support", [&]()
    {
        inversionCase c({RPlus, ZeroOne}, {"Gauss", "Gauss"}, {4, 4}, {2, 2});

        Random rnd(99);
        label nReported = 0;
        scalar e = 0;

        for (label i = 0; i < 10000; i++)
        {
            pointDistribution points;
            points.append
            (
                pow(10, 5 + 4*rnd.globalSample01<scalar>()),
                {5e-6*(1 + rnd.globalSample01<scalar>()), 0}
            );
            points.append
            (
                pow(10, 5 + 4*rnd.globalSample01<scalar>()),
                {1e-4*(1 + rnd.globalSample01<scalar>()), 2.0/7.0}
            );

            const multivariateMomentSet m(c.moments(points));

            e = max(e, c.inverter->invert(m) ? c.error(m, {4, 4}) : GREAT);
            nReported += c.inverter->nClipped();
        }

        Info<< "  largest error = " << e << ", reported = " << nReported
            << endl;

        check(nReported == 0, "not counted");
        check(e < 1e-10, "every moment");
    });

    // The second size has the conditional moments (1, 0.5, 0.2, 0.1), of a
    // negative variance, -0.05: the node at the mean gives a second moment
    // of 0.25, the part lost being the same on every support
    run("Conditional moments of no distribution", [&]()
    {
        for (const supportType support : {ZeroOne, RPlus, R})
        {
            inversionCase c
            (
                {RPlus, support}, {"Gauss", "Gauss"}, {4, 4}, {2, 2}
            );

            const scalarList w({0.4, 0.6});
            const scalarList x({1e-4, 2e-4});
            const List<scalarList> y
            ({
                {1, 0.3, 0.1, 0.037},
                {1, 0.5, 0.2, 0.1}
            });

            multivariateMomentSet m(c.emptySet());

            for (const labelList& order : c.momentOrders)
            {
                forAll(w, i)
                {
                    m(order) += w[i]*pow(x[i], order[0])*y[i][order[1]];
                }
            }

            const word name(supportTypeToWord(support));

            check
            (
                c.inverter->invert(m) && c.error(m, {4, 2}) < 1e-10,
                "the moments below it, " + name
            );
            check
            (
                c.inverter->beyondMomentSpace() && !c.inverter->nClipped(),
                "recorded, " + name
            );

            // The largest part of a moment lost, over what the nodes give
            scalar lost = 0;

            for (const label k : {0, 1})
            {
                for (const label q : {2, 3})
                {
                    const scalar d =
                        w[1]*pow(x[1], k)*mag(pow(0.5, q) - y[1][q]);

                    lost = max(lost, d/(m(labelList({k, q})) + d));
                }
            }

            check
            (
                mag(c.inverter->momentSpaceExcess()/lost - 1) < 1e-10,
                "the part of the moment lost, " + name
            );

            check
            (
                c.inverter->invert(c.moments(twoByTwo(1e-4)))
             && !c.inverter->beyondMomentSpace()
             && c.inverter->momentSpaceExcess() == 0,
                "not recorded for the next set, " + name
            );
        }
    });

    // Four nodes for two sizes: those of the weight of round-off, or next to
    // another, have conditional moments that round-off puts outside the
    // moment space, and the moments of the set are kept
    run("Fewer sizes than nodes, moments perturbed by round-off", [&]()
    {
        for (const supportType support : {ZeroOne, RPlus, R})
        {
            inversionCase c
            (
                {RPlus, support}, {"Gauss", "Gauss"}, {8, 4}, {4, 2}
            );

            Random rnd(2468);
            label nReported = 0;
            label nClipped = 0;
            scalar largest = 0;
            scalar e = 0;

            for (label i = 0; i < 2000; i++)
            {
                multivariateMomentSet m
                (
                    c.moments
                    (
                        twoByTwo(1e-4*(0.5 + rnd.globalSample01<scalar>()))
                    )
                );

                forAll(m, mi)
                {
                    m[mi] *= 1 + 2e-15*(rnd.globalSample01<scalar>() - 0.5);
                }

                const scalar error =
                    c.inverter->invert(m) ? c.error(m, {4, 4}) : GREAT;

                e = max(e, error);

                // With boundaryTolerance at 1e-12
                nReported +=
                    c.inverter->beyondMomentSpace() && error < 1e-12;
                nClipped += c.inverter->nClipped() > 0;
                largest = max(largest, c.inverter->momentSpaceExcess());
            }

            const word name(supportTypeToWord(support));

            Info<< "  " << name << " recorded with no moment lost = "
                << nReported
                << ", clipped = " << nClipped
                << ", largest excess = " << largest
                << ", largest error = " << e << endl;

            check(nReported == 0 && nClipped == 0, "nothing recorded, " + name);
            check(e < 1e-10, "every moment, " + name);
        }
    });

    run("Three coordinates, random sets", [&]()
    {
        const List<wordList> rules
        ({
            {"Gauss", "Gauss", "Gauss"},
            {"Gauss", "Gauss", "GQMOM"}
        });

        for (const wordList& rule : rules)
        {
            const label n = rule[2] == "Gauss" ? 2 : 3;

            inversionCase c
            (
                {RPlus, RPlus, ZeroOne}, rule, {4, 4, 4}, {2, 2, n}
            );

            Random rnd(1357);
            scalar e = 0;
            scalar eOne = 0;
            scalar eLow = 0;
            label nReported = 0;
            label nNotClipped = 0;

            auto point = [&](const scalar low, const scalar high)
            {
                return low + (high - low)*rnd.globalSample01<scalar>();
            };

            for (label i = 0; i < 1000; i++)
            {
                pointDistribution points;
                pointDistribution onePoint;
                pointDistribution outside;

                for (const scalar x : {point(0.5, 1), point(1.5, 3)})
                {
                    // One value of y at each x: its other node is empty
                    const scalar y = point(0.5, 1);

                    for (const scalar yj : {y, y + point(0.5, 2)})
                    {
                        for (const scalar z : {point(0, 0.4), point(0.6, 1)})
                        {
                            const scalar w = point(0.1, 1);

                            points.append(w, {x, yj, z});
                            onePoint.append(w, {x, y, z});

                            // All of z at 1.2 for one node of x and y
                            const bool out = x > 1.25 && yj > y;
                            outside.append(w, {x, yj, out ? 1.2 : z});
                        }
                    }
                }

                const multivariateMomentSet m(c.moments(points));
                e = max
                (
                    e, c.inverter->invert(m) ? c.error(m, {4, 4, 4}) : GREAT
                );
                nReported +=
                    c.inverter->beyondMomentSpace() || c.inverter->nClipped();

                const multivariateMomentSet mOne(c.moments(onePoint));
                eOne = max
                (
                    eOne,
                    c.inverter->invert(mOne)
                  ? c.error(mOne, {4, 4, 4})
                  : GREAT
                );
                nReported +=
                    c.inverter->beyondMomentSpace() || c.inverter->nClipped();

                const multivariateMomentSet mOut(c.moments(outside));
                eLow = max
                (
                    eLow,
                    c.inverter->invert(mOut) ? c.error(mOut, {4, 4, 1}) : GREAT
                );
                nNotClipped += c.inverter->nClipped() != 1;
            }

            const string name(rule[0] + " " + rule[1] + " " + rule[2]);

            Info<< "  " << name.c_str() << " largest error = " << e
                << ", of one y at each x = " << eOne
                << ", reported = " << nReported
                << ", outside: not counted once = " << nNotClipped
                << ", largest error of x and y = " << eLow << endl;

            check(e < 1e-10, "every moment, " + name);
            check(eOne < 1e-10, "every moment, one y at each x, " + name);
            check(nReported == 0, "no set reported, " + name);
            check(eLow < 1e-10, "x and y, a mean of z outside, " + name);
            check(nNotClipped == 0, "that mean counted once, " + name);
        }
    });

    // The law of y linear in x and that of z linear in y: the conditional
    // moments at the nodes GQMOM adds are realizable
    run("Three coordinates, GQMOM in each", [&]()
    {
        const pointDistribution xy(linearMixture());
        pointDistribution points;

        forAll(xy.weights, i)
        {
            const scalar x = xy.points[i][0];
            const scalar y = xy.points[i][1];
            const scalar lambda = 0.2 + 0.5*y;

            for (const scalar z : {0.5, 1.0, 2.0})
            {
                points.append(xy.weights[i]*(1 - lambda)/3, {x, y, z});
                points.append(xy.weights[i]*lambda/3, {x, y, z + 1.5});
            }
        }

        inversionCase c
        (
            {RPlus, ZeroOne, RPlus},
            {"GQMOM", "GQMOM", "GQMOM"},
            {4, 4, 4},
            {3, 3, 3}
        );
        const multivariateMomentSet m(c.moments(points));

        const bool inverted = c.inverter->invert(m);
        const scalar e = c.error(m, {4, 4, 4});

        Info<< "  largest error = " << e << endl;

        check(inverted && e < 1e-10, "every moment");
        check(c.nodes().weights.size() == 27, "as many nodes as declared");
    });

    run("A set after another", [&]()
    {
        inversionCase c({RPlus, ZeroOne}, {"GQMOM", "GQMOM"}, {4, 4}, {3, 3});

        pointDistribution oneSize;
        oneSize.append(0.5, {1.5, 0.2});
        oneSize.append(0.5, {1.5, 0.8});

        const multivariateMomentSet m(c.moments(linearMixture()));

        const bool first = c.inverter->invert(m);
        const pointDistribution before(c.nodes());

        bool same = first && before.weights.size() == 9;

        // Fewer nodes, none, then a set the inversion refuses
        multivariateMomentSet refusedSet(m);
        refusedSet(labelList({1, 0})) = -1;

        for
        (
            const multivariateMomentSet& other
          : {c.moments(oneSize), c.emptySet(), refusedSet}
        )
        {
            c.inverter->invert(other);

            same = same && c.inverter->invert(m);
            const pointDistribution after(c.nodes());

            same =
                same
             && after.weights == before.weights
             && after.points == before.points;
        }

        check(same, "the same nodes to the bit");
    });

    run("A conditional mean of zero on R", [&]()
    {
        inversionCase c({RPlus, R}, {"Gauss", "Gauss"}, {4, 4}, {2, 2});

        pointDistribution points;
        points.append(0.25, {1, -1});
        points.append(0.25, {1, 1});
        points.append(0.5, {2, 0});

        const multivariateMomentSet m(c.moments(points));
        const bool inverted = c.inverter->invert(m);
        const pointDistribution nodes(c.nodes());

        scalar e = 0;

        for (const labelList& order : c.momentOrders)
        {
            e = max(e, mag(nodes.moment(order) - m(order)));
        }

        check(inverted && e < 1e-12, "every moment");
        check
        (
            !c.inverter->beyondMomentSpace() && !c.inverter->nClipped(),
            "not recorded"
        );
    });

    run("Negative velocities", [&]()
    {
        inversionCase c({R, R}, {"GQMOM", "GQMOM"}, {4, 4}, {3, 3});

        pointDistribution points;
        points.append(0.3, {-1, -2});
        points.append(0.2, {-1, 1});
        points.append(0.3, {1, -2});
        points.append(0.2, {1, 1});

        multivariateMomentSet m(c.moments(points));

        const bool inverted = c.inverter->invert(m);
        const pointDistribution nodes(c.nodes());

        scalar e = 0;

        for (const labelList& order : c.momentOrders)
        {
            e = max(e, mag(nodes.moment(order) - m(order)));
        }

        check(inverted && e < 1e-10, "every moment");
    });

    run("Cases refused when the inversion is built", [&]()
    {
        refused("one support for every coordinate", [&]()
        {
            inversionCase c({RPlus}, {"Gauss", "Gauss"}, {4, 4}, {2, 2});
        });

        refused("two moments or more in every direction", [&]()
        {
            inversionCase c
            (
                {RPlus, ZeroOne}, {"Gauss", "Gauss"}, {4, 1}, {2, 1}
            );
        });

        refused("not those the rule of the direction gives", [&]()
        {
            inversionCase c
            (
                {RPlus, ZeroOne}, {"Gauss", "Gauss"}, {4, 4}, {1, 2}
            );
        });

        refused("not those the rule of the direction gives", [&]()
        {
            inversionCase c
            (
                {RPlus, ZeroOne}, {"Gauss", "Gauss"}, {4, 4}, {3, 2}
            );
        });

        refused("not those the rule of the direction gives", [&]()
        {
            inversionCase c
            (
                {RPlus, ZeroOne}, {"Gauss", "GaussRadau"}, {4, 5}, {2, 2}
            );
        });

        refused("as many pure moments as nodes", [&]()
        {
            const List<supportType> supports({RPlus, ZeroOne});
            const labelListList orders
            (
                inversionCase::orders({3, 4}, {3, 2})
            );
            const labelListList nodes
            ({
                {0, 0}, {0, 1}, {1, 0}, {1, 1},
                {2, 0}, {2, 1}, {3, 0}, {3, 1}
            });
            const labelList velocityIndexes({-1});

            multivariateMomentInversions::conditional inverter
            (
                inversionCase::inversionDict(supports, {"GQMOM", "Gauss"}, ""),
                orders,
                nodes,
                velocityIndexes
            );
        });

        refused("a moment the set does not hold", [&]()
        {
            const List<supportType> supports({RPlus, ZeroOne});
            const labelListList orders
            ({
                {0, 0}, {1, 0}, {2, 0}, {3, 0}, {0, 1}, {0, 2}, {1, 2}
            });
            const labelListList nodes({{0, 0}, {1, 0}});
            const labelList velocityIndexes({-1});

            multivariateMomentInversions::conditional inverter
            (
                inversionCase::inversionDict(supports, {"Gauss", "Gauss"}, ""),
                orders,
                nodes,
                velocityIndexes
            );
        });

        refused("every combination of the nodes", [&]()
        {
            const List<supportType> supports({RPlus, ZeroOne});
            const labelListList orders
            (
                inversionCase::orders({4, 4}, {2, 2})
            );
            const labelListList nodes({{0, 0}, {0, 1}, {1, 1}});
            const labelList velocityIndexes({-1});

            multivariateMomentInversions::conditional inverter
            (
                inversionCase::inversionDict(supports, {"Gauss", "Gauss"}, ""),
                orders,
                nodes,
                velocityIndexes
            );
        });
    });

    if (nFailed)
    {
        FatalErrorInFunction
            << nFailed << " checks failed" << nl
            << exit(FatalError);
    }

    Info<< "\nEnd\n" << endl;

    return 0;
}


// ************************************************************************* //
