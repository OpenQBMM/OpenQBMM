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
    Test-ConditionalMeansMomentInversion

Description
    Test the inversion of a distribution in one primary coordinate and
    coordinates conditioned on it, each carried by its mean at every node.

    A distribution of that form, n nodes of the primary coordinate each
    carrying one value of every other coordinate, is its own quadrature, so
    the inversion recovers its nodes and every moment of it. Each check
    builds one from known nodes, with the moment set the inversion builds
    from counts, inverts it and compares the weights (to 1e-10 of the
    largest), the primary abscissae and the conditioned values (to 1e-10,
    relative above one, absolute below), and the number of clipped values:

    - a mixture fraction with two compositions, every coordinate on [0, 1];
    - a primary coordinate on the reals and on the positive reals;
    - a size with a conditioned scalar and a conditioned velocity, the
      scalar carried from the zeroth order of the size and from the first,
      as the enthalpy of bubbles is, shared out by mass;
    - a node carrying less than smallM0, which takes the cell mean while
      the others are recovered, with the lowest moment of the scalar kept;
    - conditioned values outside [0, 1] or below zero, which are clipped to
      the support of their dimension and counted, with the lowest moment
      kept, and left alone on the reals;
    - the generalized quadrature (GQMOM) on a mixture fraction, whose
      additional nodes carry the conditioned scalars as the regular ones;
    - one inversion on a cell whose generalized quadrature has all its
      nodes and then on one that has fewer, which must keep no node of the
      cell before it;
    - the selection of the inversion by both of its names.

    The test is self-contained and reads nothing from the disk.

\*---------------------------------------------------------------------------*/

#include "argList.H"
#include "IStringStream.H"
#include "conditionalMeansMomentInversion.H"
#include "multivariateMomentSet.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- Number of checks made, and of those that failed
label nChecks = 0;
label nFailed = 0;

//- Count a check and report it; a failure stops the test at the end
void check(const word& name, const bool ok, const string& detail = "")
{
    nChecks++;

    if (ok)
    {
        Info<< "    passed: " << name << nl;
    }
    else
    {
        nFailed++;
        Info<< "    FAILED: " << name << " " << detail.c_str() << nl;
    }
}


//- Whether a and b agree to tol, relative above one and absolute below
bool near(const scalar a, const scalar b, const scalar tol = 1e-10)
{
    return mag(a - b) <= tol*max(1.0, max(mag(a), mag(b)));
}


//- The dictionary of the inversion, of the given type and univariate rule
dictionary inversionDict
(
    const word& type = "conditionalMeans",
    const string& quadrature = "univariateMomentInversion Gauss;"
)
{
    return dictionary
    (
        IStringStream
        (
            "type " + type + ";"
            "basicQuadrature { " + quadrature + " }"
        )()
    );
}


//- A distribution of nodes of the primary coordinate xs with weights ws,
//  each carrying the value phis[d][node] of conditioned dimension d + 1
struct Distribution
{
    scalarList ws;
    scalarList xs;
    List<scalarList> phis;
};


//- The moments of a distribution for the given orders
multivariateMomentSet momentsOf
(
    const Distribution& dist,
    const labelListList& orders,
    const List<supportType>& supports
)
{
    multivariateMomentSet moments(orders.size(), orders, supports, SMALL, 0);

    forAll(orders, mi)
    {
        const labelList& order = orders[mi];
        scalar m = 0;

        forAll(dist.ws, nodei)
        {
            scalar c = dist.ws[nodei]*pow(dist.xs[nodei], order[0]);

            forAll(dist.phis, d)
            {
                c *= pow(dist.phis[d][nodei], order[d + 1]);
            }

            m += c;
        }

        moments(order) = m;
    }

    return moments;
}


//- Invert a distribution and compare what comes out with what is
//  expected: the weights, the primary abscissae and the conditioned values,
//  the velocity ones among them given by velocityIndexes
void recover
(
    const word& name,
    const Distribution& dist,
    const List<supportType>& supports,
    const label nScalars,
    const labelList& velocityIndexes,
    const List<scalarList>& expected,
    const label expectedClipped = 0,
    const label lowestScalarOrder = 0
)
{
    Info<< nl << name << nl;

    const label nVelocities =
        (velocityIndexes.size() == 1 && velocityIndexes[0] < 0)
      ? 0
      : velocityIndexes.size();

    labelListList orders;
    labelListList nodes;

    multivariateMomentInversions::conditionalMeans::momentOrdersAndNodes
    (
        2*dist.ws.size(),
        dist.ws.size(),
        nScalars,
        nVelocities,
        lowestScalarOrder,
        orders,
        nodes
    );

    const multivariateMomentSet moments(momentsOf(dist, orders, supports));

    multivariateMomentInversions::conditionalMeans inverter
    (
        inversionDict(), orders, nodes, velocityIndexes
    );

    check("the inversion succeeds", inverter.invert(moments));

    const mappedScalarList& weights = inverter.weights();
    const mappedList<scalarList>& abscissae = inverter.abscissae();
    const mappedVectorList& velocities = inverter.velocityAbscissae();

    bool weightsOk = true;
    bool primaryOk = true;
    bool conditionedOk = true;

    forAll(nodes, nodei)
    {
        // The weights are compared relative to the largest, since those of
        // a distribution can be of any scale
        weightsOk =
            weightsOk
         && mag(weights[nodei] - dist.ws[nodei]) <= 1e-10*max(dist.ws);

        primaryOk = primaryOk && near(abscissae[nodei][0], dist.xs[nodei]);

        label scalari = 1;
        label velocityi = 0;

        forAll(expected, d)
        {
            const label dimi = d + 1;
            const bool isVelocity = velocityIndexes.found(dimi);

            const scalar value =
                isVelocity
              ? velocities[nodei][velocityi++]
              : abscissae[nodei][scalari++];

            if (!near(value, expected[d][nodei]))
            {
                conditionedOk = false;

                Info<< "        node " << nodei << ", dimension " << dimi
                    << ": " << value << ", expected " << expected[d][nodei]
                    << nl;
            }
        }
    }

    check("the weights", weightsOk);
    check("the primary abscissae", primaryOk);
    check("the conditioned means", conditionedOk);
    check
    (
        "the number of clipped values",
        inverter.nClipped() == expectedClipped,
        "(" + Foam::name(inverter.nClipped()) + ", expected "
      + Foam::name(expectedClipped) + ")"
    );
}


//- The moments of order zero to nMoments - 1 of a mixture of beta
//  distributions of parameters as and bs and weights ws
scalarList betaMoments
(
    const scalarList& ws,
    const scalarList& as,
    const scalarList& bs,
    const label nMoments
)
{
    scalarList m(nMoments, Zero);

    forAll(ws, i)
    {
        scalar mk = 1;

        forAll(m, k)
        {
            m[k] += ws[i]*mk;
            mk *= (as[i] + k)/(as[i] + bs[i] + k);
        }
    }

    return m;
}


//- A mixture fraction distributed as a mixture of beta distributions,
//  inverted with nRegular regular nodes and nAdditional additional ones
//  of the generalized quadrature, with an inert scalar and a scalar
//  linear in the mixture fraction conditioned on it. Every node is an
//  environment and carries the value of the two scalars at its mixture
//  fraction, exactly (to 1e-9) as long as the moments the scalars involve
//  are transported, nRegular + nAdditional <= 2 nRegular - 1. The nodes
//  must lie inside (0, 1) with positive weights, and reproduce the moments
//  they are built from to 1e-10.
void generalized
(
    const word& name,
    const scalarList& ws,
    const scalarList& as,
    const scalarList& bs,
    const label nRegular,
    const label nAdditional,
    const bool exact
)
{
    Info<< nl << name << nl;

    const scalar inert = 0.37;
    const scalar c0 = 0.1;
    const scalar c1 = 0.8;

    const label nPrimary = 2*nRegular;
    const label nNodes = nRegular + nAdditional;

    labelListList orders;
    labelListList nodes;

    multivariateMomentInversions::conditionalMeans::momentOrdersAndNodes
    (
        nPrimary, nNodes, 2, 0, 0, orders, nodes
    );

    check
    (
        "as many conditional moments of a scalar as nodes",
        orders.size() == nPrimary + 2*nNodes && nodes.size() == nNodes
    );

    // The moments of the distribution itself, as the transport of a
    // scalar gives them: the ones beyond the transported moments of the
    // mixture fraction are not the ones of the quadrature
    const scalarList m(betaMoments(ws, as, bs, max(nPrimary, nNodes + 1)));

    const List<supportType> supports
    (
        {supportType::ZeroOne, supportType::ZeroOne, supportType::ZeroOne}
    );

    multivariateMomentSet moments(orders.size(), orders, supports, SMALL, 0);

    forAll(orders, mi)
    {
        const label k = orders[mi][0];

        moments(orders[mi]) =
            orders[mi][1] == 1 ? inert*m[k]
          : orders[mi][2] == 1 ? c0*m[k] + c1*m[k + 1]
          : m[k];
    }

    multivariateMomentInversions::conditionalMeans inverter
    (
        inversionDict
        (
            "conditionalMeans",
            "univariateMomentInversion GQMOM; nAdditionalQuadraturePoints "
          + Foam::name(nAdditional) + ";"
        ),
        orders,
        nodes,
        labelList({-1})
    );

    inverter.clipToSupports(false);

    check("the inversion succeeds", inverter.invert(moments));

    const mappedScalarList& weights = inverter.weights();
    const mappedList<scalarList>& abscissae = inverter.abscissae();

    bool nodesOk = true;
    scalar inertError = 0;
    scalar linearError = 0;

    forAll(nodes, nodei)
    {
        const scalar xi = abscissae[nodei][0];

        nodesOk = nodesOk && weights[nodei] > 0 && xi > 0 && xi < 1;

        inertError = max(inertError, mag(abscissae[nodei][1] - inert));

        linearError =
            max(linearError, mag(abscissae[nodei][2] - c0 - c1*xi));
    }

    check
    (
        Foam::name(nNodes) + " nodes inside (0, 1) with positive weights",
        nodesOk
    );

    // The moments the quadrature was built from
    scalar momentError = 0;

    forAll(orders, mi)
    {
        scalar mq = 0;

        forAll(nodes, nodei)
        {
            mq +=
                weights[nodei]
               *pow(abscissae[nodei][0], orders[mi][0])
               *pow(abscissae[nodei][1], orders[mi][1])
               *pow(abscissae[nodei][2], orders[mi][2]);
        }

        momentError = max(momentError, mag(mq - moments(orders[mi])));
    }

    check
    (
        "the moments are those of the nodes",
        momentError < 1e-10,
        "(largest difference " + Foam::name(momentError) + ")"
    );

    Info<< "        inert scalar: largest difference " << inertError
        << ", linear scalar: " << linearError << nl;

    if (exact)
    {
        check("the inert scalar at every node", inertError < 1e-9);
        check("the linear scalar at every node", linearError < 1e-9);
    }
}


//- One inversion on the cells of a mesh in turn, with the generalized
//  quadrature of 2 + 1 nodes on a mixture fraction and two inert scalars:
//  a cell whose recurrence relationship is continued, three nodes, and
//  then a cell where it is not, which has fewer. The second cell must have
//  the nodes of its own quadrature and no other: their number, the sum of
//  their weights, m_0 to 1e-10, and the inert scalars at every node that
//  carries more than 1e-6 of the cell, to 1e-8. The cells that are not
//  continued are a mixture fraction beyond one, one node at one, and one
//  whose mean is within boundaryTolerance of one, the two nodes of its
//  Gauss rule.
void generalizedAfterContinued()
{
    Info<< nl << "Beta-GQMOM, 2 + 1 nodes, a cell with fewer nodes after "
        << "one with all" << nl;

    const scalar inert = 0.37;
    const scalar other = 0.5;

    const label nPrimary = 4;
    const label nNodes = 3;

    labelListList orders;
    labelListList nodes;

    multivariateMomentInversions::conditionalMeans::momentOrdersAndNodes
    (
        nPrimary, nNodes, 2, 0, 0, orders, nodes
    );

    const List<supportType> supports
    (
        {supportType::ZeroOne, supportType::ZeroOne, supportType::ZeroOne}
    );

    multivariateMomentInversions::conditionalMeans inverter
    (
        inversionDict
        (
            "conditionalMeans",
            "univariateMomentInversion GQMOM; nAdditionalQuadraturePoints 1;"
        ),
        orders,
        nodes,
        labelList({-1})
    );

    inverter.clipToSupports(false);

    const scalar eps = pow(scalar(2), -43);

    struct Cell
    {
        string name;
        scalarList m;
        label nExpectedNodes;
    };

    const scalarList continued
    (
        betaMoments
        (
            scalarList({0.3, 0.7}), scalarList({2.0, 6.0}),
            scalarList({5.0, 2.0}), nPrimary
        )
    );

    const List<Cell> cells
    ({
        {"continued", continued, 3},
        {"beyond one", scalarList({1.0, 1.001, 1.0015, 1.002}), 1},
        {"continued again", continued, 3},
        {
            "mean at one",
            scalarList({1.0, 1.0 - eps, 1.0 - 1.5*eps, 1.0 - 1.8*eps}),
            2
        }
    });

    for (const Cell& cell : cells)
    {
        multivariateMomentSet moments
        (
            orders.size(), orders, supports, SMALL, 0
        );

        forAll(orders, mi)
        {
            const label k = orders[mi][0];

            moments(orders[mi]) =
                orders[mi][1] == 1 ? inert*cell.m[k]
              : orders[mi][2] == 1 ? other*cell.m[k]
              : cell.m[k];
        }

        check
        (
            cell.name + ": the inversion succeeds",
            inverter.invert(moments)
        );

        const mappedScalarList& weights = inverter.weights();
        const mappedList<scalarList>& abscissae = inverter.abscissae();

        label nFound = 0;
        scalar sumWeights = 0;
        scalar scalarError = 0;

        forAll(nodes, nodei)
        {
            if (weights[nodei] != 0)
            {
                nFound++;
            }

            sumWeights += weights[nodei];

            if (weights[nodei] > 1e-6*cell.m[0])
            {
                scalarError =
                    max
                    (
                        scalarError,
                        max
                        (
                            mag(abscissae[nodei][1] - inert),
                            mag(abscissae[nodei][2] - other)
                        )
                    );
            }
        }

        check
        (
            cell.name + ": " + Foam::name(cell.nExpectedNodes) + " nodes",
            nFound == cell.nExpectedNodes,
            "(" + Foam::name(nFound) + ")"
        );

        check
        (
            cell.name + ": the weights sum to m_0",
            mag(sumWeights - cell.m[0]) < 1e-10,
            "(" + Foam::name(sumWeights) + ")"
        );

        check
        (
            cell.name + ": the inert scalars at the nodes",
            scalarError < 1e-8,
            "(largest difference " + Foam::name(scalarError) + ")"
        );
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::noParallel();
    #include "setRootCase.H"

    const supportType R = supportType::R;
    const supportType RPlus = supportType::RPlus;
    const supportType ZeroOne = supportType::ZeroOne;
    const labelList noVelocity({-1});

    // A mixture fraction with two compositions
    {
        Distribution dist;
        dist.ws = scalarList({0.2, 0.5, 0.3});
        dist.xs = scalarList({0.1, 0.45, 0.9});
        dist.phis = List<scalarList>
        ({
            scalarList({0.8, 0.3, 0.05}),
            scalarList({0.0, 0.6, 1.0})
        });

        recover
        (
            "A mixture fraction with two compositions, all on [0, 1]",
            dist, List<supportType>({ZeroOne, ZeroOne, ZeroOne}), 2,
            noVelocity, dist.phis
        );
    }

    // The primary coordinate on the reals and on the positive reals
    {
        Distribution dist;
        dist.ws = scalarList({0.3, 0.3, 0.4});
        dist.xs = scalarList({-1.2, 0.3, 2.0});
        dist.phis = List<scalarList>({scalarList({0.25, 0.5, 0.75})});

        recover
        (
            "A primary coordinate on the reals",
            dist, List<supportType>({R, ZeroOne}), 1, noVelocity, dist.phis
        );

        dist.xs = scalarList({0.5, 2.0, 7.0});

        recover
        (
            "A primary coordinate on the positive reals",
            dist, List<supportType>({RPlus, ZeroOne}), 1, noVelocity,
            dist.phis
        );
    }

    // A size, with a scalar and a velocity conditioned on it: the scalar
    // is stored with the abscissae and the velocity with the velocities
    {
        Distribution dist;
        dist.ws = scalarList({1e6, 2e6, 5e5});
        dist.xs = scalarList({1e-4, 3e-4, 8e-4});
        dist.phis = List<scalarList>
        ({
            scalarList({0.9, 0.4, 0.1}),
            scalarList({-0.3, 0.2, 1.5})
        });

        recover
        (
            "A size with a conditioned scalar and velocity",
            dist, List<supportType>({RPlus, ZeroOne, R}), 1,
            labelList({2}), dist.phis
        );

        // The scalar carried from the first order of the size, <x phi>,
        // as the enthalpy of bubbles is: the same nodes come back, the
        // velocity still from the zeroth order
        recover
        (
            "The scalar carried from the first order of the size",
            dist, List<supportType>({RPlus, R, R}), 1,
            labelList({2}), dist.phis, 0, 1
        );
    }

    // A node that carries less than smallM0 (SMALL, absolute) stays in the
    // solve, so that the others are recovered exactly, and takes the mean
    // of the cell, <phi>/m0 = 0.4610. The lowest moment of the scalar, the
    // one the transport conserves, is kept by the nodes: what that node
    // leaves of it goes to the others in proportion to their weights,
    // 0.01098 on the value of each. Its weight is small against smallM0 but
    // not against the other nodes, so the moments still resolve it.
    {
        Distribution dist;
        dist.ws = scalarList({1e-14, 5e-16, 1e-14});
        dist.xs = scalarList({0.2, 0.5, 0.8});
        dist.phis = List<scalarList>({scalarList({0.3, 0.9, 0.6})});

        recover
        (
            "A node carrying less than smallM0",
            dist, List<supportType>({ZeroOne, ZeroOne}), 1, noVelocity,
            List<scalarList>
            ({
                scalarList({0.310975609756098, 0.460975609756098, 0.610975609756098})
            })
        );
    }

    // Conditioned values outside their support are clipped to it and
    // counted, and left alone on the reals. What the clipping takes from
    // the lowest moment of the scalar goes to the nodes within their
    // support in proportion to their weights: on [0, 1] the two clipped
    // leave 0.03 of a moment of 0.53 to the middle node, of weight 0.4; on
    // the positive reals the one clipped leaves -0.03 to the two others, of
    // weight 0.7 together.
    {
        Distribution dist;
        dist.ws = scalarList({0.3, 0.4, 0.3});
        dist.xs = scalarList({0.2, 0.5, 0.8});
        dist.phis = List<scalarList>({scalarList({1.2, 0.5, -0.1})});

        recover
        (
            "Values outside [0, 1] on [0, 1]",
            dist, List<supportType>({ZeroOne, ZeroOne}), 1, noVelocity,
            List<scalarList>({scalarList({1.0, 0.575, 0.0})}), 2
        );

        recover
        (
            "The same values on the positive reals",
            dist, List<supportType>({ZeroOne, RPlus}), 1, noVelocity,
            List<scalarList>
            ({
                scalarList({1.15714285714286, 0.457142857142857, 0.0})
            }),
            1
        );

        recover
        (
            "The same values on the reals",
            dist, List<supportType>({ZeroOne, R}), 1, noVelocity,
            dist.phis, 0
        );
    }

    // The generalized quadrature on the mixture fraction: the additional
    // nodes are environments as the regular ones are
    generalized
    (
        "Beta-GQMOM, 3 + 2 nodes, a beta distribution",
        scalarList({1.0}), scalarList({2.0}), scalarList({5.0}), 3, 2, true
    );

    generalized
    (
        "Beta-GQMOM, 3 + 2 nodes, two beta distributions",
        scalarList({0.5, 0.5}), scalarList({2.0, 6.0}),
        scalarList({5.0, 2.0}), 3, 2, true
    );

    generalized
    (
        "Beta-GQMOM, 2 + 1 nodes, two beta distributions",
        scalarList({0.3, 0.7}), scalarList({2.0, 6.0}),
        scalarList({5.0, 2.0}), 2, 1, true
    );

    // More nodes than the transported moments of the mixture fraction
    // support: a warning, and scalars that are not exact, so not checked
    generalized
    (
        "Beta-GQMOM, 3 + 5 nodes, two beta distributions (a warning)",
        scalarList({0.5, 0.5}), scalarList({2.0, 6.0}),
        scalarList({5.0, 2.0}), 3, 5, false
    );

    // A cell with fewer nodes after one with all of them
    generalizedAfterContinued();

    // Both names select the same inversion
    {
        Info<< nl << "Selection by name" << nl;

        labelListList orders;
        labelListList nodes;

        multivariateMomentInversions::conditionalMeans::momentOrdersAndNodes
        (
            4, 2, 0, 1, 0, orders, nodes
        );

        forAll(wordList({"conditionalMeans", "monoKinetic"}), i)
        {
            const word type(wordList({"conditionalMeans", "monoKinetic"})[i]);

            autoPtr<multivariateMomentInversion> inverter
            (
                multivariateMomentInversion::New
                (
                    inversionDict(type), orders, nodes, labelList({1})
                )
            );

            check
            (
                type + " selects conditionalMeans",
                inverter->type() == "conditionalMeans"
            );
        }
    }

    Info<< nl;

    if (nFailed > 0)
    {
        FatalErrorInFunction
            << nFailed << " of " << nChecks << " checks failed." << nl
            << exit(FatalError);
    }

    Info<< "All " << nChecks << " checks passed" << nl << endl;

    return 0;
}

// ************************************************************************* //
