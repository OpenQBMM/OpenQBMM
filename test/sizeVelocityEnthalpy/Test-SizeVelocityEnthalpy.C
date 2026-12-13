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
    Test-SizeVelocityEnthalpy

Description
    Checks the monokinetic closure of the mass of bubbles with one enthalpy
    and one velocity at every mass node, the enthalpy conditioned on the
    mass as the velocity is.

    The distribution is a number density on the mass m of the bubbles,
    their sensible enthalpy h per unit mass and three velocity components,
    in this order. The moments of an N-node quadrature are
    \f[
        \langle m^k \rangle,\ k < 2N, \qquad
        \langle m^k h \rangle,\ 1 \le k \le N, \qquad
        \langle m^k u_i \rangle,\ k < N.
    \f]
    The lowest moment of the enthalpy, \<m h\>, is the enthalpy of the
    bubbles per unit volume, which transport conserves. The population is
    made of groups of N nodes of given masses, enthalpies and velocities,
    with number densities that are a cos^2 bump along a periodic line, or a
    plateau with cos^2 edges of the length edge, so that every moment is
    known in closed form. A node is negligible where
    its share of the mass of its cell, w m/\<m\>, is at most
    smallVelocityWeight (1e-6 by default). The errors of the enthalpies are
    relative to the span of the enthalpies of the groups, those of the
    velocities to the largest speed. The checks, selected by the case in
    system/enthalpyTestDict:

    - momentSet: the inversion with nScalars 1 builds the moments above,
      and nodes with a mass, an enthalpy and three velocity components.
    - roundTrip: the masses, enthalpies and velocities of the nodes of one
      group are recovered from its moments to 1e-8, the round-off of the
      inversion.
    - negligibleNode: a node given a share negligibleShare of the weight of
      the group has the mean enthalpy of its cell on the mass, \<m h\>/\<m\>,
      to 1e-12; the solve would give it the round-off of the moments over
      its weight. The other nodes stay within the enthalpies of the group
      to 1e-6.
    - uniform: groups that all have the enthalpy h0 are transported for a
      period, over which they overlap and separate by velocity. Every
      moment of the enthalpy stays h0 times the moment of the mass of the
      same order, to 1e-12 of its largest value, and the departure of the
      enthalpy of every node from h0, times its share of the weight of its
      cell, stays below uniformTolerance (1e-12 by default): a uniform
      temperature stays uniform.
    - conservation: the same transport with the enthalpies of the groups.
      The integrals of the moments of the mass are conserved to 1e-12 of
      their value. Those of the enthalpy are conserved to 1e-6, and \<m h\>
      to 1e-7, of the larger of their value and the largest |h| times the
      moment of the mass: the negligible nodes take the mean enthalpy of
      their cell at every inversion, which changes their share of the
      moments.
    - bounded: through the same transport, the mean enthalpy \<m h\>/\<m\> of
      every cell holding more than 1e-9 of the largest \<m\> stays within the
      enthalpies of the nodes at the start, to boundTolerance (1e-10 by
      default) of their span: transport mixes the enthalpies and creates no
      new extremes.
    - scalarBound (with scalarBound yes): the groups are transported for
      scalarBoundSteps steps (40 by default) on the fluxes of the nodes a
      solver sets (prepareNodeFluxes, setNodeFaceFluxes, limitNodeFluxes,
      updateWithNodeFluxes), once with one flux per node on every face, of
      its velocity interpolated there, and once with one on each side, of
      the velocity of the cell of the side. A side is carried where its
      flux points out of its cell. The inventory of every node and cell is
      rebuilt from the face nodes and flux(), on the sides carried: the
      enthalpy the cell ends the step with, from what it held and what
      leaves and enters it, lies within those of the node at the start in
      the cell and its neighbours and those entering, to 1e-10 of the
      span, wherever the cell ends with more than 1e-9 of the largest mass
      of a node; and the mass of the inventory has the divergence of \<m\>
      the scheme reports, to 1e-12 of the largest flux through a cell. In
      the first-order scheme every side of a face carries the enthalpy its
      cell held at the start of the step, the owner side included, which
      takes the value of its cell and not the upwind interpolation's
      (P - N) + N: no face carries an excess for the bound to draw, on any
      fluxes. Both are checked exactly: every side carried leaves with the
      enthalpy of its cell, and scalarsBounded() is zero at every step.
      With partingStreams yes, a third run takes one flux on each side of
      the velocities of the nodes times the sign of sin(6 pi x + 0.3),
      streams that part and meet three times along the line, where cells
      drain through both of their faces. The cells where the bound acts
      are reported.
      With boundFrontGroups, the same for boundFrontSteps steps (20 by
      default) at the Courant number boundFrontCo, on a group of heavier
      and hotter bubbles whose number rises over a few cells, its edges,
      among groups whose enthalpy varies along the line. Where the front
      enters a cell, a node of the zeta scheme takes more than two thirds
      of its mass out of the cell through faces whose enthalpy is
      reconstructed: on the faces as set, the enthalpy the cell ends the
      step with leaves its bounds by more than 1e-6 of the span in a step
      where the weight limiter cuts nothing, and the bound acts in every
      such step. In every step, after limitNodeFluxes, the inventory lies
      within the bounds and its mass has the divergence of \<m\>, and the
      integral of \<m h\> is conserved to 1e-7 of its scale. The cells
      the weight limiter cuts are reported.
    - accuracy (with accuracyGroups): groups that all move at one velocity
      are translated for one period at the Courant number accuracyCo, so
      that the exact solution is the initial state. The L1 errors of the
      moments of the mass and of those of the enthalpy with the scheme of
      the case must be below accuracyRatio and enthalpyAccuracyRatio times
      those of the first-order kinetic scheme on the same mesh. With
      accuracyProfile yes the profiles of \<m\> and \<m h\> are written to
      profile.\<scheme\>.

    The default tolerances of uniform and bounded are those of the
    first-order scheme; the case of another scheme gives its own.

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "supportType.H"
#include "quadratureApproximations.H"
#include "velocityMomentAdvection.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * The groups * * * * * * * * * * * * * * * //

//- A group of nodes: their masses, enthalpies and velocities, and number
//  densities that are a cosine bump along x, or a plateau with cosine
//  edges of the length edge
struct group
{
    scalar centre;
    scalar width;
    scalar edge;
    scalarList weights;
    scalarList masses;
    scalarList enthalpies;
    List<vector> velocities;

    group()
    :
        centre(0), width(0), edge(0)
    {}

    group(const dictionary& dict)
    :
        centre(dict.get<scalar>("centre")),
        width(dict.get<scalar>("width")),
        edge(dict.getOrDefault<scalar>("edge", 0.5*width)),
        weights(dict.get<scalarList>("weights")),
        masses(dict.get<scalarList>("masses")),
        enthalpies(dict.get<scalarList>("enthalpies")),
        velocities(dict.get<List<vector>>("velocities"))
    {}

    //- The shape of the bump at x on the unit periodic interval: one on
    //  the plateau, cos^2 over the edges, the cos^2 bump of the width where
    //  the edges are half of it
    scalar bump(const scalar x) const
    {
        scalar d = x - centre;
        d -= std::round(d);

        if (mag(d) >= 0.5*width)
        {
            return 0;
        }

        const scalar plateau = 0.5*width - edge;

        if (plateau <= 0)
        {
            return sqr(Foam::cos(constant::mathematical::pi*d/width));
        }

        if (mag(d) <= plateau)
        {
            return 1;
        }

        return
            sqr
            (
                Foam::cos
                (
                    0.5*constant::mathematical::pi*(mag(d) - plateau)/edge
                )
            );
    }

    //- The moment at x of the orders of the mass, of the enthalpy and of
    //  the three velocity components
    scalar moment(const scalar x, const labelList& order) const
    {
        const scalar b = bump(x);
        scalar m = 0;

        forAll(weights, nodei)
        {
            scalar mi =
                weights[nodei]*b
               *pow(masses[nodei], order[0])
               *pow(enthalpies[nodei], order[1]);

            for (label cmpt = 0; cmpt < 3; cmpt++)
            {
                mi *= pow(velocities[nodei][cmpt], order[cmpt + 2]);
            }

            m += mi;
        }

        return m;
    }
};


//- The groups of a list in a dictionary
List<group> readGroups(const dictionary& dict, const word& name)
{
    const List<dictionary> dicts(dict.lookup(name));
    List<group> groups(dicts.size());

    forAll(dicts, gi)
    {
        groups[gi] = group(dicts[gi]);
    }

    return groups;
}


//- The largest departure of the enthalpy a node ends a step with in a cell
//  from the bounds of the cell, as a share of the span, and where: the
//  step, the cell and the node (at); the enthalpy it ends with, its two
//  bounds and the enthalpy held, the mass held, leaving and entering, and
//  the largest difference, over the span, of the enthalpy of a face the
//  cell drains through from the one it held (data)
struct departure
{
    scalar value;
    labelList at;
    scalarList data;

    departure()
    :
        value(-GREAT),
        at(3, label(-1)),
        data(8, Zero)
    {}

    void merge(const departure& d)
    {
        if (d.value > value)
        {
            *this = d;
        }
    }
};


//- The index of a moment order in the set, or -1
label indexOf(const labelListList& orders, const labelList& order)
{
    forAll(orders, mi)
    {
        if (orders[mi] == order)
        {
            return mi;
        }
    }

    return -1;
}


//- Whether a moment order is one of the enthalpy
bool isEnthalpyOrder(const labelList& order)
{
    return order[1] > 0;
}


//- Whether a moment order is one of the mass alone
bool isSizeOrder(const labelList& order)
{
    return order[1] + order[2] + order[3] + order[4] == 0;
}


// * * * * * * * * * * * * * * * * * * Main * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    IOdictionary testDict
    (
        IOobject
        (
            "enthalpyTestDict",
            runTime.system(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const List<group> groups(readGroups(testDict, "groups"));
    const label nNodes = groups[0].weights.size();

    // The density of the bubbles, from which a quadrature on the mass
    // computes the diameter of its nodes
    volScalarField rho
    (
        IOobject
        (
            "thermo:rho.air",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("rho", dimDensity, 1.4)
    );

    // The mass on the positive reals, the enthalpy and the velocities on
    // the reals
    const List<supportType> supports(5, supportType::R);

    velocityQuadratureApproximation q("air", mesh, supports);
    volVelocityMomentFieldSet& m = q.moments();

    const labelListList orders(q.momentOrders());
    const scalar smallM0 = q.smallM0();
    const label nCells = mesh.nCells();

    // The position of a cell on the unit line
    const scalar dx =
        (gMax(mesh.C().primitiveField().component(vector::X))
       - gMin(mesh.C().primitiveField().component(vector::X)))
       /scalar(nCells - 1);

    const scalar x0 =
        gMin(mesh.C().primitiveField().component(vector::X)) - 0.5*dx;

    const scalar length = scalar(nCells)*dx;

    auto xOf = [&](const label celli)
    {
        return (mesh.C()[celli].x() - x0)/length;
    };

    // Every moment of every cell from the groups
    auto setGroups = [&](const List<group>& gs)
    {
        forAll(mesh.C(), celli)
        {
            const scalar x = xOf(celli);

            forAll(m, mi)
            {
                scalar value = 0;

                forAll(gs, gi)
                {
                    value += gs[gi].moment(x, orders[mi]);
                }

                m[mi][celli] = value;
            }
        }

        forAll(m, mi)
        {
            m[mi].correctBoundaryConditions();
        }
    };

    label nTested = 0;
    label nFailed = 0;

    auto check = [&](const bool passed, const string& what)
    {
        nTested++;

        if (passed)
        {
            Info<< "  passed: " << what.c_str() << endl;
        }
        else
        {
            nFailed++;
            Info<< "  FAILED: " << what.c_str() << endl;
        }
    };

    // The scales the checks measure against
    scalar hMin = GREAT;
    scalar hMax = -GREAT;
    scalar Umax = 0;
    scalar wMax = 0;

    forAll(groups, gi)
    {
        forAll(groups[gi].weights, nodei)
        {
            hMin = min(hMin, groups[gi].enthalpies[nodei]);
            hMax = max(hMax, groups[gi].enthalpies[nodei]);
            Umax = max(Umax, mag(groups[gi].velocities[nodei]));
            wMax = max(wMax, groups[gi].weights[nodei]);
        }
    }

    const scalar hSpan = hMax - hMin;

    Info<< nl << groups.size() << " groups of " << nNodes << " nodes over "
        << nCells << " cells, smallM0 = " << smallM0 << nl << endl;


    // * * * * * * * * * * * * * * The moment set * * * * * * * * * * * * * //

    Info<< "The moment set" << endl;

    {
        // \<m^k\> for k < 2N, then \<m^k h\> for 1 <= k <= N and \<m^k u_i\>
        // for k < N
        labelListList expected;

        for (label k = 0; k < 2*nNodes; k++)
        {
            expected.append(labelList({k, 0, 0, 0, 0}));
        }

        for (label dimi = 1; dimi < 5; dimi++)
        {
            const label k0 = dimi == 1 ? 1 : 0;

            for (label k = k0; k < k0 + nNodes; k++)
            {
                labelList order({k, 0, 0, 0, 0});
                order[dimi] = 1;
                expected.append(order);
            }
        }

        bool allFound = orders.size() == expected.size();

        forAll(expected, i)
        {
            allFound = allFound && indexOf(orders, expected[i]) != -1;
        }

        check
        (
            allFound,
            "the moments of the mass up to order 2N - 1, and those of the "
            "enthalpy and of every velocity component times the mass up to "
            "order N - 1"
        );

        const volVelocityNode& node0 = q.nodes()[0];

        check
        (
            q.nodes().size() == nNodes
         && node0.scalarIndexes().size() == 2
         && node0.sizeIndex() == 0
         && node0.velocityIndexes().size() == 3,
            "every node has a mass, an enthalpy and a velocity"
        );
    }


    // The nodes of a cell in the order of increasing mass
    auto sortedNodes = [&](const label celli)
    {
        labelList order(identity(nNodes));

        std::sort
        (
            order.begin(),
            order.end(),
            [&](const label a, const label b)
            {
                return
                    q.nodes()[a].abscissae()[0][celli]
                  < q.nodes()[b].abscissae()[0][celli];
            }
        );

        return order;
    };


    // * * * * * * * * * * * * * * The inversion * * * * * * * * * * * * * //

    Info<< nl << "The nodes of one group" << endl;

    {
        setGroups(List<group>({groups[0]}));
        q.updateQuadrature();

        scalar massError = 0;
        scalar enthalpyError = 0;
        scalar velocityError = 0;

        const group& g = groups[0];

        forAll(mesh.C(), celli)
        {
            if (g.bump(xOf(celli)) < 1e-3)
            {
                continue;
            }

            const labelList sorted(sortedNodes(celli));

            forAll(sorted, i)
            {
                const volVelocityNode& node = q.nodes()[sorted[i]];

                massError =
                    max
                    (
                        massError,
                        mag(node.abscissae()[0][celli] - g.masses[i])
                       /g.masses[i]
                    );

                enthalpyError =
                    max
                    (
                        enthalpyError,
                        mag(node.abscissae()[1][celli] - g.enthalpies[i])
                       /hSpan
                    );

                velocityError =
                    max
                    (
                        velocityError,
                        mag(node.velocityAbscissae()[celli] - g.velocities[i])
                       /Umax
                    );
            }
        }

        Info<< "    largest relative errors: mass " << massError
            << ", enthalpy " << enthalpyError << ", velocity "
            << velocityError << endl;

        check(massError < 1e-8, "the masses of the nodes are recovered");
        check(enthalpyError < 1e-8, "the enthalpies of the nodes are recovered");
        check(velocityError < 1e-8, "the velocities of the nodes are recovered");
    }


    Info<< nl << "A node that carries a negligible share of its cell" << endl;

    // With one node the whole population of a cell is the node, and
    // nothing is negligible
    if (nNodes == 1)
    {
        Info<< "    one node carries all of its cell: not checked" << endl;
    }
    else
    {
        const scalar share = testDict.get<scalar>("negligibleShare");

        group g(groups[0]);
        g.weights[0] = share*sum(groups[0].weights);

        setGroups(List<group>({g}));
        q.updateQuadrature();

        // The mean on the mass, \<m h\>/\<m\>, the weight the enthalpy is
        // carried with
        labelList meanOrder({1, 1, 0, 0, 0});
        const label hi = indexOf(orders, meanOrder);
        const label m0i = indexOf(orders, labelList({0, 0, 0, 0, 0}));
        const label m1i = indexOf(orders, labelList({1, 0, 0, 0, 0}));

        scalar meanError = 0;
        scalar outside = 0;
        label nCellsChecked = 0;

        forAll(mesh.C(), celli)
        {
            if (g.bump(xOf(celli)) < 0.1)
            {
                continue;
            }

            nCellsChecked++;

            const scalar m0 = m[m0i][celli];
            const scalar meanH = m[hi][celli]/m[m1i][celli];

            forAll(q.nodes(), nodei)
            {
                const volVelocityNode& node = q.nodes()[nodei];
                const scalar w = node.weight()[celli];
                const scalar h = node.abscissae()[1][celli];

                if (w <= 1e-10*m0)
                {
                    meanError = max(meanError, mag(h - meanH)/hSpan);
                }
                else
                {
                    outside =
                        max
                        (
                            outside,
                            max(h - max(g.enthalpies), min(g.enthalpies) - h)
                           /hSpan
                        );
                }
            }
        }

        Info<< "    " << nCellsChecked << " cells; the negligible node "
            << "differs from the mean of the cell by " << meanError
            << " of the span, the others are outside the enthalpies of the "
            << "group by at most " << outside << endl;

        check
        (
            meanError < 1e-12,
            "the negligible node has the mean enthalpy of its cell"
        );

        check
        (
            outside < 1e-6,
            "the others keep enthalpies within those of the group"
        );
    }


    // * * * * * * * * * * * * * * * Transport * * * * * * * * * * * * * * //

    const dictionary& schemeDict = q.subDict("momentAdvection");

    const scalar Co = testDict.get<scalar>("Co");
    const label nSteps = label(scalar(nCells)/Co + 0.5);

    // The step at the Courant number of the case, that of the fastest node
    q.updateQuadrature();
    const scalar deltaT = Co*dx/Umax;

    auto integrals = [&]()
    {
        scalarList sums(m.size(), Zero);

        forAll(m, mi)
        {
            sums[mi] = gSum(m[mi].primitiveField()*mesh.V());
        }

        return sums;
    };

    // Transport for a period, with a function called after every step
    auto run = [&](const std::function<void()>& afterStep)
    {
        autoPtr<velocityMomentAdvection> advection
        (
            velocityMomentAdvection::New(schemeDict, q, supports)
        );

        runTime.setDeltaT(deltaT);

        for (label stepi = 0; stepi < nSteps; stepi++)
        {
            runTime++;

            q.updateQuadrature();
            advection().update();

            const PtrList<volScalarField>& div = advection().divMoments();

            forAll(m, mi)
            {
                m[mi].primitiveFieldRef() -= deltaT*div[mi].primitiveField();
                m[mi].correctBoundaryConditions();
            }

            afterStep();
        }

        q.updateQuadrature();
    };


    Info<< nl << "Transport of a uniform enthalpy at Co = " << Co << " for "
        << nSteps << " steps" << endl;

    {
        const scalar h0 = testDict.get<scalar>("uniformEnthalpy");

        List<group> uniform(groups);

        forAll(uniform, gi)
        {
            uniform[gi].enthalpies = h0;
        }

        setGroups(uniform);

        scalar nodeError = 0;
        scalar sharedError = 0;
        scalar momentError = 0;

        const label m0i = indexOf(orders, labelList({0, 0, 0, 0, 0}));

        run
        (
            [&]()
            {
                q.updateQuadrature();

                forAll(q.nodes(), nodei)
                {
                    const volVelocityNode& node = q.nodes()[nodei];

                    forAll(mesh.C(), celli)
                    {
                        const scalar w = node.weight()[celli];

                        if (w > smallM0)
                        {
                            const scalar error =
                                mag(node.abscissae()[1][celli] - h0)/mag(h0);

                            nodeError = max(nodeError, error);

                            sharedError =
                                max
                                (
                                    sharedError,
                                    error*w/m[m0i][celli]
                                );
                        }
                    }
                }

                forAll(orders, mi)
                {
                    const labelList& order = orders[mi];

                    if (!isEnthalpyOrder(order))
                    {
                        continue;
                    }

                    labelList sizeOrder({order[0], 0, 0, 0, 0});
                    const volScalarField& mk = m[indexOf(orders, sizeOrder)];

                    const scalar scale =
                        max(mag(h0)*gMax(mag(mk.primitiveField())), VSMALL);

                    momentError =
                        max
                        (
                            momentError,
                            gMax
                            (
                                mag
                                (
                                    m[mi].primitiveField()
                                  - h0*mk.primitiveField()
                                )
                            )/scale
                        );
                }
            }
        );

        // The conditional solve divides by the weight of a node, so the
        // enthalpy of a node departs from h0 by the round-off of the
        // moments over its share of the cell. The departure times that
        // share is what is bounded: it is the round-off of the moments
        // amplified by the conditioning of the Vandermonde system
        Info<< "    largest relative departure of the enthalpy of a node "
            << nodeError << ", times the share of its cell it carries "
            << sharedError << ", of <m^k h> from h0 <m^k> " << momentError
            << endl;

        check
        (
            sharedError
          < testDict.getOrDefault<scalar>("uniformTolerance", 1e-12),
            "every node of every cell keeps the enthalpy all the bubbles have, "
            "within the round-off over the share of its cell it carries"
        );

        check
        (
            momentError < 1e-12,
            "the moments of the enthalpy stay the enthalpy times those of "
            "the mass"
        );
    }


    Info<< nl << "Transport of the enthalpies of the groups at Co = " << Co
        << " for " << nSteps << " steps" << endl;

    {
        runTime.setTime(0.0, 0);
        setGroups(groups);

        const scalarList initial(integrals());

        // The scale of every integral: its own, or that of the moment of
        // the mass of the same order times the largest enthalpy or speed
        scalarList scale(m.size());

        forAll(m, mi)
        {
            const labelList& order = orders[mi];
            labelList sizeOrder({order[0], 0, 0, 0, 0});
            const scalar mk = mag(initial[indexOf(orders, sizeOrder)]);

            scale[mi] = mag(initial[mi]);

            if (isEnthalpyOrder(order))
            {
                scale[mi] = max(scale[mi], max(mag(hMin), mag(hMax))*mk);
            }
            else if (!isSizeOrder(order))
            {
                scale[mi] = max(scale[mi], Umax*mk);
            }
        }

        scalarList drift(m.size(), Zero);
        scalar below = 0;
        scalar above = 0;

        const label hi1 = indexOf(orders, labelList({1, 1, 0, 0, 0}));
        const label m1 = indexOf(orders, labelList({1, 0, 0, 0, 0}));

        // A cell whose mass is below this share of the largest is in the
        // tail transport leaves ahead of the population: its mean enthalpy
        // is the round-off of its moments, and it is not checked
        const scalar massTail = 1e-9*gMax(m[m1].primitiveField());

        run
        (
            [&]()
            {
                const scalarList now(integrals());

                forAll(now, mi)
                {
                    drift[mi] =
                        max(drift[mi], mag(now[mi] - initial[mi])/scale[mi]);
                }

                forAll(mesh.C(), celli)
                {
                    const scalar mass = m[m1][celli];

                    if (mass <= massTail)
                    {
                        continue;
                    }

                    const scalar hMean = m[hi1][celli]/mass;

                    below = max(below, (hMin - hMean)/hSpan);
                    above = max(above, (hMean - hMax)/hSpan);
                }
            }
        );

        scalar sizeDrift = 0;
        scalar enthalpyDrift = 0;

        forAll(orders, mi)
        {
            if (isSizeOrder(orders[mi]))
            {
                sizeDrift = max(sizeDrift, drift[mi]);
            }
            else if (isEnthalpyOrder(orders[mi]))
            {
                enthalpyDrift = max(enthalpyDrift, drift[mi]);
            }
        }

        Info<< "    drift of the moments of the mass " << sizeDrift
            << ", of the enthalpy " << enthalpyDrift << ", of <m h> "
            << drift[hi1] << endl;

        Info<< "    the mean enthalpy of the mass of a cell goes below the "
            << "smallest of the nodes by " << below << " of the span and "
            << "above the largest by " << above << endl;

        check(sizeDrift < 1e-12, "the moments of the mass are conserved");

        // The nodes that carry a negligible share of their cell, up to
        // smallVelocityWeight of it (1e-6), take its mean enthalpy at every
        // inversion, which changes their share of the moments of the
        // enthalpy, \<m h\> among them
        check
        (
            enthalpyDrift < 1e-6,
            "the moments of the enthalpy are conserved but for the share of "
            "the negligible nodes"
        );

        check
        (
            drift[hi1] < 1e-7,
            "the enthalpy of the bubbles is conserved but for that share"
        );

        check
        (
            max(below, above)
          < testDict.getOrDefault<scalar>("boundTolerance", 1e-10),
            "the mean enthalpy of the mass of every cell stays within the "
            "enthalpies of the nodes at the start"
        );
    }

    // * * * * * * * * * * * * * The fluxes set  * * * * * * * * * * * * * //

    if (testDict.getOrDefault<bool>("scalarBound", false))
    {
        const bool firstOrder =
            schemeDict.get<word>("velocityMomentAdvection")
         == "firstOrderKinetic";

        const labelUList& owner = mesh.owner();
        const labelUList& neighbour = mesh.neighbour();
        const scalarField& V = mesh.V();
        const label m1i = indexOf(orders, labelList({1, 0, 0, 0, 0}));
        const label hi1 = indexOf(orders, labelList({1, 1, 0, 0, 0}));

        // One on the cells of even index, zero on the others. On a face
        // that joins a cell of each parity, flux() of a quantity that is
        // zero on the cells of one parity is the flux of the side of the
        // other alone
        volScalarField even
        (
            IOobject("even", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(dimless, Zero)
        );

        forAll(even, celli)
        {
            even[celli] = celli % 2 == 0 ? 1 : 0;
        }

        even.correctBoundaryConditions();

        // The inventory needs every face to join a cell of each parity and
        // every patch to be coupled or empty, as on a periodic line of an
        // even number of cells
        bool alternating = true;

        forAll(owner, facei)
        {
            alternating =
                alternating && even[owner[facei]] != even[neighbour[facei]];
        }

        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& patch = mesh.boundary()[patchi];

            if (!patch.coupled())
            {
                alternating = alternating && patch.size() == 0;
                continue;
            }

            const scalarField evenAcross
            (
                even.boundaryField()[patchi].patchNeighbourField()
            );

            forAll(evenAcross, facei)
            {
                alternating =
                    alternating
                 && even[patch.faceCells()[facei]] != evenAcross[facei];
            }
        }

        if (!alternating)
        {
            FatalErrorInFunction
                << "scalarBound takes the two sides of a face apart by the "
                << "parity of their cells: it needs a periodic line of an "
                << "even number of cells." << nl << exit(FatalError);
        }

        // The nodes at the start of a step: the mass of every node a cell
        // holds, the mass and the enthalpy of its bubbles, and the volume
        // of a bubble and the volume fraction of the bubbles for the
        // limiter
        List<scalarField> held(nNodes);
        PtrList<volScalarField> mStart(nNodes);
        PtrList<volScalarField> hStart(nNodes);
        PtrList<volScalarField> nodeVolumes(nNodes);
        scalar heldMax = 0;

        volScalarField alphaOld
        (
            IOobject("alphaOld", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(dimless, Zero)
        );

        // The span of the enthalpies of the groups transported, and the
        // largest difference, over the span, between the enthalpy a node
        // leaves a cell with and the one the cell held
        scalar span = hSpan;
        scalar largestOffset = 0;

        auto keepStart = [&]()
        {
            heldMax = 0;
            alphaOld = dimensionedScalar(dimless, Zero);

            forAll(held, nodei)
            {
                const volVelocityNode& node = q.nodes()[nodei];
                const word i(Foam::name(nodei));

                mStart.set
                (
                    nodei,
                    new volScalarField("mStart" + i, node.abscissae()[0])
                );

                hStart.set
                (
                    nodei,
                    new volScalarField("hStart" + i, node.abscissae()[1])
                );

                nodeVolumes.set
                (
                    nodei,
                    new volScalarField("V" + i, node.abscissae()[0]/rho)
                );

                held[nodei] =
                    max(node.weight().primitiveField(), scalar(0))
                   *max(mStart[nodei].primitiveField(), scalar(0))
                   *V;

                heldMax = max(heldMax, gMax(held[nodei]));

                alphaOld.primitiveFieldRef() +=
                    node.weight().primitiveField()
                   *nodeVolumes[nodei].primitiveField();
            }
        };

        // The sign of the velocities on streams that part and meet, that of
        // sin(6 pi x + 0.3)
        scalarField streamSign(nCells);

        forAll(streamSign, celli)
        {
            streamSign[celli] =
                Foam::sin
                (
                    3*constant::mathematical::twoPi*xOf(celli) + 0.3
                ) >= 0
              ? 1
              : -1;
        }

        // The fluxes of the nodes from their velocities: one per node on
        // every face, of its velocity interpolated there, or one on each
        // side, of the velocity of the cell of the side, on streams that
        // part and meet with parting
        auto setFluxes = [&]
        (
            velocityMomentAdvection& advection,
            const bool kinetic,
            const bool parting = false
        )
        {
            if (kinetic)
            {
                PtrList<surfaceScalarField> phiOwns(nNodes);
                PtrList<surfaceScalarField> phiNeis(nNodes);

                forAll(phiOwns, nodei)
                {
                    volVectorField U
                    (
                        "UStream",
                        q.nodes()[nodei].velocityAbscissae()
                    );

                    if (parting)
                    {
                        forAll(U, celli)
                        {
                            U[celli] *= streamSign[celli];
                        }

                        U.correctBoundaryConditions();
                    }

                    phiOwns.set
                    (
                        nodei,
                        new surfaceScalarField("phiOwn", fvc::flux(U))
                    );

                    phiNeis.set
                    (
                        nodei,
                        new surfaceScalarField("phiNei", fvc::flux(U))
                    );

                    advection.sideFluxes
                    (
                        nodei,
                        U,
                        phiOwns[nodei],
                        phiNeis[nodei]
                    );
                }

                advection.setNodeFaceFluxes(phiOwns, phiNeis);
            }
            else
            {
                PtrList<surfaceScalarField> phis(nNodes);

                forAll(phis, nodei)
                {
                    phis.set
                    (
                        nodei,
                        new surfaceScalarField
                        (
                            "phi",
                            fvc::flux(q.nodes()[nodei].velocityAbscissae())
                        )
                    );
                }

                advection.setNodeFaceFluxes(phis);
            }
        };

        // The inventory of every node on the faces as they are and the
        // fluxes kept with their limiters, the sides the transport carries:
        // on every face the owner side where its flux is positive, leaving
        // the owner, and the neighbour side where its flux is negative,
        // leaving the neighbour. The largest departure of the enthalpy a
        // node ends the step with in a cell from the bounds of the cell,
        // wherever the cell ends with more than 1e-9 of the largest mass of
        // a node, and the mass of all the nodes leaving and entering every
        // cell
        auto inventory = [&]
        (
            const velocityMomentAdvection& advection,
            const label stepi,
            departure& worst,
            scalarField& outMass,
            scalarField& inMass
        )
        {
            const scalar dt = runTime.deltaTValue();

            outMass = 0;
            inMass = 0;

            forAll(held, nodei)
            {
                const surfaceScalarField& hOwn =
                    advection.nodesOwn()[nodei].abscissae()[1];

                const surfaceScalarField& hNei =
                    advection.nodesNei()[nodei].abscissae()[1];

                const volScalarField mEven("mEven", mStart[nodei]*even);
                const volScalarField mOdd("mOdd", mStart[nodei]*(1 - even));

                // The mass of the node the side of every face carries, that
                // of the parity of its cell: positive on the owner side,
                // negative on the neighbour side
                const surfaceScalarField GEven(advection.flux(nodei, mEven));
                const surfaceScalarField GOdd(advection.flux(nodei, mOdd));

                const scalarField& h0 = hStart[nodei].primitiveField();

                scalarField out(nCells, Zero);
                scalarField outH(nCells, Zero);
                scalarField in(nCells, Zero);
                scalarField inH(nCells, Zero);
                scalarField offset(nCells, Zero);
                scalarField lo(h0);
                scalarField hi(h0);

                auto leave =
                    [&](const label c, const scalar G, const scalar h)
                {
                    out[c] += G;
                    outH[c] += G*h;
                    offset[c] = max(offset[c], mag(h - h0[c]));
                    largestOffset = max(largestOffset, mag(h - h0[c])/span);
                };

                auto enter =
                    [&](const label c, const scalar G, const scalar h)
                {
                    in[c] += G;
                    inH[c] += G*h;
                    lo[c] = min(lo[c], h);
                    hi[c] = max(hi[c], h);
                };

                forAll(owner, facei)
                {
                    const label o = owner[facei];
                    const label n = neighbour[facei];

                    const scalar GOwn =
                        even[o] > 0.5 ? GEven[facei] : GOdd[facei];

                    const scalar GNei =
                        even[n] > 0.5 ? GEven[facei] : GOdd[facei];

                    lo[o] = min(lo[o], h0[n]);
                    hi[o] = max(hi[o], h0[n]);
                    lo[n] = min(lo[n], h0[o]);
                    hi[n] = max(hi[n], h0[o]);

                    if (GOwn > 0)
                    {
                        leave(o, GOwn, hOwn[facei]);
                        enter(n, GOwn, hOwn[facei]);
                    }

                    if (GNei < 0)
                    {
                        leave(n, -GNei, hNei[facei]);
                        enter(o, -GNei, hNei[facei]);
                    }
                }

                // The cyclic faces: the own side leaves the cell next to
                // the patch, the other side enters it
                forAll(mesh.boundary(), patchi)
                {
                    const fvPatch& patch = mesh.boundary()[patchi];

                    if (!patch.coupled())
                    {
                        continue;
                    }

                    const labelUList& faceCells = patch.faceCells();

                    const scalarField hAcross
                    (
                        hStart[nodei].boundaryField()[patchi]
                       .patchNeighbourField()
                    );

                    const scalarField evenAcross
                    (
                        even.boundaryField()[patchi].patchNeighbourField()
                    );

                    const scalarField& GEvenp = GEven.boundaryField()[patchi];
                    const scalarField& GOddp = GOdd.boundaryField()[patchi];
                    const scalarField& hOwnp = hOwn.boundaryField()[patchi];
                    const scalarField& hNeip = hNei.boundaryField()[patchi];

                    forAll(faceCells, facei)
                    {
                        const label c = faceCells[facei];

                        const scalar GOwn =
                            even[c] > 0.5 ? GEvenp[facei] : GOddp[facei];

                        const scalar GNei =
                            evenAcross[facei] > 0.5
                          ? GEvenp[facei]
                          : GOddp[facei];

                        lo[c] = min(lo[c], hAcross[facei]);
                        hi[c] = max(hi[c], hAcross[facei]);

                        if (GOwn > 0)
                        {
                            leave(c, GOwn, hOwnp[facei]);
                        }

                        if (GNei < 0)
                        {
                            enter(c, -GNei, hNeip[facei]);
                        }
                    }
                }

                // The enthalpy every cell ends the step with
                forAll(h0, celli)
                {
                    const scalar total =
                        held[nodei][celli] - dt*out[celli] + dt*in[celli];

                    if (total <= 1e-9*heldMax)
                    {
                        continue;
                    }

                    const scalar hEnd =
                        (
                            held[nodei][celli]*h0[celli]
                          - dt*outH[celli]
                          + dt*inH[celli]
                        )/total;

                    departure d;

                    d.value = max(lo[celli] - hEnd, hEnd - hi[celli])/span;

                    if (d.value > worst.value)
                    {
                        d.at = labelList({stepi, celli, nodei});
                        d.data = scalarList
                        ({
                            hEnd,
                            lo[celli],
                            hi[celli],
                            h0[celli],
                            held[nodei][celli],
                            dt*out[celli],
                            dt*in[celli],
                            offset[celli]/span
                        });

                        worst = d;
                    }
                }

                outMass += out;
                inMass += in;
            }
        };

        // The mass the sides carried against the divergence of \<m\> the
        // transport took, over the largest flux of a cell
        auto divergenceError = [&]
        (
            const velocityMomentAdvection& advection,
            const scalarField& outMass,
            const scalarField& inMass
        )
        {
            const scalarField& divM =
                advection.divMoments()[m1i].primitiveField();

            return
                gMax(mag((outMass - inMass)/V - divM))
               /max(gMax((outMass + inMass)/V), VSMALL);
        };

        auto advance = [&](const velocityMomentAdvection& advection)
        {
            const PtrList<volScalarField>& div = advection.divMoments();
            const scalar dt = runTime.deltaTValue();

            forAll(m, mi)
            {
                m[mi].primitiveFieldRef() -= dt*div[mi].primitiveField();
                m[mi].correctBoundaryConditions();
            }
        };

        auto describe = [&](const departure& d)
        {
            Info<< "    at step " << d.at[0] + 1 << ", cell " << d.at[1]
                << ", node " << d.at[2] << ": enthalpy at the end "
                << d.data[0] << ", bounds (" << d.data[1] << ' '
                << d.data[2] << "), held " << d.data[3] << "; mass held "
                << d.data[4] << ", leaving " << d.data[5] << ", entering "
                << d.data[6] << "; the faces it drains through differ from "
                << "the enthalpy it held by up to " << d.data[7]
                << " of the span" << endl;
        };

        scalarField outMass(nCells, Zero);
        scalarField inMass(nCells, Zero);


        // The groups of the case

        const label nBoundSteps =
            testDict.getOrDefault<label>("scalarBoundSteps", 40);

        Info<< nl << "The enthalpies the nodes carry on the fluxes set, for "
            << nBoundSteps << " steps at Co = " << Co << endl;

        auto boundRun = [&]
        (
            const bool kinetic,
            const string& form,
            const bool parting = false
        )
        {
            runTime.setTime(0.0, 0);
            setGroups(groups);
            q.updateQuadrature();

            autoPtr<velocityMomentAdvection> advection
            (
                velocityMomentAdvection::New(schemeDict, q, supports)
            );

            runTime.setDeltaT(deltaT);
            largestOffset = 0;

            label nLimited = 0;
            label nBoundedSteps = 0;
            label nBoundedCells = 0;
            label maxBounded = 0;
            departure worst;
            scalar divError = 0;

            for (label stepi = 0; stepi < nBoundSteps; stepi++)
            {
                runTime++;
                q.updateQuadrature();
                keepStart();

                advection().prepareNodeFluxes();
                setFluxes(advection(), kinetic, parting);
                advection().limitNodeFluxes(nodeVolumes, alphaOld);

                nLimited +=
                    returnReduce(advection().fluxesLimited(), sumOp<label>());

                const label nBounded =
                    returnReduce(advection().scalarsBounded(), sumOp<label>());

                if (nBounded)
                {
                    nBoundedSteps++;
                    nBoundedCells += nBounded;
                    maxBounded = max(maxBounded, nBounded);
                }

                advection().updateWithNodeFluxes();

                inventory(advection(), stepi, worst, outMass, inMass);

                divError =
                    max
                    (
                        divError,
                        divergenceError(advection(), outMass, inMass)
                    );

                advance(advection());
            }

            q.updateQuadrature();

            const scalar outside = max(worst.value, scalar(0));
            const scalar faceOffset =
                returnReduce(largestOffset, maxOp<scalar>());

            Info<< "    " << form.c_str() << ": the limiter cuts the fluxes "
                << "of " << nLimited << " cells over the steps; the bound of "
                << "the enthalpies acts in " << nBoundedSteps << " steps, on "
                << nBoundedCells << " cells in all, " << maxBounded
                << " at most" << nl
                << "    the enthalpy a node ends a step with in a cell is "
                << "outside its bounds by at most " << outside
                << " of the span; the mass of the inventory departs from the "
                << "divergence of <m> by " << divError << nl
                << "    a node leaves a cell with an enthalpy that differs "
                << "from the one the cell held by up to " << faceOffset
                << " of the span" << endl;

            if (outside >= 1e-10)
            {
                describe(worst);
            }

            if (firstOrder)
            {
                check
                (
                    faceOffset == 0,
                    form + ": every node leaves a cell with the enthalpy "
                    "the cell held"
                );

                check
                (
                    maxBounded == 0,
                    form + ": the bound acts in no cell"
                );
            }

            check
            (
                outside < 1e-10,
                form + ": the enthalpy every node ends a step with in a cell "
                "lies within those of the node in the cell and its "
                "neighbours and those entering"
            );

            check
            (
                divError < 1e-12,
                form + ": the mass of the sides carried has the divergence of "
                "<m> the transport took"
            );
        };

        boundRun(false, "one flux per node on every face");
        boundRun(true, "one flux on each side");

        if (testDict.getOrDefault<bool>("partingStreams", false))
        {
            boundRun
            (
                true,
                "streams that part and meet, one flux on each side",
                true
            );
        }


        // A front the bound has to act on

        if (testDict.found("boundFrontGroups"))
        {
            const List<group> frontGroups
            (
                readGroups(testDict, "boundFrontGroups")
            );

            const scalar frontCo = testDict.get<scalar>("boundFrontCo");

            const label nFrontSteps =
                testDict.getOrDefault<label>("boundFrontSteps", 20);

            scalar UmaxF = 0;
            scalar hMinF = GREAT;
            scalar hMaxF = -GREAT;

            forAll(frontGroups, gi)
            {
                for (const vector& U : frontGroups[gi].velocities)
                {
                    UmaxF = max(UmaxF, mag(U));
                }

                hMinF = min(hMinF, min(frontGroups[gi].enthalpies));
                hMaxF = max(hMaxF, max(frontGroups[gi].enthalpies));
            }

            const scalar deltaTF = frontCo*dx/UmaxF;

            Info<< nl << "The enthalpies the nodes carry out of the foot of "
                << "a front, for " << nFrontSteps << " steps at Co = "
                << frontCo << endl;

            auto frontRun = [&](const bool kinetic, const string& form)
            {
                runTime.setTime(0.0, 0);
                setGroups(frontGroups);
                q.updateQuadrature();

                autoPtr<velocityMomentAdvection> advection
                (
                    velocityMomentAdvection::New(schemeDict, q, supports)
                );

                runTime.setDeltaT(deltaTF);
                span = hMaxF - hMinF;

                const scalar mh0 = gSum(m[hi1].primitiveField()*V);
                const scalar mhScale =
                    max
                    (
                        mag(mh0),
                        max(mag(hMinF), mag(hMaxF))
                       *gSum(m[m1i].primitiveField()*V)
                    );

                label nLimited = 0;
                label nDemoted = 0;
                label nNeeded = 0;
                label nMissed = 0;
                label nBoundedCells = 0;
                departure before;
                departure clean;
                departure after;
                scalar divError = 0;
                scalar mhDrift = 0;

                for (label stepi = 0; stepi < nFrontSteps; stepi++)
                {
                    runTime++;
                    q.updateQuadrature();
                    keepStart();

                    advection().prepareNodeFluxes();
                    setFluxes(advection(), kinetic);

                    // The inventory on the faces as set, before any bound,
                    // and the weights of the face nodes, which a cell
                    // demoted in the limiting gives its own
                    departure unbounded;
                    inventory(advection(), stepi, unbounded, outMass, inMass);
                    before.merge(unbounded);

                    PtrList<surfaceScalarField> wFaces(2*nNodes);

                    forAll(held, nodei)
                    {
                        wFaces.set
                        (
                            2*nodei,
                            new surfaceScalarField
                            (
                                advection().nodesOwn()[nodei].weight()
                            )
                        );

                        wFaces.set
                        (
                            2*nodei + 1,
                            new surfaceScalarField
                            (
                                advection().nodesNei()[nodei].weight()
                            )
                        );
                    }

                    advection().limitNodeFluxes(nodeVolumes, alphaOld);

                    nLimited +=
                        returnReduce
                        (
                            advection().fluxesLimited(),
                            sumOp<label>()
                        );

                    const label nBounded =
                        returnReduce
                        (
                            advection().scalarsBounded(),
                            sumOp<label>()
                        );

                    nBoundedCells += nBounded;

                    // A step the weight limiter leaves as it is, in which
                    // only the bound can keep the enthalpies within theirs
                    if
                    (
                        returnReduce
                        (
                            advection().fluxesLimited(),
                            sumOp<label>()
                        ) == 0
                    )
                    {
                        clean.merge(unbounded);

                        if (unbounded.value > 1e-6)
                        {
                            nNeeded++;

                            if (!nBounded)
                            {
                                nMissed++;
                            }
                        }
                    }

                    forAll(held, nodei)
                    {
                        const surfaceScalarField& wOwn =
                            advection().nodesOwn()[nodei].weight();
                        const surfaceScalarField& wNei =
                            advection().nodesNei()[nodei].weight();

                        forAll(wOwn, facei)
                        {
                            if
                            (
                                wOwn[facei] != wFaces[2*nodei][facei]
                             || wNei[facei] != wFaces[2*nodei + 1][facei]
                            )
                            {
                                nDemoted++;
                            }
                        }
                    }

                    advection().updateWithNodeFluxes();

                    inventory(advection(), stepi, after, outMass, inMass);

                    divError =
                        max
                        (
                            divError,
                            divergenceError(advection(), outMass, inMass)
                        );

                    advance(advection());

                    mhDrift =
                        max
                        (
                            mhDrift,
                            mag(gSum(m[hi1].primitiveField()*V) - mh0)
                           /mhScale
                        );
                }

                q.updateQuadrature();

                Info<< "    " << form.c_str() << ": the enthalpy a node "
                    << "would end a step with in a cell, on the faces as "
                    << "set, is outside its bounds by up to " << before.value
                    << " of the span" << endl;

                describe(before);

                Info<< "    in a step the weight limiter leaves as it is, by "
                    << "up to " << clean.value << " of the span, by more "
                    << "than 1e-6 in " << nNeeded << " of the steps" << endl;

                describe(clean);

                Info<< "    the bound acts on " << nBoundedCells
                    << " cells in all, in none of the steps that need it in "
                    << nMissed << "; the limiter cuts the fluxes of "
                    << nLimited << " cells, " << nDemoted << " face nodes "
                    << "of demoted cells" << nl
                    << "    after the bound the enthalpy is outside by up "
                    << "to " << max(after.value, scalar(0))
                    << " of the span; the mass of the inventory departs "
                    << "from the divergence of <m> by " << divError
                    << ", the integral of <m h> drifts by " << mhDrift
                    << endl;

                if (after.value >= 1e-10)
                {
                    describe(after);
                }

                check
                (
                    clean.value > 1e-6 && clean.data[7] > 0,
                    form + ": on the faces as set, in a step the weight "
                    "limiter leaves as it is, the enthalpy a node ends the "
                    "step with in a cell would leave the bounds of the cell, "
                    "through faces whose enthalpy is not the cell's"
                );

                check
                (
                    nMissed == 0,
                    form + ": the bound acts in every step that needs it"
                );

                check
                (
                    after.value < 1e-10,
                    form + ": after the bound, the enthalpy every node ends "
                    "a step with in a cell lies within those of the node in "
                    "the cell and its neighbours and those entering"
                );

                check
                (
                    divError < 1e-12,
                    form + ": the mass of the sides carried has the "
                    "divergence of <m> the transport took"
                );

                check
                (
                    mhDrift < 1e-7,
                    form + ": the enthalpy of the bubbles is conserved"
                );
            };

            frontRun(false, "one flux per node on every face");
            frontRun(true, "one flux on each side");

            span = hSpan;
        }
    }

    // * * * * * * * * * * * * * * * Accuracy  * * * * * * * * * * * * * * //

    if (testDict.found("accuracyGroups"))
    {
        Info<< nl << "Accuracy against the first-order kinetic scheme"
            << endl;

        const List<group> accuracyGroups
        (
            readGroups(testDict, "accuracyGroups")
        );
        const scalar CoA = testDict.get<scalar>("accuracyCo");
        const scalar ratioMass = testDict.get<scalar>("accuracyRatio");
        const scalar ratioH = testDict.get<scalar>("enthalpyAccuracyRatio");

        dictionary firstOrderDict(schemeDict);
        firstOrderDict.set
        (
            "velocityMomentAdvection",
            word("firstOrderKinetic")
        );

        scalar UmaxA = 0;

        forAll(accuracyGroups, gi)
        {
            for (const vector& U : accuracyGroups[gi].velocities)
            {
                UmaxA = max(UmaxA, mag(U.x()));
            }
        }

        const scalar deltaTA = CoA*dx/UmaxA;
        const label nStepsA = label(scalar(nCells)/CoA + 0.5);

        // The L1 errors of the moments of the mass and of those of the
        // enthalpy after one period of groups that all move at one
        // velocity, whose exact solution is the initial state
        auto errorsOf = [&](const dictionary& dict)
        {
            runTime.setTime(0.0, 0);
            setGroups(accuracyGroups);

            PtrList<volScalarField> initial(m.size());

            forAll(m, mi)
            {
                initial.set(mi, new volScalarField(m[mi]));
            }

            q.updateQuadrature();

            autoPtr<velocityMomentAdvection> advection
            (
                velocityMomentAdvection::New(dict, q, supports)
            );

            runTime.setDeltaT(deltaTA);

            for (label stepi = 0; stepi < nStepsA; stepi++)
            {
                runTime++;

                q.updateQuadrature();
                advection().update();

                const PtrList<volScalarField>& div =
                    advection().divMoments();

                forAll(m, mi)
                {
                    m[mi].primitiveFieldRef() -=
                        deltaTA*div[mi].primitiveField();
                    m[mi].correctBoundaryConditions();
                }
            }

            Pair<scalar> errors(0, 0);

            forAll(m, mi)
            {
                const bool size = isSizeOrder(orders[mi]);

                if (!size && !isEnthalpyOrder(orders[mi]))
                {
                    continue;
                }

                const scalar norm =
                    gSum(mag(initial[mi].primitiveField())*mesh.V());

                const scalar error =
                    gSum
                    (
                        mag
                        (
                            m[mi].primitiveField()
                          - initial[mi].primitiveField()
                        )*mesh.V()
                    )/max(norm, VSMALL);

                if (size)
                {
                    errors.first() = max(errors.first(), error);
                }
                else
                {
                    errors.second() = max(errors.second(), error);
                }
            }

            if (testDict.getOrDefault<bool>("accuracyProfile", false))
            {
                OFstream os
                (
                    "profile." + dict.get<word>("velocityMomentAdvection")
                );

                const label im = indexOf(orders, labelList({1, 0, 0, 0, 0}));
                const label ih = indexOf(orders, labelList({1, 1, 0, 0, 0}));

                forAll(mesh.C(), celli)
                {
                    os  << xOf(celli) << ' '
                        << initial[im][celli] << ' ' << m[im][celli] << ' '
                        << initial[ih][celli] << ' ' << m[ih][celli] << nl;
                }
            }

            return errors;
        };

        const Pair<scalar> errorsCase = errorsOf(schemeDict);
        const Pair<scalar> errorsFirst = errorsOf(firstOrderDict);

        Info<< "    L1 error after one period, "
            << schemeDict.get<word>("velocityMomentAdvection")
            << " and firstOrderKinetic: moments of the mass "
            << errorsCase.first() << " and " << errorsFirst.first()
            << " (ratio "
            << errorsCase.first()/max(errorsFirst.first(), VSMALL)
            << "), of the enthalpy " << errorsCase.second() << " and "
            << errorsFirst.second() << " (ratio "
            << errorsCase.second()/max(errorsFirst.second(), VSMALL) << ")"
            << endl;

        check
        (
            errorsCase.first() < ratioMass*errorsFirst.first(),
            "the error of the moments of the mass is below the fraction of "
            "the first order's asked"
        );

        check
        (
            errorsCase.second() < ratioH*errorsFirst.second(),
            "the error of the moments of the enthalpy is below the fraction "
            "of the first order's asked"
        );
    }

    Info<< nl << nTested - nFailed << " of " << nTested << " checks passed"
        << nl << endl;

    return nFailed ? 1 : 0;
}


// ************************************************************************* //
