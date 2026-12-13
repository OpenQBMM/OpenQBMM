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
    Test-SizeVelocityMonoKinetic

Description
    Checks the monokinetic size-velocity quadrature on fields: its moment
    set, its inversion, the moments rebuilt from its nodes, a restart from
    the moments it writes, and its transport by the velocity moment
    advection scheme of the case, on the fluxes of the scheme and on one
    flux per node set as a solver sets them.

    The distribution is a number density on the particle mass x and the
    three velocity components. Its N nodes have weights w_i, masses x_i
    and velocities U_i, and the moments are
    \f[
        M_{k,0} = \sum_i w_i x_i^k, \quad k < 2N, \qquad
        M_{k,j} = \sum_i w_i x_i^k U_{i,j}, \quad k < N,
    \f]
    so that every node has a velocity of its own. The initial state is a
    sum of groups read from the case, each of N nodes with given masses
    and velocities and weights proportional to a cos^2 bump along x; every
    moment is then known in closed form. One group is exactly what the
    quadrature represents; two that overlap are not.

    Errors are relative, to the value compared or to the largest of its
    kind: a velocity to the speed Umax of the fastest node, a moment or
    its integral to its largest magnitude or, for a velocity moment, to
    Umax times the size moment of the same order where that is larger.
    Tolerances of 1e-12 to 1e-14 check identities that hold to round-off,
    1e-10 those that hold to round-off accumulated over many steps, and
    1e-8 the nodes of an inversion, whose round-off the conditioning of
    the 2N size moments amplifies. A node is negligible
    where its weight is at most smallM0, or its share w m^k/M_{k,0} at most
    smallVelocityWeight for every k below the number of nodes; the
    inversion gives it the mean velocity of its cell.

    The checks are listed by the case in system/monoKineticTestDict:

    - momentSet: the set holds M_{k,0} for k < 2N and M_{k,j} for k < N
      and every j, and the quadrature has N nodes.
    - roundTrip: the nodes inverted from one group are its nodes, to 1e-8,
      in the cells where every node carries more than 100 smallM0.
    - rebuild: velocities added to the nodes and the moments rebuilt from
      them leave the size moments unchanged to the last bit, give velocity
      moments equal to sum_i w_i x_i^k U_i to 1e-12, and are found again,
      to 1e-8, by the next inversion.
    - negligibleNode: in a cell where one node carries 0.1 smallM0 and the
      others 1000 smallM0, the others keep their velocities to 1e-8 and
      the negligible one has the mean velocity M_{0,j}/M_{0,0} to 1e-14.
    - heavyNode: in a cell where the heaviest node, a hundred times the
      mass of the node below it, carries 5e-7 of the number, below
      smallVelocityWeight, and so some 1e-4 of the mass, above it, every
      node keeps its velocity to 1e-6; where the lightest node carries
      1e-7 of the number, and less of every higher moment, it has the mean
      velocity M_{0,j}/M_{0,0} to 1e-14.
    - emptyCell: a cell with no moments and one with M_{0,0} = 0.5 smallM0
      are inverted without failure, to nodes of zero weight.
    - restart: the nodes inverted from the moments written and read by a
      new quadrature are the nodes before, velocities included, to 1e-12.
    - conservation: on a periodic line, over the periods of the case at
      the Courant number Co, the integral of every size moment is kept to
      1e-12 and of every velocity moment to velocityDriftTolerance (1e-4
      by default). The velocity moments move by the share of the
      negligible nodes, which take the mean velocity of their cell at
      every inversion.
    - realizability: at every step the size moments are not below -1e-12
      of their mean, no weight is below -1e-12 of the largest, and every
      node above smallM0 has a positive mass.
    - wallConservation: between reflective walls the integrals of the
      size moments are kept to 1e-12 and those of the velocity moments
      along the walls to 1e-4.
    - emptied: with outflow patches, the share of M_{0,0} left in the
      domain at the end is below emptiedTolerance.
    - shift: at a Courant number of one, nodes of equal velocity move by
      exactly one cell per step, so that after a period every moment is
      the initial one to 1e-10.
    - mirror: the groups advected to the right and their mirror images
      advected to the left for mirrorPeriods (the periods of the case by
      default) are mirror images of one another to 1e-10, the moments of
      odd order in U_x changing sign.
    - inflow: an inflow patch on the left, with the moments of a group of
      nodes moving inwards, fills an empty line. At the first step the
      mass entering the first cell is sum_i w_i x_i U_{i,x} times the area
      of the patch, to 1e-12, from the fluxes of the scheme and from one
      flux per node set apart. On the patch the flux of a node is the one
      the patch sets, U_i.Sf, whatever flux is given, and its face value
      is zero. After the slowest node has crossed the line the periods of
      the case, every moment differs from that of the patch by less than
      inflowTolerance, and M_{0,0} and M_{1,0} stay non-negative.
    - inflowNoReturn: a population that reaches an inflow patch with zero
      moments stays realizable and keeps the integrals of its size
      moments to 1e-12: nothing leaves through the patch.
    - accuracy: two overlapping groups of different sizes, every node at
      one velocity, are translated over accuracyPeriods (one by default)
      periods at the Courant number accuracyCo, for which the exact
      solution is the initial state. The largest L1 error of a size moment
      under the scheme of the case is below accuracyRatio times that of
      the first-order kinetic scheme on the same mesh, the largest M_{1,0}
      is at most accuracyPeak (1 by default) times the initial one, and
      every cell stays realizable. With accuracyProfile yes the profile
      of M_{1,0} and the nodes of every cell are written to
      profile.\<scheme\>.
    - crossing: the same, with crossingGroups, crossingCo, crossingRatio
      and crossingPeak, on a population of one size passing through two of
      two other sizes at half its velocity, which three nodes hold
      exactly; after one period of the fast population the state is the
      initial one. A reconstruction across a cell that holds both
      populations piles the fast one up where it enters the slow one,
      which the bound on the peak detects.
    - returning: node fluxes pointing into the domain on two outflow
      patches. On the one that admits them (inflow yes) both sides carry
      the flux given, the flux of the number and of the mass of a node is
      that flux times the weight and the mass of the node of the cell
      next to the patch, and the face value is that weight. On the one
      that does not, the fluxes, what they carry and the face value are
      zero.
    - nodeFluxes: one flux per node set with prepareNodeFluxes and
      setNodeFaceFluxes, of one sign for all the nodes on a face, of both
      signs along the line and zero on a stretch inside the population;
      on the patches that are not coupled the first node flows out, the
      second in and the third not at all. The two sides of every face
      carry the flux given, but none enters through an outflow patch that
      does not admit inflow (exact). With the first-order scheme the flux
      of the number and of the mass of a node is its weight and mass on
      the upwind side times its flux (1e-14). The face value of a node is
      the derivative of the total flux of a quantity of the nodes with
      respect to its flux, by difference quotients, on each side where
      the node is at rest (1e-10), and there the average of the two sides
      (1e-14). The divergence of M_{1,0}, and with the first order of
      every moment, is that of the fluxes of the nodes (1e-12).
      nodeFluxGroups names the groups: for the zeta scheme, of sizes that
      vary along the line, so that its face nodes mix the nodes of their
      cell, which is checked.
    - presence: on two overlapping groups, in which the weights of the
      phase and of a node are not in proportion, the presence of a node on
      an internal or cyclic face is the owner's share of its own weight on
      the two sides, one half where it is on neither side and the side it
      is on at its front (1e-14). With one flux per node of both signs and
      zero on a stretch, the two sides of every face carry the flux given,
      the mass flux of a node is its weight and mass on the upwind side
      times its flux, and M_{1,0} is transported on these fluxes.
    - demotion: with the zeta scheme, a cell on the flank of the group
      has face nodes that differ from its own. Every node leaves it
      through each face at 0.9 of a cell per step, more than the bound
      1/(F + 1) of the reconstruction, F the number of faces. The cell
      then takes its own nodes on its faces for the transport, keeps them
      when the fluxes are prepared again within the step, and its nodes
      leave on its weights. The next step reconstructs it as at the start,
      and a flux within the bound leaves the reconstruction unchanged.
    - fluxLimit: at a Courant number of 1.5 on the fastest node,
      limitNodeFluxes bounds one flux per node. Checked: cells are
      limited; a node that would leave more than its cell holds leaves
      all but 1e-6 of it; the slowest node is not limited; no cell loses
      more of a node than it holds, nor ends with a volume fraction above
      one from the 0.8 at most it starts with (the limiter does not bound
      what a cell takes); relinquishedFlux is the difference of the
      volume fluxes before and after the limiter; no size moment goes
      negative and the integral of every moment is kept (1e-10).

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "supportType.H"
#include "quadratureApproximations.H"
#include "velocityMomentAdvection.H"
#include "cyclicFvPatch.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * The groups * * * * * * * * * * * * * * * //

//- A group of nodes: their masses and velocities, and number densities
//  that are a cosine bump along x
struct group
{
    scalar centre;
    scalar width;
    scalarList weights;
    scalarList masses;
    List<vector> velocities;

    group()
    :
        centre(0), width(0)
    {}

    group(const dictionary& dict)
    :
        centre(dict.getOrDefault<scalar>("centre", 0)),
        width(dict.getOrDefault<scalar>("width", 0)),
        weights(dict.get<scalarList>("weights")),
        masses(dict.get<scalarList>("masses")),
        velocities(dict.get<List<vector>>("velocities"))
    {}

    //- The shape of the bump at x on the unit periodic interval, one at its
    //  centre and zero outside it
    scalar bump(const scalar x) const
    {
        scalar d = x - centre;
        d -= std::round(d);

        if (mag(d) >= 0.5*width)
        {
            return 0;
        }

        return sqr(Foam::cos(constant::mathematical::pi*d/width));
    }

    //- The moment at x of the orders of the mass and of the three
    //  velocity components
    scalar moment(const scalar x, const labelList& order) const
    {
        const scalar b = bump(x);
        scalar m = 0;

        forAll(weights, nodei)
        {
            scalar mi = weights[nodei]*b*pow(masses[nodei], order[0]);

            for (label cmpt = 0; cmpt < 3; cmpt++)
            {
                mi *= pow(velocities[nodei][cmpt], order[cmpt + 1]);
            }

            m += mi;
        }

        return m;
    }

    //- The moment of the orders of the mass and of the three velocity
    //  components of the nodes of the group, without the bump: that of a
    //  boundary through which the group enters
    scalar uniformMoment(const labelList& order) const
    {
        scalar m = 0;

        forAll(weights, nodei)
        {
            scalar mi = weights[nodei]*pow(masses[nodei], order[0]);

            for (label cmpt = 0; cmpt < 3; cmpt++)
            {
                mi *= pow(velocities[nodei][cmpt], order[cmpt + 1]);
            }

            m += mi;
        }

        return m;
    }

    //- The mirror image of the group about the middle of the interval
    group mirrored() const
    {
        group g(*this);
        g.centre = 1.0 - centre;

        forAll(g.velocities, nodei)
        {
            g.velocities[nodei].x() = -velocities[nodei].x();
        }

        return g;
    }
};


// * * * * * * * * * * * * * * * * The driver * * * * * * * * * * * * * * * //

//- The cells sorted along x, and the position of a cell on the unit line
struct meshLine
{
    labelList sorted;
    scalar x0;
    scalar length;

    meshLine(const fvMesh& mesh)
    {
        const label n = mesh.nCells();
        sorted = identity(n);

        const vectorField& C = mesh.C();

        std::sort
        (
            sorted.begin(),
            sorted.end(),
            [&C](label a, label b){ return C[a].x() < C[b].x(); }
        );

        const scalar dx = C[sorted[1]].x() - C[sorted[0]].x();
        length = scalar(n)*dx;
        x0 = C[sorted[0]].x() - 0.5*dx;
    }

    scalar x(const fvMesh& mesh, const label celli) const
    {
        return (mesh.C()[celli].x() - x0)/length;
    }

    //- The cell that mirrors a cell about the middle of the line
    label mirror(const label celli) const
    {
        const label n = sorted.size();

        forAll(sorted, i)
        {
            if (sorted[i] == celli)
            {
                return sorted[n - 1 - i];
            }
        }

        return -1;
    }
};


//- Set every moment of every cell from the groups
void setGroups
(
    const List<group>& groups,
    const fvMesh& mesh,
    const meshLine& line,
    const labelListList& orders,
    volVelocityMomentFieldSet& moments
)
{
    forAll(mesh.C(), celli)
    {
        const scalar x = line.x(mesh, celli);

        forAll(moments, mi)
        {
            scalar m = 0;

            forAll(groups, gi)
            {
                m += groups[gi].moment(x, orders[mi]);
            }

            moments[mi][celli] = m;
        }
    }

    forAll(moments, mi)
    {
        moments[mi].correctBoundaryConditions();
    }
}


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


int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    IOdictionary testDict
    (
        IOobject
        (
            "monoKineticTestDict",
            runTime.system(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const wordList checks(testDict.get<wordList>("checks"));

    auto wanted = [&checks](const word& name)
    {
        return checks.found(name);
    };

    const List<group> groups(readGroups(testDict, "groups"));
    const label nNodes = groups[0].weights.size();

    // The density of the particles, which a mass coordinate needs for the
    // diameter and the number density of its nodes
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

    const List<supportType> supports
    ({
        supportType::RPlus, supportType::R, supportType::R, supportType::R
    });

    autoPtr<velocityQuadratureApproximation> quadraturePtr
    (
        new velocityQuadratureApproximation("air", mesh, supports)
    );

    velocityQuadratureApproximation& quadrature = quadraturePtr();

    volVelocityMomentFieldSet& moments = quadrature.moments();

    // A copy: the restart check replaces the quadrature, and everything
    // after it reads the one that replaces it, through quadraturePtr
    const labelListList orders(quadrature.momentOrders());
    const scalar smallM0 = quadrature.smallM0();

    const meshLine line(mesh);
    const label nCells = mesh.nCells();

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

    // The fastest node, and the largest weight, the checks measure against
    scalar Umax = 0;
    scalar wMax = 0;

    forAll(groups, gi)
    {
        forAll(groups[gi].weights, nodei)
        {
            Umax = max(Umax, mag(groups[gi].velocities[nodei]));
            wMax = max(wMax, groups[gi].weights[nodei]);
        }
    }

    // The scale of a moment: its largest magnitude over the cells or, for
    // a velocity moment where it is larger, Umax times that of the size
    // moment of the same order
    auto scaleOf = [&](const label mi)
    {
        const volVelocityMomentFieldSet& moments = quadraturePtr().moments();

        scalar s = gMax(mag(moments[mi].primitiveField()));

        labelList sizeOrder(4, Zero);
        sizeOrder[0] = orders[mi][0];

        const label si = indexOf(orders, sizeOrder);

        if (si != mi)
        {
            s = max(s, Umax*gMax(mag(moments[si].primitiveField())));
        }

        return max(s, VSMALL);
    };

    Info<< nl << groups.size() << " group(s) of " << nNodes << " nodes over "
        << nCells << " cells, smallM0 = " << smallM0 << nl << endl;


    // * * * * * * * * * * * * * The moment set * * * * * * * * * * * * * * //

    if (wanted("momentSet"))
    {
        Info<< "The moment set" << endl;

        // \<x^k\> for k < 2N, then \<x^k u_i\> for k < N, in every direction
        labelListList expected;

        for (label k = 0; k < 2*nNodes; k++)
        {
            expected.append(labelList({k, 0, 0, 0}));
        }

        for (label cmpt = 0; cmpt < 3; cmpt++)
        {
            for (label k = 0; k < nNodes; k++)
            {
                labelList order({k, 0, 0, 0});
                order[cmpt + 1] = 1;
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
            "the moments of the size up to order 2N - 1 and those of every "
            "velocity component times the size up to order N - 1"
        );

        check
        (
            quadrature.nodes().size() == nNodes,
            "one node, with its own velocity, for every node of the size"
        );
    }


    // * * * * * * * * * * * * * The inversion * * * * * * * * * * * * * * //

    setGroups(groups, mesh, line, orders, moments);
    quadrature.updateQuadrature();

    // The nodes of a cell, sorted by mass, as the pairs (weight, mass) and
    // the velocities
    auto cellNodes = [&](const label celli)
    {
        List<Tuple2<scalar, label>> byMass(nNodes);

        forAll(quadrature.nodes(), nodei)
        {
            byMass[nodei] =
                Tuple2<scalar, label>
                (
                    quadrature.nodes()[nodei].abscissae()[0][celli],
                    nodei
                );
        }

        std::sort
        (
            byMass.begin(),
            byMass.end(),
            [](const Tuple2<scalar, label>& a, const Tuple2<scalar, label>& b)
            {
                return a.first() < b.first();
            }
        );

        labelList order(nNodes);

        forAll(byMass, i)
        {
            order[i] = byMass[i].second();
        }

        return order;
    };

    if (wanted("roundTrip"))
    {
        Info<< nl << "Inversion of one group" << endl;

        const group& g = groups[0];

        scalar weightError = 0;
        scalar massError = 0;
        scalar velocityError = 0;
        label nCompared = 0;

        forAll(mesh.C(), celli)
        {
            const scalar b = g.bump(line.x(mesh, celli));

            // Only the cells where every node carries more than 100 smallM0,
            // well above the weight of a negligible node
            if (b*min(g.weights) <= 100*smallM0)
            {
                continue;
            }

            nCompared++;

            const labelList order(cellNodes(celli));

            forAll(order, i)
            {
                const volVelocityNode& node = quadrature.nodes()[order[i]];

                weightError =
                    max
                    (
                        weightError,
                        mag(node.weight()[celli] - b*g.weights[i])
                       /(b*g.weights[i])
                    );

                massError =
                    max
                    (
                        massError,
                        mag(node.abscissae()[0][celli] - g.masses[i])
                       /g.masses[i]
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

        Info<< "    " << nCompared << " cells: largest relative error of "
            << "the weights " << weightError << ", the masses " << massError
            << ", the velocities " << velocityError << endl;

        check(nCompared > 0, "cells to compare");
        check(weightError < 1e-8, "the weights of the nodes");
        check(massError < 1e-8, "the masses of the nodes");
        check(velocityError < 1e-8, "the velocity of every node");
    }

    if (wanted("rebuild"))
    {
        Info<< nl << "Moments rebuilt from the nodes" << endl;

        const labelList sizeMoments
        (
            [&]()
            {
                labelList l;
                forAll(orders, mi)
                {
                    if (orders[mi][1] + orders[mi][2] + orders[mi][3] == 0)
                    {
                        l.append(mi);
                    }
                }
                return l;
            }()
        );

        const PtrList<volScalarField> sizeBefore
        (
            [&]()
            {
                PtrList<volScalarField> l(sizeMoments.size());
                forAll(sizeMoments, i)
                {
                    l.set(i, new volScalarField(moments[sizeMoments[i]]));
                }
                return l;
            }()
        );

        // Every node is given a velocity of its own, as its momentum
        // equation would
        forAll(quadrature.nodes(), nodei)
        {
            volVectorField& U = quadrature.nodes()[nodei].velocityAbscissae();

            forAll(U, celli)
            {
                U[celli] +=
                    vector(0.1, -0.2, 0.3)*scalar(nodei + 1)
                   *(1 + line.x(mesh, celli));
            }
        }

        // The velocities given, which the inversion has to find again
        List<vectorField> given(nNodes);

        forAll(quadrature.nodes(), nodei)
        {
            given[nodei] =
                quadrature.nodes()[nodei].velocityAbscissae().primitiveField();
        }

        quadrature.updateMoments();

        bool sizeUnchanged = true;

        forAll(sizeMoments, i)
        {
            sizeUnchanged =
                sizeUnchanged
             && sizeBefore[i].primitiveField()
             == moments[sizeMoments[i]].primitiveField();
        }

        check
        (
            sizeUnchanged,
            "the moments of the size are not changed by the velocities, "
            "to the last bit"
        );

        // The velocity moments are the sums over the nodes of w x^k U
        scalar momentError = 0;

        forAll(orders, mi)
        {
            const labelList& order = orders[mi];

            if (order[1] + order[2] + order[3] != 1)
            {
                continue;
            }

            const label cmpt = order[1] == 1 ? 0 : order[2] == 1 ? 1 : 2;
            const scalar scale = scaleOf(mi);

            forAll(mesh.C(), celli)
            {
                scalar expected = 0;

                forAll(quadrature.nodes(), nodei)
                {
                    const volVelocityNode& node = quadrature.nodes()[nodei];

                    expected +=
                        node.weight()[celli]
                       *pow(node.abscissae()[0][celli], order[0])
                       *given[nodei][celli][cmpt];
                }

                momentError =
                    max(momentError, mag(moments[mi][celli] - expected)/scale);
            }
        }

        Info<< "    largest error of a velocity moment " << momentError
            << endl;

        check
        (
            momentError < 1e-12,
            "the velocity moments are the sums over the nodes"
        );

        // Inverted again, the nodes carry the velocities they were given
        quadrature.updateQuadrature();

        scalar velocityError = 0;

        forAll(mesh.C(), celli)
        {
            forAll(quadrature.nodes(), nodei)
            {
                if (quadrature.nodes()[nodei].weight()[celli] <= 100*smallM0)
                {
                    continue;
                }

                velocityError =
                    max
                    (
                        velocityError,
                        mag
                        (
                            quadrature.nodes()[nodei].velocityAbscissae()[celli]
                          - given[nodei][celli]
                        )/Umax
                    );
            }
        }

        Info<< "    largest error of a velocity inverted again "
            << velocityError << endl;

        check
        (
            velocityError < 1e-8,
            "inverted again, the nodes carry the velocities given to them"
        );

        setGroups(groups, mesh, line, orders, moments);
        quadrature.updateQuadrature();
    }

    if (wanted("negligibleNode"))
    {
        Info<< nl << "A node below smallM0" << endl;

        const group& g = groups[0];

        // The middle node carries a tenth of smallM0, the others a thousand
        // times it
        const label celli = line.sorted[nCells/2];
        scalarList w(nNodes, 1000*smallM0);
        w[nNodes/2] = 0.1*smallM0;

        forAll(moments, mi)
        {
            const labelList& order = orders[mi];
            scalar m = 0;

            forAll(w, nodei)
            {
                scalar mi2 = w[nodei]*pow(g.masses[nodei], order[0]);

                for (label cmpt = 0; cmpt < 3; cmpt++)
                {
                    mi2 *= pow(g.velocities[nodei][cmpt], order[cmpt + 1]);
                }

                m += mi2;
            }

            moments[mi][celli] = m;
        }

        // The mean velocity of the cell, from the moments inverted, which
        // the inversion then rebuilds from the nodes
        const label m000 = indexOf(orders, labelList({0, 0, 0, 0}));

        const vector meanU
        (
            vector
            (
                moments[indexOf(orders, labelList({0, 1, 0, 0}))][celli],
                moments[indexOf(orders, labelList({0, 0, 1, 0}))][celli],
                moments[indexOf(orders, labelList({0, 0, 0, 1}))][celli]
            )/moments[m000][celli]
        );

        quadrature.updateLocalQuadrature(celli);

        const labelList order(cellNodes(celli));

        scalar velocityError = 0;
        label nRead = 0;

        forAll(order, i)
        {
            const volVelocityNode& node = quadrature.nodes()[order[i]];

            if (node.weight()[celli] <= smallM0)
            {
                continue;
            }

            nRead++;

            velocityError =
                max
                (
                    velocityError,
                    mag(node.velocityAbscissae()[celli] - g.velocities[i])/Umax
                );
        }

        // The one not read back has the mean velocity of the cell, the
        // first-order velocity moments over the zero-order one
        scalar meanError = GREAT;

        forAll(order, i)
        {
            const volVelocityNode& node = quadrature.nodes()[order[i]];

            if (node.weight()[celli] <= smallM0)
            {
                meanError =
                    mag(node.velocityAbscissae()[celli] - meanU)/Umax;
            }
        }

        Info<< "    " << nRead << " nodes read back, largest error of their "
            << "velocities " << velocityError << "; the other one differs "
            << "from the mean velocity by " << meanError << endl;

        check
        (
            meanError < 1e-14,
            "the negligible node has the mean velocity of the cell"
        );

        check(nRead == nNodes - 1, "every node but the negligible one is read");

        check
        (
            velocityError < 1e-8,
            "the other nodes carry their own velocities"
        );

        setGroups(groups, mesh, line, orders, moments);
        quadrature.updateQuadrature();
    }

    if (wanted("heavyNode"))
    {
        Info<< nl << "A heavy node of negligible number" << endl;

        const group& g = groups[0];
        const label celli = line.sorted[nCells/2];

        // The moments of the cell for the weights w and the masses m of
        // the nodes, on the velocities of the group
        auto setCell = [&](const scalarList& w, const scalarList& m)
        {
            forAll(moments, mi)
            {
                const labelList& order = orders[mi];
                scalar mom = 0;

                forAll(w, nodei)
                {
                    scalar term = w[nodei]*pow(m[nodei], order[0]);

                    for (label cmpt = 0; cmpt < 3; cmpt++)
                    {
                        term *=
                            pow(g.velocities[nodei][cmpt], order[cmpt + 1]);
                    }

                    mom += term;
                }

                moments[mi][celli] = mom;
            }

            quadrature.updateLocalQuadrature(celli);
        };

        // The heaviest node a hundred times the mass of the one below it,
        // at 5e-7 of the number of the cell, every weight far above smallM0
        const label heavy = findMax(g.masses);
        const label light = findMin(g.masses);

        scalarList m(g.masses);
        scalar below = 0;

        forAll(m, nodei)
        {
            if (nodei != heavy)
            {
                below = max(below, m[nodei]);
            }
        }

        m[heavy] = 100*below;

        scalarList w(nNodes, 1e9*smallM0);
        w[heavy] = 5e-7*(nNodes - 1)*1e9*smallM0;

        setCell(w, m);

        // The nodes of the cell by increasing mass, as those of the group
        const labelList groupOrder(sortedOrder(m));

        scalar velocityError = 0;
        scalar heavyError = GREAT;

        {
            const labelList order(cellNodes(celli));

            forAll(order, i)
            {
                const volVelocityNode& node = quadrature.nodes()[order[i]];
                const label nodei = groupOrder[i];

                const scalar error =
                    mag
                    (
                        node.velocityAbscissae()[celli]
                      - g.velocities[nodei]
                    )/Umax;

                velocityError = max(velocityError, error);

                if (nodei == heavy)
                {
                    heavyError = error;
                }
            }
        }

        Info<< "    largest error of the velocities " << velocityError
            << ", of the heavy node " << heavyError << endl;

        check
        (
            heavyError < 1e-6,
            "the heavy node of negligible number keeps its velocity"
        );

        check
        (
            velocityError < 1e-6,
            "the other nodes carry their own velocities"
        );

        // The lightest node at 1e-7 of the number: its share of every
        // higher moment is smaller still
        w = 1e9*smallM0;
        w[light] = 1e-7*(nNodes - 1)*1e9*smallM0;

        setCell(w, g.masses);

        // The mean velocity of the moments inverted, which the inversion
        // then rebuilds from the nodes
        vector meanU(Zero);

        forAll(w, nodei)
        {
            meanU += w[nodei]*g.velocities[nodei]/sum(w);
        }

        scalar meanError = GREAT;
        scalar weightError = GREAT;

        {
            const labelList order(cellNodes(celli));
            const labelList lightOrder(sortedOrder(g.masses));

            forAll(order, i)
            {
                if (lightOrder[i] == light)
                {
                    const volVelocityNode& node =
                        quadrature.nodes()[order[i]];

                    meanError =
                        mag(node.velocityAbscissae()[celli] - meanU)/Umax;

                    weightError =
                        mag(node.weight()[celli]/w[light] - 1);
                }
            }
        }

        Info<< "    the light node of negligible share differs from the "
            << "mean velocity by " << meanError << ", its weight from the "
            << "one set by " << weightError << endl;

        check
        (
            weightError < 1e-3,
            "the light node is read back above smallM0"
        );

        check
        (
            meanError < 1e-14,
            "the node negligible in every moment has the mean velocity"
        );

        setGroups(groups, mesh, line, orders, moments);
        quadrature.updateQuadrature();
    }

    if (wanted("emptyCell"))
    {
        Info<< nl << "Empty cells" << endl;

        // A cell with nothing in it, and one with less than smallM0, are
        // empty: inverted to nodes that carry nothing, which is not a
        // failure
        const label emptyCell = line.sorted[nCells - 1];
        const label nearlyEmptyCell = line.sorted[nCells - 2];

        forAll(moments, mi)
        {
            moments[mi][emptyCell] = 0;
            moments[mi][nearlyEmptyCell] =
                orders[mi] == labelList({0, 0, 0, 0}) ? 0.5*smallM0 : 0;
        }

        bool inverted = true;
        scalar carried = 0;

        for (const label celli : {emptyCell, nearlyEmptyCell})
        {
            inverted = quadrature.updateLocalQuadrature(celli) && inverted;

            forAll(quadrature.nodes(), nodei)
            {
                carried =
                    max(carried, mag(quadrature.nodes()[nodei].weight()[celli]));
            }
        }

        check(inverted, "an empty cell is inverted, not a failure");
        check(carried == 0, "the nodes of an empty cell carry nothing");

        setGroups(groups, mesh, line, orders, moments);
        quadrature.updateQuadrature();
    }

    if (wanted("restart"))
    {
        Info<< nl << "A restart from the moments written" << endl;

        // Velocities of the nodes of their own, which the moments of the
        // size alone could not give back
        forAll(quadrature.nodes(), nodei)
        {
            volVectorField& U = quadrature.nodes()[nodei].velocityAbscissae();

            forAll(U, celli)
            {
                U[celli] += vector(0.05, 0.01, -0.02)*scalar(nodei + 1);
            }
        }

        quadrature.updateMoments();
        quadrature.updateQuadrature();

        List<scalarField> weights(nNodes);
        List<scalarField> masses(nNodes);
        List<vectorField> velocities(nNodes);

        forAll(quadrature.nodes(), nodei)
        {
            const volVelocityNode& node = quadrature.nodes()[nodei];
            weights[nodei] = node.weight().primitiveField();
            masses[nodei] = node.abscissae()[0].primitiveField();
            velocities[nodei] = node.velocityAbscissae().primitiveField();
        }

        // Written at a time of its own, read back by a quadrature built
        // anew, as a restart does
        runTime.setTime(1.0, 1);

        forAll(moments, mi)
        {
            moments[mi].write();
        }

        const fileName written(runTime.timePath());

        quadraturePtr.clear();
        quadraturePtr.reset
        (
            new velocityQuadratureApproximation("air", mesh, supports)
        );

        scalar weightDiff = 0;
        scalar massDiff = 0;
        scalar velocityDiff = 0;

        forAll(quadraturePtr().nodes(), nodei)
        {
            const volVelocityNode& node = quadraturePtr().nodes()[nodei];

            weightDiff =
                max
                (
                    weightDiff,
                    gMax(mag(node.weight().primitiveField() - weights[nodei]))
                );

            massDiff =
                max
                (
                    massDiff,
                    gMax
                    (
                        mag(node.abscissae()[0].primitiveField() - masses[nodei])
                    )
                );

            velocityDiff =
                max
                (
                    velocityDiff,
                    gMax
                    (
                        mag
                        (
                            node.velocityAbscissae().primitiveField()
                          - velocities[nodei]
                        )
                    )
                );
        }

        // Relative to the largest weight, the largest mass and Umax. The
        // nodes agree to round-off, not to the last bit: those before were
        // inverted from the moments before these were rebuilt from the
        // nodes, and the moments written are the rebuilt ones. A velocity
        // not read back would differ by the increment given above.
        weightDiff /= wMax;
        massDiff /= max(groups[0].masses);
        velocityDiff /= Umax;

        Info<< "    largest relative difference of a weight " << weightDiff
            << ", of a mass " << massDiff << ", of a velocity "
            << velocityDiff << endl;

        rmDir(written);

        check
        (
            max(weightDiff, max(massDiff, velocityDiff)) < 1e-12,
            "the nodes read back are the nodes written, velocities included"
        );

        runTime.setTime(0.0, 0);
    }


    // * * * * * * * * * * * * * * * Transport * * * * * * * * * * * * * * //

    velocityQuadratureApproximation& q = quadraturePtr();
    volVelocityMomentFieldSet& m = q.moments();

    const dictionary& schemeDict = q.subDict("momentAdvection");

    // Every face a flux crosses on the line, internal or on a patch, with
    // the cells of its two sides: the cell across for a cyclic face, which
    // is listed from both of its patches, each seeing it from its own cell,
    // and none (-1) on a patch that is not coupled
    struct faceSides
    {
        label patchi;
        label facei;
        label own;
        label nei;
        vector Sf;
        scalar x;
    };

    DynamicList<faceSides> lineFaces;

    {
        auto xOf = [&line](const vector& p)
        {
            return (p.x() - line.x0)/line.length;
        };

        for (label facei = 0; facei < mesh.nInternalFaces(); facei++)
        {
            lineFaces.append
            ({
                -1, facei, mesh.owner()[facei], mesh.neighbour()[facei],
                mesh.Sf()[facei], xOf(mesh.Cf()[facei])
            });
        }

        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& patch = mesh.boundary()[patchi];

            // The empty patches have no faces as finite volume patches
            const labelUList& own = patch.faceCells();
            labelList nei(own.size(), -1);

            if (isA<cyclicFvPatch>(patch))
            {
                nei =
                    refCast<const cyclicFvPatch>(patch).neighbFvPatch()
                   .faceCells();
            }

            forAll(own, facei)
            {
                lineFaces.append
                ({
                    patchi, facei, own[facei], nei[facei],
                    mesh.Sf().boundaryField()[patchi][facei],
                    xOf(mesh.Cf().boundaryField()[patchi][facei])
                });
            }
        }
    }

    // The value of a face field on a face of the line, and setting it
    auto at = [](const surfaceScalarField& f, const faceSides& s)
    {
        return
            s.patchi < 0
          ? f[s.facei]
          : f.boundaryField()[s.patchi][s.facei];
    };

    auto setAt = [](surfaceScalarField& f, const faceSides& s, const scalar v)
    {
        if (s.patchi < 0)
        {
            f[s.facei] = v;
        }
        else
        {
            f.boundaryFieldRef()[s.patchi][s.facei] = v;
        }
    };

    // A volumetric flux of zero on every face, oriented as a flux is
    auto newFlux = [&](const word& name)
    {
        tmp<surfaceScalarField> tphi
        (
            new surfaceScalarField
            (
                IOobject(name, runTime.timeName(), mesh),
                mesh,
                dimensionedScalar(dimVolume/dimTime, Zero)
            )
        );

        tphi.ref().setOriented();

        return tphi;
    };

    // A quantity of a node per unit weight, uniform
    auto newUniform = [&](const word& name, const scalar value)
    {
        return
            new volScalarField
            (
                IOobject(name, runTime.timeName(), mesh),
                mesh,
                dimensionedScalar(dimless, value)
            );
    };

    // The moment of the orders of moment mi carried by a node of weight w,
    // size x and velocity U
    auto nodeMoment = [&]
    (
        const label mi,
        const scalar w,
        const scalar x,
        const vector& U
    )
    {
        scalar v = w*std::pow(x, scalar(orders[mi][0]));

        for (direction cmpt = 0; cmpt < 3; cmpt++)
        {
            v *= std::pow(U[cmpt], scalar(orders[mi][cmpt + 1]));
        }

        return v;
    };

    // The step at the Courant number of the case, from the one the scheme
    // reports for a unit step, which is that of its fastest node
    auto stepFor = [&](const scalar Co)
    {
        q.updateQuadrature();

        autoPtr<velocityMomentAdvection> advection
        (
            velocityMomentAdvection::New(schemeDict, q, supports)
        );

        runTime.setDeltaT(1.0);

        return Co/advection().CoNum();
    };

    //- Advect for a number of steps, and return the largest relative drift
    //  of the integral of every moment, whether every cell stayed
    //  realizable, and the integrals at the end
    auto run = [&]
    (
        const label steps,
        const scalar deltaT,
        scalarList& drift,
        bool& realizable,
        scalarList& final
    )
    {
        autoPtr<velocityMomentAdvection> advection
        (
            velocityMomentAdvection::New(schemeDict, q, supports)
        );

        runTime.setDeltaT(deltaT);

        auto integrals = [&]()
        {
            scalarList sums(m.size(), Zero);

            forAll(m, mi)
            {
                sums[mi] = gSum(m[mi].primitiveField()*mesh.V());
            }

            return sums;
        };

        const scalarList initial(integrals());

        // The scale of every integral: its magnitude or, for a velocity
        // moment where it is larger, Umax times that of the size moment of
        // the same order
        scalarList scale(m.size());

        forAll(m, mi)
        {
            labelList sizeOrder(4, Zero);
            sizeOrder[0] = orders[mi][0];

            scale[mi] =
                max
                (
                    mag(initial[mi]),
                    Umax*mag(initial[indexOf(orders, sizeOrder)])
                );
        }

        drift = scalarList(m.size(), Zero);
        realizable = true;

        for (label stepi = 0; stepi < steps; stepi++)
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

            const scalarList now(integrals());

            forAll(now, mi)
            {
                drift[mi] =
                    max(drift[mi], mag(now[mi] - initial[mi])/scale[mi]);
            }

            if (realizable)
            {
                // The masses are positive, so no moment of the size can be
                // negative, whatever the inversion makes of the cell
                forAll(m, mi)
                {
                    if (orders[mi][1] + orders[mi][2] + orders[mi][3] != 0)
                    {
                        continue;
                    }

                    const scalar mScale =
                        max(mag(initial[mi])/gSum(mesh.V()), VSMALL);

                    if (gMin(m[mi].primitiveField()) < -1e-12*mScale)
                    {
                        realizable = false;
                    }
                }

                q.updateQuadrature();

                forAll(q.nodes(), nodei)
                {
                    const volVelocityNode& node = q.nodes()[nodei];

                    forAll(mesh.C(), celli)
                    {
                        const scalar w = node.weight()[celli];

                        if
                        (
                            w < -1e-12*wMax
                         || (w > smallM0 && node.abscissae()[0][celli] <= 0)
                        )
                        {
                            realizable = false;
                        }
                    }
                }
            }
        }

        final = integrals();
    };

    // A period is the number of cells over the Courant number: nodes of
    // equal velocity are then back where they started on a periodic mesh
    const scalar Co = testDict.get<scalar>("Co");
    const scalar periods = testDict.getOrDefault<scalar>("periods", 1);
    const label nSteps = label(periods*scalar(nCells)/Co + 0.5);

    if
    (
        wanted("conservation") || wanted("realizability")
     || wanted("wallConservation") || wanted("emptied")
    )
    {
        Info<< nl << "Transport at Co = " << Co << " for " << nSteps
            << " steps" << endl;

        setGroups(groups, mesh, line, orders, m);
        const scalar deltaT = stepFor(Co);

        scalarList drift;
        bool realizable;
        scalarList final;

        run(nSteps, deltaT, drift, realizable, final);

        Info<< "    largest drift of an integral " << max(drift) << endl;

        forAll(drift, mi)
        {
            if (drift[mi] > 1e-12)
            {
                Info<< "      moment " << orders[mi] << " drifts by "
                    << drift[mi] << endl;
            }
        }

        if (wanted("conservation"))
        {
            // The moments of the size are conserved to round-off. Those of
            // the velocity are rebuilt from the nodes at every inversion,
            // and a negligible node, of weight at most smallM0 or of a
            // share at most smallVelocityWeight of every moment its
            // velocity is solved from, has the mean velocity of its cell:
            // its share of the velocity moments moves by as much, in the
            // cells of the tails of the population.
            scalar sizeDrift = 0;
            scalar velocityDrift = 0;

            forAll(orders, mi)
            {
                const labelList& order = orders[mi];

                if (order[1] + order[2] + order[3] == 0)
                {
                    sizeDrift = max(sizeDrift, drift[mi]);
                }
                else
                {
                    velocityDrift = max(velocityDrift, drift[mi]);
                }
            }

            Info<< "    drift of the moments of the size " << sizeDrift
                << ", of the velocity moments " << velocityDrift << endl;

            check(sizeDrift < 1e-12, "the moments of the size are conserved");

            // Bounded by the share of the negligible nodes: a scheme that
            // keeps fronts sharper leaves more of them, and the case may
            // set the tolerance
            check
            (
                velocityDrift
              < testDict.getOrDefault<scalar>("velocityDriftTolerance", 1e-4),
                "the velocity moments are conserved but for the share of "
                "the negligible nodes"
            );
        }

        if (wanted("realizability"))
        {
            check
            (
                realizable,
                "every cell keeps non-negative moments of the size, weights "
                "and positive masses"
            );
        }

        if (wanted("wallConservation"))
        {
            // The moments of the size and the momentum along the walls
            scalar sizeDrift = 0;
            scalar tangentialDrift = 0;

            forAll(orders, mi)
            {
                const labelList& order = orders[mi];

                if (order[1] + order[2] + order[3] == 0)
                {
                    sizeDrift = max(sizeDrift, drift[mi]);
                }
                else if (order[1] == 0)
                {
                    tangentialDrift = max(tangentialDrift, drift[mi]);
                }
            }

            Info<< "    drift of the moments of the size " << sizeDrift
                << ", of the momentum along the walls " << tangentialDrift
                << endl;

            check
            (
                sizeDrift < 1e-12,
                "the moments of the size are conserved between walls"
            );

            // As on a periodic mesh, but for the share of the negligible
            // nodes, which have the mean velocity of their cell
            check
            (
                tangentialDrift < 1e-4,
                "the momentum along the walls is conserved"
            );
        }

        if (wanted("emptied"))
        {
            const label m0 = indexOf(orders, labelList({0, 0, 0, 0}));

            setGroups(groups, mesh, line, orders, m);
            const scalar initial = gSum(m[m0].primitiveField()*mesh.V());

            const scalar left = final[m0]/initial;

            Info<< "    left in the domain " << left << endl;

            check
            (
                left < testDict.get<scalar>("emptiedTolerance"),
                "the population has left through the outflows"
            );
        }
    }

    if (wanted("shift"))
    {
        Info<< nl << "Shift at Co = 1" << endl;

        const List<group> shiftGroups(readGroups(testDict, "shiftGroups"));

        setGroups(shiftGroups, mesh, line, orders, m);

        const PtrList<volScalarField> initial
        (
            [&]()
            {
                PtrList<volScalarField> l(m.size());
                forAll(m, mi)
                {
                    l.set(mi, new volScalarField(m[mi]));
                }
                return l;
            }()
        );

        const scalar deltaT = stepFor(1.0);

        scalarList drift;
        bool realizable;
        scalarList final;

        run(nCells, deltaT, drift, realizable, final);

        scalar error = 0;

        forAll(m, mi)
        {
            const scalar scale =
                max(gMax(mag(initial[mi].primitiveField())), VSMALL);

            error =
                max
                (
                    error,
                    gMax
                    (
                        mag
                        (
                            m[mi].primitiveField()
                          - initial[mi].primitiveField()
                        )
                    )/scale
                );
        }

        Info<< "    largest difference from the initial moments " << error
            << endl;

        check
        (
            error < 1e-10,
            "after a period the moments are the initial ones"
        );
    }

    if (wanted("mirror"))
    {
        Info<< nl << "Mirror images" << endl;

        List<group> mirrorGroups(groups.size());

        forAll(groups, gi)
        {
            mirrorGroups[gi] = groups[gi].mirrored();
        }

        // A scheme whose limiter makes discrete choices can amplify the
        // round-off of the two runs once a choice flips: it is compared
        // over mirrorPeriods, the periods of the case by default
        const label nMirrorSteps =
            label
            (
                testDict.getOrDefault<scalar>("mirrorPeriods", periods)
               *scalar(nCells)/Co + 0.5
            );

        setGroups(groups, mesh, line, orders, m);
        const scalar deltaT = stepFor(Co);

        scalarList drift;
        bool realizable;
        scalarList final;

        run(nMirrorSteps, deltaT, drift, realizable, final);

        const PtrList<volScalarField> right
        (
            [&]()
            {
                PtrList<volScalarField> l(m.size());
                forAll(m, mi)
                {
                    l.set(mi, new volScalarField(m[mi]));
                }
                return l;
            }()
        );

        setGroups(mirrorGroups, mesh, line, orders, m);
        run(nMirrorSteps, deltaT, drift, realizable, final);

        scalar error = 0;

        forAll(m, mi)
        {
            // A moment of an odd order in the velocity along x changes sign
            const scalar sign = orders[mi][1] % 2 ? -1 : 1;
            const scalar scale = scaleOf(mi);

            forAll(mesh.C(), celli)
            {
                error =
                    max
                    (
                        error,
                        mag
                        (
                            m[mi][celli]
                          - sign*right[mi][line.mirror(celli)]
                        )/scale
                    );
            }
        }

        Info<< "    largest difference from the mirror image " << error
            << endl;

        check(error < 1e-10, "the result does not know left from right");
    }

    if (wanted("nodeFluxes"))
    {
        Info<< nl << "One flux per node on every face" << endl;

        // The groups of the case, or those named by nodeFluxGroups: for a
        // scheme that reconstructs the nodes on the faces, groups whose
        // sizes vary along the line, so that the face nodes are not the
        // nodes of their cell
        const List<group> fluxGroups
        (
            readGroups
            (
                testDict,
                testDict.getOrDefault<word>("nodeFluxGroups", "groups")
            )
        );

        setGroups(fluxGroups, mesh, line, orders, m);
        q.updateQuadrature();

        autoPtr<velocityMomentAdvection> advection
        (
            velocityMomentAdvection::New(schemeDict, q, supports)
        );

        const bool firstOrder =
            schemeDict.get<word>("velocityMomentAdvection")
         == "firstOrderKinetic";

        // A step at which the fastest flux moves a fifth of a cell, below
        // the bound 1/(F + 1) of the zeta scheme, a third on this line: no
        // cell takes its own nodes on its faces, and the face nodes stay
        // the ones the fluxes and their derivatives are taken on
        const scalar dx = line.length/scalar(nCells);
        const scalar Uref = Umax;
        runTime.setDeltaT(0.2*dx/(1.2*Uref));

        const scalar c0 = fluxGroups[0].centre;

        // The speed of a node at x: zero within 0.025 of the centre of the
        // population, elsewhere of the sign of sin(6 pi d) for all the
        // nodes, every node at its own speed. Where all the nodes on a face
        // flow one way the face nodes of the zeta scheme do too, their
        // fluxes being non-negative combinations of those of the nodes, so
        // the flux of a quantity is linear in the flux of every node there
        auto uOf = [&](const label nodei, const scalar x)
        {
            scalar d = x - c0;
            d -= std::round(d);

            if (mag(d) < 0.025)
            {
                return scalar(0);
            }

            const scalar twoPi = constant::mathematical::twoPi;

            return
                Uref*Foam::sin(3*twoPi*d)
               *(0.6 + 0.2*nodei + 0.2*Foam::sin(twoPi*x + nodei));
        };

        // The flux of every node: of its speed on the internal and cyclic
        // faces, the two patches of a cyclic face seeing opposite ones; on
        // a patch that is not coupled out for the first node, in for the
        // second and none for the third
        PtrList<surfaceScalarField> phis(nNodes);
        scalar magSfMax = 0;

        forAll(phis, nodei)
        {
            phis.set(nodei, newFlux("phi").ptr());

            for (const faceSides& s : lineFaces)
            {
                scalar phi = uOf(nodei, s.x)*s.Sf.x();

                if (s.nei < 0)
                {
                    const scalar patchSpeeds[3] = {0.5, -0.5, 0};

                    phi = patchSpeeds[nodei % 3]*Uref*mag(s.Sf);
                }

                setAt(phis[nodei], s, phi);
                magSfMax = max(magSfMax, mag(s.Sf));
            }
        }

        const scalar phiScale = 1.2*Uref*magSfMax;

        auto wOf = [&](const label nodei, const label celli)
        {
            return q.nodes()[nodei].weight()[celli];
        };

        auto xOf = [&](const label nodei, const label celli)
        {
            return q.nodes()[nodei].abscissae()[0][celli];
        };

        auto UOf = [&](const label nodei, const label celli)
        {
            return q.nodes()[nodei].velocityAbscissae()[celli];
        };

        // The size of a node on a patch that is not coupled: the value of
        // the patch, which the transport interpolates there
        auto xPatch = [&](const label nodei, const faceSides& s)
        {
            return
                q.nodes()[nodei].abscissae()[0]
               .boundaryField()[s.patchi][s.facei];
        };

        advection().prepareNodeFluxes();
        advection().setNodeFaceFluxes(phis);

        check
        (
            advection().hasNodeFluxes(),
            "the scheme keeps the fluxes of the nodes"
        );

        // The flux of every node on the two sides of every face: the one
        // given, on the internal and cyclic faces and on a patch that lets
        // the nodes out and in; none entering through a patch that lets
        // them out only
        scalar sideError = 0;
        label nClipped = 0;
        label nReturning = 0;

        forAll(phis, nodei)
        {
            const surfaceScalarField& phiOwn = advection().phiOwn(nodei);
            const surfaceScalarField& phiNei = advection().phiNei(nodei);

            for (const faceSides& s : lineFaces)
            {
                const scalar phi = at(phis[nodei], s);
                scalar expected = phi;

                if (s.nei < 0)
                {
                    if (!advection().correctable(s.patchi))
                    {
                        continue;
                    }

                    const bool present = wOf(nodei, s.own) > 0;

                    if (!advection().admitsInflow(s.patchi))
                    {
                        expected = max(phi, scalar(0));
                        nClipped += (phi < 0 && present);
                    }
                    else
                    {
                        nReturning += (phi < 0 && present);
                    }
                }

                sideError =
                    max
                    (
                        sideError,
                        max
                        (
                            mag(at(phiOwn, s) - expected),
                            mag(at(phiNei, s) - expected)
                        )/phiScale
                    );
            }
        }

        reduce(nClipped, sumOp<label>());
        reduce(nReturning, sumOp<label>());

        Info<< "    largest error of the flux of a node on a side of a face "
            << sideError << "; " << nClipped << " patch faces where a node "
            << "is pushed in through a patch that lets it out only, "
            << nReturning << " through one that lets it in" << endl;

        check
        (
            sideError == 0,
            "the two sides of a face carry the flux given, none entering "
            "through a patch that lets the nodes out only"
        );

        const volScalarField one
        (
            IOobject("one", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(dimless, 1)
        );

        // The flux of a quantity of a node, the number of its particles and
        // their mass: its weight and the quantity of the side the flux comes
        // from, the cell next to a patch on its inner side and the value of
        // the patch on its outer side. The face nodes of the first-order
        // scheme are the nodes of the cells; those of the zeta scheme are
        // reconstructed, and are checked through the derivatives below
        if (firstOrder)
        {
            scalar fluxError = 0;

            forAll(phis, nodei)
            {
                const volScalarField& x = q.nodes()[nodei].abscissae()[0];

                const surfaceScalarField numberFlux
                (
                    advection().flux(nodei, one)
                );

                const surfaceScalarField massFlux(advection().flux(nodei, x));

                const surfaceScalarField& phiOwn = advection().phiOwn(nodei);
                const surfaceScalarField& phiNei = advection().phiNei(nodei);

                List<scalar> numberExpected(lineFaces.size(), Zero);
                List<scalar> massExpected(lineFaces.size(), Zero);
                scalar numberScale = VSMALL;
                scalar massScale = VSMALL;

                forAll(lineFaces, fi)
                {
                    const faceSides& s = lineFaces[fi];

                    if (s.nei < 0 && !advection().correctable(s.patchi))
                    {
                        continue;
                    }

                    const scalar pOwn = max(at(phiOwn, s), scalar(0));
                    const scalar pNei = min(at(phiNei, s), scalar(0));

                    const scalar wo = wOf(nodei, s.own);
                    const scalar xo = xOf(nodei, s.own);
                    const scalar wn = s.nei < 0 ? wo : wOf(nodei, s.nei);
                    const scalar xn =
                        s.nei < 0 ? xPatch(nodei, s) : xOf(nodei, s.nei);

                    numberExpected[fi] = wo*pOwn + wn*pNei;
                    massExpected[fi] = wo*xo*pOwn + wn*xn*pNei;

                    numberScale = max(numberScale, mag(numberExpected[fi]));
                    massScale = max(massScale, mag(massExpected[fi]));
                }

                forAll(lineFaces, fi)
                {
                    const faceSides& s = lineFaces[fi];

                    if (s.nei < 0 && !advection().correctable(s.patchi))
                    {
                        continue;
                    }

                    fluxError =
                        max
                        (
                            fluxError,
                            max
                            (
                                mag(at(numberFlux, s) - numberExpected[fi])
                               /numberScale,
                                mag(at(massFlux, s) - massExpected[fi])
                               /massScale
                            )
                        );
                }
            }

            Info<< "    largest error of the flux of the number and of the "
                << "mass of a node " << fluxError << endl;

            check
            (
                fluxError < 1e-14,
                "the flux of a quantity of a node is its weight and the "
                "quantity of the side the flux comes from times the flux"
            );
        }

        // The face value of a node is the derivative of the total flux of a
        // quantity the nodes carry with respect to the flux of that node.
        // The total flux is linear in it where no face node turns, so a
        // difference quotient on a flux 1.1 times the one given is exact to
        // round-off. Where the node is at rest, a flux of 0.01 Uref |Sf|
        // either way gives the derivative of each side, and the face value
        // is their average, on an outflow patch the inner side's. The
        // quantities: the number of every node, and its mass times one
        // plus its index, so that every face node carries its own.
        PtrList<volScalarField> numbers(nNodes);
        PtrList<volScalarField> masses(nNodes);
        PtrList<volScalarField> scaledMasses(nNodes);

        forAll(numbers, nodei)
        {
            const volScalarField& x = q.nodes()[nodei].abscissae()[0];

            numbers.set(nodei, new volScalarField("number", one));
            masses.set(nodei, new volScalarField("mass", x));
            scaledMasses.set
            (
                nodei,
                new volScalarField("scaledMass", (1.0 + nodei)*x)
            );
        }

        auto totalFlux = [&](const PtrList<volScalarField>& qs)
        {
            tmp<surfaceScalarField> ttotal(advection().flux(0, qs[0]));

            for (label nodej = 1; nodej < nNodes; nodej++)
            {
                ttotal.ref() += advection().flux(nodej, qs[nodej]);
            }

            return ttotal;
        };

        surfaceScalarField towardsNei(newFlux("towardsNei"));
        surfaceScalarField towardsOwn(newFlux("towardsOwn"));
        towardsNei = dimensionedScalar(dimVolume/dimTime, 1);
        towardsOwn = dimensionedScalar(dimVolume/dimTime, -1);

        auto derivativeCheck = [&]
        (
            const PtrList<volScalarField>& qs,
            const word& what
        )
        {
            const scalar delta = 0.1;
            const scalar eps = 0.01*Uref;

            scalar slopeError = 0;
            scalar sideError = 0;
            scalar averageError = 0;
            label nPositive = 0;
            label nNegative = 0;
            label nAtRest = 0;
            label nTwoSides = 0;

            advection().setNodeFaceFluxes(phis);
            const surfaceScalarField total0(totalFlux(qs));

            PtrList<surfaceScalarField> trial(nNodes);

            forAll(trial, nodei)
            {
                trial.set(nodei, new surfaceScalarField(phis[nodei]));
            }

            forAll(phis, nodei)
            {
                const surfaceScalarField value
                (
                    advection().faceValue(nodei, qs, phis[nodei])
                );

                const surfaceScalarField valueOwn
                (
                    advection().faceValue(nodei, qs, towardsNei)
                );

                const surfaceScalarField valueNei
                (
                    advection().faceValue(nodei, qs, towardsOwn)
                );

                scalar scale = VSMALL;

                for (const faceSides& s : lineFaces)
                {
                    scale =
                        max
                        (
                            scale,
                            max(mag(at(valueOwn, s)), mag(at(valueNei, s)))
                        );
                }

                // Every flux scaled, the sign of none changed
                trial[nodei] = (1 + delta)*phis[nodei];
                advection().setNodeFaceFluxes(trial);
                const surfaceScalarField totalScaled(totalFlux(qs));

                // The faces at rest moved either way
                surfaceScalarField push(newFlux("push"));

                for (const faceSides& s : lineFaces)
                {
                    if (at(phis[nodei], s) == 0)
                    {
                        setAt(push, s, eps*mag(s.Sf));
                    }
                }

                trial[nodei] = phis[nodei] + push;
                advection().setNodeFaceFluxes(trial);
                const surfaceScalarField totalPlus(totalFlux(qs));

                trial[nodei] = phis[nodei] - push;
                advection().setNodeFaceFluxes(trial);
                const surfaceScalarField totalMinus(totalFlux(qs));

                trial[nodei] = phis[nodei];

                for (const faceSides& s : lineFaces)
                {
                    if (s.nei < 0 && !advection().correctable(s.patchi))
                    {
                        continue;
                    }

                    const scalar phi = at(phis[nodei], s);
                    const bool carries =
                        max(mag(at(valueOwn, s)), mag(at(valueNei, s)))
                      > 1e-6*scale;

                    if (phi != 0)
                    {
                        const scalar slope =
                            (at(totalScaled, s) - at(total0, s))
                           /(delta*phi);

                        slopeError =
                            max
                            (
                                slopeError,
                                mag(slope - at(value, s))/scale
                            );

                        if (carries)
                        {
                            nPositive += (phi > 0);
                            nNegative += (phi < 0);
                        }

                        continue;
                    }

                    const scalar p = at(push, s);

                    const scalar slopePlus =
                        (at(totalPlus, s) - at(total0, s))/p;

                    const scalar slopeMinus =
                        (at(totalMinus, s) - at(total0, s))/(-p);

                    sideError =
                        max
                        (
                            sideError,
                            max
                            (
                                mag(slopePlus - at(valueOwn, s)),
                                mag(slopeMinus - at(valueNei, s))
                            )/scale
                        );

                    // The average of the two sides inside, the inner side
                    // on a patch that lets the nodes out
                    const scalar expected =
                        s.nei < 0
                      ? at(valueOwn, s)
                      : 0.5*(at(valueOwn, s) + at(valueNei, s));

                    averageError =
                        max(averageError, mag(at(value, s) - expected)/scale);

                    if (carries)
                    {
                        nAtRest++;

                        nTwoSides +=
                            (
                                s.nei >= 0
                             && mag(at(valueOwn, s) - at(valueNei, s))
                              > 1e-6*scale
                            );
                    }
                }
            }

            advection().setNodeFaceFluxes(phis);

            reduce(nPositive, sumOp<label>());
            reduce(nNegative, sumOp<label>());
            reduce(nAtRest, sumOp<label>());
            reduce(nTwoSides, sumOp<label>());

            Info<< "    the " << what.c_str() << " of the nodes, on "
                << nPositive << " faces flowing towards the neighbour, "
                << nNegative << " towards the owner and " << nAtRest
                << " at rest (" << nTwoSides << " with two sides that "
                << "differ): largest error of the face value against the "
                << "derivative " << slopeError << ", against the "
                << "derivatives of each side at rest " << sideError
                << ", of the average at rest " << averageError << endl;

            check
            (
                nPositive > 0 && nNegative > 0 && nTwoSides > 0,
                "the nodes flow both ways and are at rest between cells "
                "that differ"
            );

            check
            (
                slopeError < 1e-10,
                "the face value of a node is the derivative of the flux of "
                "the " + what + " with respect to its flux"
            );

            check
            (
                sideError < 1e-10,
                "where a node is at rest, the face value of each side is the "
                "derivative of the flux moving it that way"
            );

            check
            (
                averageError < 1e-14,
                "where a node is at rest, its face value is the average of "
                "its two sides"
            );
        };

        // Where the face nodes are reconstructed, the flux of node i moves
        // the face nodes of other sizes: its face value with the number of
        // another node k alone is the weight of face node k times L_i(x_k),
        // the weight of node i in the velocity at the size of face node k,
        // which is not zero on some faces
        if (!firstOrder)
        {
            label nMixed = 0;

            forAll(q.nodes(), nodek)
            {
                PtrList<volScalarField> numberOfk(nNodes);

                forAll(numberOfk, nodej)
                {
                    numberOfk.set
                    (
                        nodej,
                        newUniform("number", nodej == nodek ? 1 : 0)
                    );
                }

                forAll(q.nodes(), nodei)
                {
                    if (nodei == nodek)
                    {
                        continue;
                    }

                    const surfaceScalarField valueOwn
                    (
                        advection().faceValue(nodei, numberOfk, towardsNei)
                    );

                    const surfaceScalarField valueNei
                    (
                        advection().faceValue(nodei, numberOfk, towardsOwn)
                    );

                    for (const faceSides& s : lineFaces)
                    {
                        const scalar wk = wOf(nodek, s.own);

                        nMixed +=
                            (
                                mag(at(valueOwn, s)) > 1e-6*wk
                             || mag(at(valueNei, s)) > 1e-6*wk
                            );
                    }
                }
            }

            reduce(nMixed, sumOp<label>());

            Info<< "    on " << nMixed << " faces and for a pair of nodes "
                << "the flux of one moves the face node of the other"
                << endl;

            check
            (
                nMixed > 0,
                "the face nodes of the case are not the nodes of their cells"
            );
        }

        derivativeCheck(numbers, "number");
        derivativeCheck(scaledMasses, "quantity of every node its own");

        // The moments transported on those fluxes: m0 and m1 move by the
        // divergence of the total flux of the number and of the mass of the
        // nodes. The zeta scheme takes a quantity of a bubble on a face as
        // the cell's scaled by the size of the face node over that of the
        // cell node, which is exact for the mass and not for the number:
        // with it only the mass is checked
        advection().setNodeFaceFluxes(phis);

        const surfaceScalarField numberFlux(totalFlux(numbers));
        const surfaceScalarField massFlux(totalFlux(masses));

        advection().updateWithNodeFluxes();

        const PtrList<volScalarField>& div = advection().divMoments();

        auto divergenceError = [&]
        (
            const label mi,
            const surfaceScalarField& flux
        )
        {
            const volScalarField expected(fvc::surfaceIntegrate(flux));
            const volScalarField scale(fvc::surfaceIntegrate(mag(flux)));

            return
                gMax
                (
                    mag
                    (
                        div[mi].primitiveField() - expected.primitiveField()
                    )
                )/max(gMax(scale.primitiveField()), VSMALL);
        };

        const label m0i = indexOf(orders, labelList({0, 0, 0, 0}));
        const label m1i = indexOf(orders, labelList({1, 0, 0, 0}));

        const scalar numberError = divergenceError(m0i, numberFlux);
        const scalar massError = divergenceError(m1i, massFlux);

        Info<< "    largest error of the divergence of the number "
            << numberError << ", of the mass " << massError << endl;

        if (firstOrder)
        {
            check
            (
                numberError < 1e-12,
                "the number is transported on the fluxes of the nodes"
            );
        }

        check
        (
            massError < 1e-12,
            "the mass is transported on the fluxes of the nodes"
        );

        // With the first order, the flux of every moment through a face is
        // the sum over the nodes of the moment of the node on the upwind
        // side times its flux; on a patch, the cell next to it on the inner
        // side and the size of the patch on the outer. The patch sets the
        // velocity of a node there, which this sum does not reproduce, so
        // the velocity moments are compared only away from the patches
        if (firstOrder)
        {
            boolList nextToPatch(nCells, false);

            for (const faceSides& s : lineFaces)
            {
                if (s.nei < 0)
                {
                    nextToPatch[s.own] = true;
                }
            }

            scalar momentError = 0;

            forAll(m, mi)
            {
                const bool sizeOnly =
                    orders[mi][1] + orders[mi][2] + orders[mi][3] == 0;

                scalarField expected(nCells, Zero);
                scalarField scale(nCells, Zero);

                for (const faceSides& s : lineFaces)
                {
                    scalar F = 0;

                    forAll(phis, nodei)
                    {
                        const scalar pOwn =
                            max(at(advection().phiOwn(nodei), s), scalar(0));

                        const scalar pNei =
                            min(at(advection().phiNei(nodei), s), scalar(0));

                        const scalar wo = wOf(nodei, s.own);
                        const vector Uo = UOf(nodei, s.own);

                        if (s.nei < 0)
                        {
                            const scalar xp = xPatch(nodei, s);

                            F +=
                                nodeMoment(mi, wo, xp, Uo)*pOwn
                              + nodeMoment(mi, wo, xp, Uo)*pNei;
                        }
                        else
                        {
                            F +=
                                nodeMoment(mi, wo, xOf(nodei, s.own), Uo)*pOwn
                              + nodeMoment
                                (
                                    mi,
                                    wOf(nodei, s.nei),
                                    xOf(nodei, s.nei),
                                    UOf(nodei, s.nei)
                                )*pNei;
                        }
                    }

                    const scalar Vo = mesh.V()[s.own];

                    expected[s.own] += F/Vo;
                    scale[s.own] += mag(F)/Vo;

                    if (s.patchi < 0)
                    {
                        const scalar Vn = mesh.V()[s.nei];

                        expected[s.nei] -= F/Vn;
                        scale[s.nei] += mag(F)/Vn;
                    }
                }

                const scalar s = max(gMax(scale), VSMALL);

                forAll(expected, celli)
                {
                    if (!sizeOnly && nextToPatch[celli])
                    {
                        continue;
                    }

                    momentError =
                        max
                        (
                            momentError,
                            mag(div[mi][celli] - expected[celli])/s
                        );
                }
            }

            Info<< "    largest error of the divergence of a moment "
                << momentError << endl;

            check
            (
                momentError < 1e-12,
                "every moment is carried by the flux of every node from the "
                "side it comes from"
            );
        }

        runTime.setTime(0.0, 0);
    }

    if (wanted("presence"))
    {
        Info<< nl << "The presence of a node on a face" << endl;

        // Two groups that overlap, so that the weight of the phase and
        // that of a node are not in proportion, one of them with an edge
        // on the cyclic faces
        const List<group> presenceGroups
        (
            readGroups(testDict, "presenceGroups")
        );

        setGroups(presenceGroups, mesh, line, orders, m);
        q.updateQuadrature();

        autoPtr<velocityMomentAdvection> advection
        (
            velocityMomentAdvection::New(schemeDict, q, supports)
        );

        // The weights of a node and of the phase in a cell: the mass of the
        // phase is the sum over the nodes of the weight times the mass
        auto wOf = [&](const label nodei, const label celli)
        {
            return q.nodes()[nodei].weight()[celli];
        };

        auto xiOf = [&](const label nodei, const label celli)
        {
            return q.nodes()[nodei].abscissae()[0][celli];
        };

        auto WOf = [&](const label celli)
        {
            scalar W = 0;

            forAll(q.nodes(), nodej)
            {
                W += wOf(nodej, celli)*xiOf(nodej, celli);
            }

            return W;
        };

        // The share of the owner side in a weight of the two sides, one
        // half where neither holds any
        auto ownShare = [](const scalar wo, const scalar wn)
        {
            return (wo + 0.5*VSMALL)/(wo + wn + VSMALL);
        };

        // The presence of every node on every face against the rule: the
        // share of its weight on the owner side, its own and not the
        // phase's
        advection().prepareNodeFluxes();

        {
            scalar error = 0;
            scalar neitherError = 0;
            scalar frontError = 0;
            scalar phaseApart = 0;
            label nNeither = 0;
            label nFront = 0;

            forAll(q.nodes(), nodei)
            {
                const surfaceScalarField presence
                (
                    advection().presenceShare(nodei)
                );

                for (const faceSides& s : lineFaces)
                {
                    if (s.nei < 0)
                    {
                        continue;
                    }

                    const scalar wo = wOf(nodei, s.own);
                    const scalar wn = wOf(nodei, s.nei);

                    const scalar nodeShare = ownShare(wo, wn);
                    const scalar p = at(presence, s);

                    error = max(error, mag(p - nodeShare));

                    // A node on neither side of a face carries nothing
                    // through it, and the share is one half
                    if (wo + wn == 0)
                    {
                        nNeither++;
                        neitherError = max(neitherError, mag(p - 0.5));
                    }

                    // At a front of a node the share is the side it is
                    // on, so that a quantity of the node interpolated
                    // with it is that side's
                    if ((wo > 0) != (wn > 0))
                    {
                        nFront++;
                        frontError =
                            max(frontError, mag(p - (wo > 0 ? 1 : 0)));
                    }

                    if (wo + wn > 0)
                    {
                        phaseApart =
                            max
                            (
                                phaseApart,
                                mag(ownShare(WOf(s.own), WOf(s.nei)) - nodeShare)
                            );
                    }
                }
            }

            Info<< "    largest error of the presence " << error << "; on "
                << nNeither << " faces a node is on neither side, at "
                << neitherError << " from one half; " << nFront
                << " faces of a front of a node, at " << frontError
                << " from its side; the shares of the phase and of a node "
                << "differ by " << phaseApart << " at most" << endl;

            check
            (
                error < 1e-14,
                "the presence of a node is its own share of the weight"
            );

            check
            (
                nNeither > 0 && neitherError < 1e-14,
                "the presence of a node on neither side is one half"
            );

            check
            (
                nFront > 0 && frontError < 1e-14,
                "at a front the presence of a node is the side it is on"
            );

            check
            (
                phaseApart > 1e-3,
                "the weights of the phase and of a node differ in the case"
            );
        }

        // With fluxes of both signs and at rest on a stretch, the two
        // sides of every face carry the one given, the mass of a node goes
        // with its weight and its mass from the side the flux comes from,
        // and the moments are carried on those fluxes
        auto uOf = [](const label nodei, const scalar x)
        {
            if (x > 0.25 && x < 0.3)
            {
                return scalar(0);
            }

            const scalar twoPi = constant::mathematical::twoPi;

            if (nodei == 0)
            {
                return 0.1 + 0.2*Foam::sin(twoPi*x);
            }
            else if (nodei == 1)
            {
                return -0.05 + 0.2*Foam::sin(twoPi*x + 1);
            }

            return 0.3*Foam::sin(2*twoPi*x);
        };

        PtrList<surfaceScalarField> phis(nNodes);
        scalar magSfMax = 0;

        forAll(phis, nodei)
        {
            phis.set(nodei, newFlux("phi").ptr());

            for (const faceSides& s : lineFaces)
            {
                setAt(phis[nodei], s, uOf(nodei, s.x)*s.Sf.x());
                magSfMax = max(magSfMax, mag(s.Sf));
            }
        }

        const scalar phiScale = 0.4*magSfMax;

        advection().prepareNodeFluxes();
        advection().setNodeFaceFluxes(phis);

        scalar sideError = 0;
        scalar massFluxError = 0;
        label nAtRest = 0;

        surfaceScalarField massFlux
        (
            IOobject("massFlux", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(dimMass/dimTime, 0)
        );

        massFlux.setOriented();

        forAll(phis, nodei)
        {
            const volScalarField& x = q.nodes()[nodei].abscissae()[0];
            const surfaceScalarField nodeMassFlux(advection().flux(nodei, x));

            for (const faceSides& s : lineFaces)
            {
                if (s.nei < 0)
                {
                    continue;
                }

                const scalar phi = at(phis[nodei], s);

                sideError =
                    max
                    (
                        sideError,
                        max
                        (
                            mag(at(advection().phiOwn(nodei), s) - phi),
                            mag(at(advection().phiNei(nodei), s) - phi)
                        )/phiScale
                    );

                const scalar wo = wOf(nodei, s.own);
                const scalar wn = wOf(nodei, s.nei);

                const scalar expected =
                    wo*xiOf(nodei, s.own)*max(phi, scalar(0))
                  + wn*xiOf(nodei, s.nei)*min(phi, scalar(0));

                massFluxError =
                    max
                    (
                        massFluxError,
                        mag(at(nodeMassFlux, s) - expected)
                       /(max(wo*xiOf(nodei, s.own), wn*xiOf(nodei, s.nei))
                        *phiScale + VSMALL)
                    );

                nAtRest += (phi == 0 && wo + wn > 0);

                setAt(massFlux, s, at(massFlux, s) + expected);
            }
        }

        advection().updateWithNodeFluxes();

        const label m1 = indexOf(orders, labelList({1, 0, 0, 0}));

        const volScalarField expectedDiv(fvc::surfaceIntegrate(massFlux));

        const scalar divError =
            gMax
            (
                mag
                (
                    advection().divMoments()[m1].primitiveField()
                  - expectedDiv.primitiveField()
                )
            )/max(gMax(mag(expectedDiv.primitiveField())), VSMALL);

        Info<< "    with one flux per node of both signs, at rest on "
            << nAtRest << " faces in the population: largest error of the "
            << "flux of a side " << sideError << ", of the mass of a node "
            << massFluxError << ", of the divergence of the mass "
            << divError << endl;

        check
        (
            sideError == 0,
            "the two sides of a face carry the flux given"
        );

        check
        (
            massFluxError < 1e-14,
            "the mass of a node goes with the weight and the mass of the "
            "side its flux comes from"
        );

        check
        (
            divError < 1e-12,
            "the mass is transported on the fluxes of the nodes"
        );
    }

    if (wanted("demotion"))
    {
        Info<< nl << "A cell demoted to first order keeps its own nodes on its "
            << "faces through the step" << endl;

        setGroups(groups, mesh, line, orders, m);
        q.updateQuadrature();

        autoPtr<velocityMomentAdvection> advection
        (
            velocityMomentAdvection::New(schemeDict, q, supports)
        );

        const scalar dx = line.length/scalar(nCells);
        const scalar deltaT = 0.2*dx/Umax;
        runTime.setDeltaT(deltaT);
        runTime++;

        // A cell on the flank of the group, where the moments of its faces
        // are not those of the cell
        const label celli =
            line.sorted
            [
                label
                (
                    (groups[0].centre - 0.25*groups[0].width)*scalar(nCells)
                )
            ];

        // Its faces, and the direction out of it on each
        surfaceScalarField out(newFlux("out"));
        DynamicList<faceSides> cellFaces;

        for (const faceSides& s : lineFaces)
        {
            if (s.own == celli)
            {
                setAt(out, s, 1);
                cellFaces.append(s);
            }
            else if (s.patchi < 0 && s.nei == celli)
            {
                setAt(out, s, -1);
                cellFaces.append(s);
            }
        }

        scalar wCell = 0;
        scalar mCell = 0;

        forAll(q.nodes(), nodek)
        {
            const scalar w = q.nodes()[nodek].weight()[celli];

            wCell += w;
            mCell += w*q.nodes()[nodek].abscissae()[0][celli];
        }

        // How far the face nodes of the cell are from its own nodes. The
        // face value of node i on the side of the cell, with the number or
        // the mass of node k alone, is the weight or the mass of face node
        // k times L_i(x_k), the weight of node i in the velocity at the
        // size of face node k. With the cell's own nodes it is the weight
        // or the mass of node k of the cell where i is k, and zero elsewhere
        auto fromOwnNodes = [&]()
        {
            scalar deviation = 0;

            forAll(q.nodes(), nodek)
            {
                PtrList<volScalarField> numberOfk(nNodes);
                PtrList<volScalarField> massOfk(nNodes);

                forAll(numberOfk, nodej)
                {
                    numberOfk.set
                    (
                        nodej,
                        newUniform("number", nodej == nodek ? 1 : 0)
                    );

                    massOfk.set
                    (
                        nodej,
                        new volScalarField
                        (
                            "mass",
                            (nodej == nodek ? 1.0 : 0.0)
                           *q.nodes()[nodej].abscissae()[0]
                        )
                    );
                }

                const scalar wk = q.nodes()[nodek].weight()[celli];
                const scalar xk = q.nodes()[nodek].abscissae()[0][celli];

                forAll(q.nodes(), nodei)
                {
                    const surfaceScalarField number
                    (
                        advection().faceValue(nodei, numberOfk, out)
                    );

                    const surfaceScalarField mass
                    (
                        advection().faceValue(nodei, massOfk, out)
                    );

                    const scalar wExpected = nodei == nodek ? wk : 0;
                    const scalar mExpected = nodei == nodek ? wk*xk : 0;

                    for (const faceSides& s : cellFaces)
                    {
                        deviation =
                            max
                            (
                                deviation,
                                max
                                (
                                    mag(at(number, s) - wExpected)/wCell,
                                    mag(at(mass, s) - mExpected)/mCell
                                )
                            );
                    }
                }
            }

            return deviation;
        };

        // Every node leaving the cell through each of its faces at nine
        // tenths of a cell over the step, above the bound 1/(F + 1) = 1/3
        // of the reconstruction, and at rest elsewhere
        PtrList<surfaceScalarField> phis(nNodes);

        forAll(phis, nodei)
        {
            phis.set
            (
                nodei,
                new surfaceScalarField
                (
                    "phi",
                    (0.9*mesh.V()[celli]/deltaT)*out
                )
            );
        }

        advection().prepareNodeFluxes();
        const scalar atStart = fromOwnNodes();

        advection().setNodeFaceFluxes(phis);
        const scalar beforeTransport = fromOwnNodes();

        advection().updateWithNodeFluxes();
        const scalar afterTransport = fromOwnNodes();

        // Prepared again within the step, as a solver does in its
        // correctors
        advection().prepareNodeFluxes();
        const scalar sameStep = fromOwnNodes();

        // and its nodes leave it on its own weights
        advection().setNodeFaceFluxes(phis);

        scalar fluxError = 0;

        const autoPtr<volScalarField> one(newUniform("one", 1));

        forAll(phis, nodei)
        {
            const surfaceScalarField number(advection().flux(nodei, one()));
            const scalar w = q.nodes()[nodei].weight()[celli];

            for (const faceSides& s : cellFaces)
            {
                fluxError =
                    max
                    (
                        fluxError,
                        mag(at(number, s) - w*at(phis[nodei], s))
                       /(wCell*mag(at(phis[nodei], s)))
                    );
            }
        }

        // The next step reconstructs it again, and the fluxes prepared
        // again after a transport within the bound, at a fifth of a cell,
        // still reconstruct it
        runTime++;
        advection().prepareNodeFluxes();
        const scalar nextStep = fromOwnNodes();

        forAll(phis, nodei)
        {
            phis[nodei] *= 0.2/0.9;
        }

        advection().setNodeFaceFluxes(phis);
        advection().updateWithNodeFluxes();
        advection().prepareNodeFluxes();
        const scalar withinBound = fromOwnNodes();

        Info<< "    cell " << celli << ", the face nodes from its own nodes: "
            << "at the start " << atStart << ", with the fluxes set "
            << beforeTransport << ", after the transport " << afterTransport
            << ", made ready again in the step " << sameStep
            << ", in the next step " << nextStep << ", after a transport "
            << "within the bound " << withinBound << "; largest error of "
            << "the flux of a node leaving it on its weight " << fluxError
            << endl;

        check
        (
            atStart > 1e-3 && beforeTransport == atStart,
            "the cell reconstructs its faces"
        );

        check
        (
            afterTransport < 1e-14,
            "a cell a face node leaves faster than the reconstruction allows "
            "takes its own nodes on its faces"
        );

        check
        (
            sameStep < 1e-14 && fluxError < 1e-14,
            "it keeps them when the fluxes are made ready again within the "
            "step, and its nodes leave on its weights"
        );

        check
        (
            mag(nextStep - atStart) < 1e-14*max(atStart, SMALL),
            "the next step reconstructs it again as at the start"
        );

        check
        (
            mag(withinBound - atStart) < 1e-14*max(atStart, SMALL),
            "a flux within the bound does not give the cell its own nodes"
        );

        runTime.setTime(0.0, 0);
    }

    if (wanted("inflow"))
    {
        Info<< nl << "Filling through an inflow" << endl;

        const group inflowGroup(testDict.subDict("inflow"));
        const label left = mesh.boundaryMesh().findPatchID("left");
        const fvPatch& leftPatch = mesh.boundary()[left];
        const label firstCell = leftPatch.faceCells()[0];

        // An empty line, and the moments of the group on the patch
        forAll(m, mi)
        {
            m[mi].primitiveFieldRef() = Zero;
            m[mi].boundaryFieldRef()[left] ==
                inflowGroup.uniformMoment(orders[mi]);
            m[mi].correctBoundaryConditions();
        }

        q.updateQuadrature();

        autoPtr<velocityMomentAdvection> advection
        (
            velocityMomentAdvection::New(schemeDict, q, supports)
        );

        // The step from the fastest node that enters, and as many steps as
        // the slowest needs to cross the line the given number of times
        scalar UmaxIn = 0;
        scalar UminIn = GREAT;

        forAll(inflowGroup.velocities, nodei)
        {
            UmaxIn = max(UmaxIn, inflowGroup.velocities[nodei].x());
            UminIn = min(UminIn, inflowGroup.velocities[nodei].x());
        }

        const scalar dx = line.length/scalar(nCells);
        const scalar deltaT = Co*dx/UmaxIn;
        const label nInflowSteps =
            label(periods*scalar(nCells)*UmaxIn/(UminIn*Co) + 0.5);

        runTime.setDeltaT(deltaT);

        // What the group carries in: the mass of every node times the flux
        // of its velocity into the domain
        const scalar area = gSum(leftPatch.magSf());
        scalar massIn = 0;

        forAll(inflowGroup.weights, nodei)
        {
            massIn +=
                inflowGroup.weights[nodei]*inflowGroup.masses[nodei]
               *inflowGroup.velocities[nodei].x()*area;
        }

        const label m1 = indexOf(orders, labelList({1, 0, 0, 0}));

        // The first step: the cell next to the patch is empty, so what
        // leaves it is nothing and its divergence is what enters
        advection().update();

        const scalar firstError =
            mag
            (
                advection().divMoments()[m1][firstCell]*mesh.V()[firstCell]
              + massIn
            )/massIn;

        // The same from one flux per node set apart. On the inflow patch
        // the flux of a node is the one the patch sets, that of the
        // velocity of the node of the patch, whatever flux is given (one
        // out, here), and its face value is zero: what enters does not
        // depend on the flux given
        PtrList<surfaceScalarField> phis(nNodes);
        PtrList<volScalarField> xs(nNodes);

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

            phis[nodei].boundaryFieldRef()[left] =
                scalarField(0.1*leftPatch.magSf());

            xs.set
            (
                nodei,
                new volScalarField("x", q.nodes()[nodei].abscissae()[0])
            );
        }

        advection().prepareNodeFluxes();
        advection().setNodeFaceFluxes(phis);

        scalar massInNodes = 0;
        scalar largestValue = 0;
        scalar patchSetError = 0;

        forAll(phis, nodei)
        {
            massInNodes -=
                gSum
                (
                    advection().flux(nodei, xs[nodei])().boundaryField()[left]
                );

            largestValue =
                max
                (
                    largestValue,
                    gMax
                    (
                        mag
                        (
                            advection().faceValue(nodei, xs, phis[nodei])()
                           .boundaryField()[left]
                        )
                    )
                );

            // The inner side lets nothing out, the outer one carries the
            // velocity of the nodes of the patch
            const scalarField patchFlux
            (
                q.nodes()[nodei].velocityAbscissae().boundaryField()[left]
              & leftPatch.Sf()
            );

            patchSetError =
                max
                (
                    patchSetError,
                    max
                    (
                        gMax
                        (
                            mag(advection().phiOwn(nodei).boundaryField()[left])
                        ),
                        gMax
                        (
                            mag
                            (
                                advection().phiNei(nodei).boundaryField()[left]
                              - patchFlux
                            )
                        )
                    )/max(gMax(mag(patchFlux)), VSMALL)
                );
        }

        const scalar nodesError = mag(massInNodes - massIn)/massIn;

        Info<< "    mass entering " << massIn << ": error of the transport "
            << firstError << ", of the fluxes of the nodes " << nodesError
            << ", of the flux the patch sets " << patchSetError
            << ", largest face value on the patch " << largestValue << endl;

        check
        (
            firstError < 1e-12,
            "the flux through the inflow is the one the group carries in"
        );

        check
        (
            patchSetError == 0,
            "the flux of the nodes through the inflow is the one the patch "
            "sets, whatever the one given"
        );

        check
        (
            nodesError < 1e-12 && largestValue == 0,
            "the fluxes of the nodes set apart carry the same, and a "
            "change of the flux given does not change it"
        );

        // Fill the line
        bool realizable = true;

        for (label stepi = 0; stepi < nInflowSteps; stepi++)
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

            forAll(m[0], celli)
            {
                if (m[0][celli] < 0 || m[m1][celli] < 0)
                {
                    realizable = false;
                }
            }
        }

        // Every moment of every cell against the one of the patch, of the
        // scale of the moment, or for a velocity moment of the size moment
        // of the same order times the fastest speed
        scalar largest = 0;

        forAll(m, mi)
        {
            const scalar expected = inflowGroup.uniformMoment(orders[mi]);

            labelList sizeOrder(4, Zero);
            sizeOrder[0] = orders[mi][0];

            const scalar scale =
                max
                (
                    mag(expected),
                    UmaxIn*mag(inflowGroup.uniformMoment(sizeOrder))
                );

            largest =
                max
                (
                    largest,
                    gMax(mag(m[mi].primitiveField() - expected))/scale
                );
        }

        Info<< "    after " << nInflowSteps << " steps, largest difference "
            << "from the moments of the patch " << largest << endl;

        check(realizable, "the line fills with non-negative moments");

        check
        (
            largest < testDict.get<scalar>("inflowTolerance"),
            "the line fills with what enters through the inflow"
        );

        runTime.setTime(0.0, 0);
    }

    if (wanted("inflowNoReturn"))
    {
        Info<< nl << "Nothing leaves through an inflow" << endl;

        const label left = mesh.boundaryMesh().findPatchID("left");

        setGroups(groups, mesh, line, orders, m);

        forAll(m, mi)
        {
            m[mi].boundaryFieldRef()[left] == 0.0;
        }

        const scalar deltaT = stepFor(Co);

        scalarList drift;
        bool realizable;
        scalarList final;

        run(nSteps, deltaT, drift, realizable, final);

        scalar sizeDrift = 0;

        forAll(orders, mi)
        {
            const labelList& order = orders[mi];

            if (order[1] + order[2] + order[3] == 0)
            {
                sizeDrift = max(sizeDrift, drift[mi]);
            }
        }

        Info<< "    drift of the moments of the size " << sizeDrift << endl;

        check(realizable, "the population stays realizable against it");

        check
        (
            sizeDrift < 1e-12,
            "the population that reaches the inflow stays in the domain"
        );
    }

    // The scheme of the case against the first-order kinetic scheme on the
    // same mesh: the groups of \<name\>Groups translated over accuracyPeriods
    // periods (one by default) of the fastest node at the Courant number
    // \<name\>Co. The largest L1 error of a size moment against the exact
    // translation must be below \<name\>Ratio times the first order's, the
    // largest m1 at most \<name\>Peak (1 by default) times the initial one,
    // and every cell realizable
    auto accuracyCheck = [&](const word& name, const word& title)
    {
        Info<< nl << title << endl;

        const List<group> accuracyGroups
        (
            readGroups(testDict, name + "Groups")
        );

        const scalar CoA = testDict.get<scalar>(name + "Co");
        const scalar ratioA = testDict.get<scalar>(name + "Ratio");
        const scalar peakA = testDict.getOrDefault<scalar>(name + "Peak", 1);
        scalar peakCase = 0;

        dictionary firstOrderDict(schemeDict);
        firstOrderDict.set
        (
            "velocityMomentAdvection",
            word("firstOrderKinetic")
        );

        // The largest L1 error of a moment of the size after the run, and
        // whether every cell stayed realizable
        auto errorOf = [&](const dictionary& dict, bool& realizable, scalar& peak)
        {
            setGroups(accuracyGroups, mesh, line, orders, m);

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

            runTime.setDeltaT(1.0);

            const scalar deltaT = CoA/advection().CoNum();
            const label steps =
                label
                (
                    testDict.getOrDefault<scalar>("accuracyPeriods", 1)
                   *scalar(nCells)/CoA + 0.5
                );

            runTime.setDeltaT(deltaT);

            realizable = true;

            for (label stepi = 0; stepi < steps; stepi++)
            {
                runTime++;

                q.updateQuadrature();
                advection().update();

                const PtrList<volScalarField>& div = advection().divMoments();

                forAll(m, mi)
                {
                    m[mi].primitiveFieldRef() -=
                        deltaT*div[mi].primitiveField();

                    m[mi].correctBoundaryConditions();
                }

                q.updateQuadrature();

                forAll(q.nodes(), nodei)
                {
                    const volVelocityNode& node = q.nodes()[nodei];

                    forAll(mesh.C(), celli)
                    {
                        const scalar w = node.weight()[celli];

                        if
                        (
                            w < -1e-12*wMax
                         || (w > smallM0 && node.abscissae()[0][celli] <= 0)
                        )
                        {
                            realizable = false;
                        }
                    }
                }
            }

            scalar error = 0;

            // The profile of the first moment of the size after the run,
            // with the initial one, for a look at where a scheme errs
            if (testDict.getOrDefault<bool>("accuracyProfile", false))
            {
                // x, initial m1, m1, m0, \<u\>, \<m u\>: the mean velocity
                // of the bubbles is \<u\>/m0, of their mass \<m u\>/m1
                OFstream os
                (
                    "profile." + dict.get<word>("velocityMomentAdvection")
                );

                auto indexOf = [&](const labelList& order)
                {
                    forAll(orders, mi)
                    {
                        if (orders[mi] == order)
                        {
                            return mi;
                        }
                    }

                    return label(-1);
                };

                const label i1 = indexOf(labelList({1, 0, 0, 0}));
                const label i0 = indexOf(labelList({0, 0, 0, 0}));
                const label iu = indexOf(labelList({0, 1, 0, 0}));
                const label imu = indexOf(labelList({1, 1, 0, 0}));

                // then, per node, its weight, size and velocity along x
                q.updateQuadrature();

                forAll(mesh.C(), celli)
                {
                    os  << line.x(mesh, celli) << ' '
                        << initial[i1][celli] << ' '
                        << m[i1][celli] << ' '
                        << m[i0][celli] << ' '
                        << m[iu][celli] << ' '
                        << m[imu][celli];

                    forAll(q.nodes(), nodei)
                    {
                        const volVelocityNode& node = q.nodes()[nodei];

                        os  << ' ' << node.weight()[celli]
                            << ' ' << node.abscissae()[0][celli]
                            << ' ' << node.velocityAbscissae()[celli].x();
                    }

                    os  << nl;
                }
            }

            forAll(m, mi)
            {
                if (orders[mi][1] + orders[mi][2] + orders[mi][3] != 0)
                {
                    continue;
                }

                const scalar norm =
                    gSum(mag(initial[mi].primitiveField())*mesh.V());

                const scalar diff =
                    gSum
                    (
                        mag
                        (
                            m[mi].primitiveField()
                          - initial[mi].primitiveField()
                        )*mesh.V()
                    );

                error = max(error, diff/max(norm, VSMALL));

                // The overshoot of the largest value of the moment: a
                // scheme that piles a population up where it crosses
                // another shows it here
                if (orders[mi][0] == 1)
                {
                    const scalar peak0 = gMax(initial[mi].primitiveField());

                    peak = gMax(m[mi].primitiveField())/max(peak0, VSMALL);

                    Info<< "    largest first moment of the size " << peak
                        << " of the initial" << endl;
                }
            }

            runTime.setTime(0.0, 0);

            return error;
        };

        bool realizableCase = true;
        bool realizableFirst = true;
        scalar peakFirst = 0;

        const scalar errorCase = errorOf(schemeDict, realizableCase, peakCase);
        const scalar errorFirst =
            errorOf(firstOrderDict, realizableFirst, peakFirst);

        Info<< "    L1 error of the moments of the size after one period: "
            << schemeDict.get<word>("velocityMomentAdvection") << " "
            << errorCase << ", firstOrderKinetic " << errorFirst
            << ", ratio " << errorCase/max(errorFirst, VSMALL) << endl;

        check(realizableCase, "the scheme stays realizable");

        check
        (
            errorCase < ratioA*errorFirst,
            "the error is below the fraction of the first order's asked"
        );

        check
        (
            peakCase <= peakA*(1 + 1e-12),
            "nothing piles up beyond the peak allowed"
        );
    };

    if (wanted("accuracy"))
    {
        accuracyCheck
        (
            "accuracy",
            "Accuracy against the first-order kinetic scheme"
        );
    }

    if (wanted("crossing"))
    {
        accuracyCheck
        (
            "crossing",
            "Populations crossing, against the first-order kinetic scheme"
        );
    }

    if (wanted("returning"))
    {
        Info<< nl << "Return through an outflow patch that admits it"
            << endl;

        const label left = mesh.boundaryMesh().findPatchID("left");
        const label right = mesh.boundaryMesh().findPatchID("right");

        setGroups(groups, mesh, line, orders, m);
        q.updateQuadrature();

        autoPtr<velocityMomentAdvection> advection
        (
            velocityMomentAdvection::New(schemeDict, q, supports)
        );

        // The flux of the velocity of every node, pushed inwards on the two
        // patches by more than any flux out through them
        PtrList<surfaceScalarField> phis(nNodes);
        PtrList<volScalarField> ones(nNodes);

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

            ones.set(nodei, newUniform("one", 1));

            surfaceScalarField& phi = phis[nodei];

            const scalar push =
                2*max
                (
                    gMax(mag(phi.boundaryField()[left])),
                    gMax(mag(phi.boundaryField()[right]))
                )
              + 1e-6;

            phi.boundaryFieldRef()[left] =
                scalarField(phi.boundaryField()[left] - push);

            phi.boundaryFieldRef()[right] =
                scalarField(phi.boundaryField()[right] - push);
        }

        advection().prepareNodeFluxes();
        advection().setNodeFaceFluxes(phis);

        scalar rightFlux = 0;
        scalar rightNumber = 0;
        scalar rightMass = 0;
        scalar rightValue = 0;
        scalar leftFlux = 0;
        scalar leftNumber = 0;
        scalar leftMass = 0;
        scalar leftValue = 0;

        forAll(phis, nodei)
        {
            const volScalarField& one = ones[nodei];
            const volScalarField& x = q.nodes()[nodei].abscissae()[0];

            const surfaceScalarField number(advection().flux(nodei, one));
            const surfaceScalarField mass(advection().flux(nodei, x));
            const surfaceScalarField value
            (
                advection().faceValue(nodei, ones, phis[nodei])
            );

            const scalarField w
            (
                q.nodes()[nodei].weight().boundaryField()[right]
               .patchInternalField()
            );

            const scalarField xp
            (
                x.boundaryField()[right].patchInternalField()
            );

            const scalarField& given = phis[nodei].boundaryField()[right];

            const scalar phiScale = gMax(mag(given));
            const scalar scale = phiScale*max(gMax(w), SMALL);

            rightFlux =
                max
                (
                    rightFlux,
                    max
                    (
                        gMax
                        (
                            mag
                            (
                                advection().phiOwn(nodei).boundaryField()[right]
                              - given
                            )
                        ),
                        gMax
                        (
                            mag
                            (
                                advection().phiNei(nodei).boundaryField()[right]
                              - given
                            )
                        )
                    )/phiScale
                );

            rightNumber =
                max
                (
                    rightNumber,
                    gMax(mag(number.boundaryField()[right] - w*given))/scale
                );

            rightMass =
                max
                (
                    rightMass,
                    gMax(mag(mass.boundaryField()[right] - w*xp*given))
                   /(scale*max(gMax(xp), SMALL))
                );

            rightValue =
                max
                (
                    rightValue,
                    gMax(mag(value.boundaryField()[right] - w))
                   /max(gMax(w), SMALL)
                );

            leftFlux =
                max
                (
                    leftFlux,
                    max
                    (
                        gMax
                        (
                            mag(advection().phiOwn(nodei).boundaryField()[left])
                        ),
                        gMax
                        (
                            mag(advection().phiNei(nodei).boundaryField()[left])
                        )
                    )/phiScale
                );

            leftNumber =
                max
                (
                    leftNumber,
                    gMax(mag(number.boundaryField()[left]))/scale
                );

            leftMass =
                max
                (
                    leftMass,
                    gMax(mag(mass.boundaryField()[left]))
                   /(scale*max(gMax(xp), SMALL))
                );

            leftValue =
                max
                (
                    leftValue,
                    gMax(mag(value.boundaryField()[left]))
                   /max(gMax(w), SMALL)
                );
        }

        Info<< "    on the patch that admits the return: flux "
            << rightFlux << ", number " << rightNumber << ", mass "
            << rightMass << ", face value " << rightValue << nl
            << "    on the one that does not: flux " << leftFlux
            << ", number " << leftNumber << ", mass " << leftMass
            << ", face value " << leftValue << endl;

        check(rightFlux == 0, "the flux enters as given");

        check
        (
            rightNumber == 0 && rightMass < 1e-12,
            "what enters is the node of the cell next to the patch"
        );

        check(rightValue == 0, "the face value is that of that node");

        check
        (
            leftFlux == 0 && leftNumber == 0 && leftMass == 0,
            "nothing enters where the patch admits none"
        );

        check
        (
            leftValue == 0,
            "the face value is none where a flux in moves nothing"
        );
    }

    if (wanted("fluxLimit"))
    {
        Info<< nl << "The fluxes of the nodes bounded by what the cells hold"
            << endl;

        // A step at a Courant number of 1.5 on the fastest node: a cell
        // would lose half again what it holds of that node, while the
        // slowest node, at half its speed, leaves within the bound. The
        // bubbles have a volume that fills the fullest cell to 0.8
        setGroups(groups, mesh, line, orders, m);
        const scalar deltaT = stepFor(1.5);

        autoPtr<velocityMomentAdvection> advection
        (
            velocityMomentAdvection::New(schemeDict, q, supports)
        );

        runTime.setDeltaT(deltaT);
        runTime++;
        q.updateQuadrature();

        const label m0i = indexOf(orders, labelList({0, 0, 0, 0}));
        const scalar bubbleVolume = 0.8/gMax(m[m0i].primitiveField());

        PtrList<volScalarField> nodeVolumes(nNodes);
        List<scalarField> held(nNodes);

        volScalarField alphaOld
        (
            IOobject("alphaOld", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(dimless, 0)
        );

        forAll(held, nodei)
        {
            nodeVolumes.set
            (
                nodei,
                new volScalarField
                (
                    IOobject("V", runTime.timeName(), mesh),
                    mesh,
                    dimensionedScalar(dimVolume, bubbleVolume)
                )
            );

            held[nodei] =
                q.nodes()[nodei].weight().primitiveField()*mesh.V();

            alphaOld.primitiveFieldRef() +=
                q.nodes()[nodei].weight().primitiveField()*bubbleVolume;
        }

        scalarList initial(m.size(), Zero);

        forAll(m, mi)
        {
            initial[mi] = gSum(m[mi].primitiveField()*mesh.V());
        }

        // One flux per node on every face, that of its velocity, as a
        // solver sets them, transported once before they are bounded: the
        // cells a node leaves faster than the bound of the zeta scheme then
        // take their own nodes on their faces, and the face nodes are those
        // the transport carries the moments with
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

        advection().prepareNodeFluxes();
        advection().setNodeFaceFluxes(phis);
        advection().updateWithNodeFluxes();

        const volScalarField one
        (
            IOobject("one", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(dimless, 1)
        );

        // The fluxes as set, before any limiting
        PtrList<surfaceScalarField> volumeFluxesBefore(nNodes);

        forAll(held, nodei)
        {
            volumeFluxesBefore.set
            (
                nodei,
                new surfaceScalarField
                (
                    advection().flux(nodei, nodeVolumes[nodei])
                )
            );
        }

        advection().limitNodeFluxes(nodeVolumes, alphaOld);
        advection().updateWithNodeFluxes();

        const label nLimited =
            returnReduce(advection().fluxesLimited(), sumOp<label>());

        // What every cell loses of every node over the step against what
        // it holds, the volume fraction it ends with, and the volume flux
        // the limiter removes against relinquishedFlux
        scalar overHeld = 0;
        scalar overSpace = 0;
        label nAtHeld = 0;
        label nBelow = 0;
        scalarField inVolume(mesh.nCells(), Zero);
        scalarField outVolume(mesh.nCells(), Zero);

        surfaceScalarField relinquishedExpected
        (
            IOobject("relinquishedExpected", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(dimVolume/dimTime, Zero)
        );

        forAll(held, nodei)
        {
            const surfaceScalarField flux(advection().flux(nodei, one));
            const surfaceScalarField volumeFlux
            (
                advection().flux(nodei, nodeVolumes[nodei])
            );

            relinquishedExpected += volumeFluxesBefore[nodei] - volumeFlux;

            scalarField out(mesh.nCells(), Zero);

            forAll(mesh.owner(), facei)
            {
                const label o = mesh.owner()[facei];
                const label n = mesh.neighbour()[facei];

                out[o] += max(flux[facei], scalar(0));
                out[n] += max(-flux[facei], scalar(0));
                outVolume[o] += max(volumeFlux[facei], scalar(0));
                outVolume[n] += max(-volumeFlux[facei], scalar(0));
                inVolume[n] += max(volumeFlux[facei], scalar(0));
                inVolume[o] += max(-volumeFlux[facei], scalar(0));
            }

            forAll(out, celli)
            {
                if (held[nodei][celli] <= 0)
                {
                    continue;
                }

                const scalar share = out[celli]*deltaT/held[nodei][celli];

                overHeld = max(overHeld, share - 1);

                if (mag(share - (1 - 1e-6)) < 1e-10)
                {
                    nAtHeld++;
                }
                else if (share < 1 - 1e-6)
                {
                    nBelow++;
                }
            }
        }

        forAll(inVolume, celli)
        {
            const scalar after =
                alphaOld[celli]
              + (inVolume[celli] - outVolume[celli])*deltaT/mesh.V()[celli];

            overSpace = max(overSpace, after - 1);
        }

        const scalar relinquishedError =
            gMax(mag(relinquishedExpected - advection().relinquishedFlux())())
           /max(gMax(mag(relinquishedExpected)()), SMALL);

        // The moments after the step: none of the size negative, and the
        // integral of every one kept, the limited fluxes being the same on
        // the two sides of every face
        const PtrList<volScalarField>& div = advection().divMoments();

        forAll(m, mi)
        {
            m[mi].primitiveFieldRef() -= deltaT*div[mi].primitiveField();
            m[mi].correctBoundaryConditions();
        }

        scalar negative = 0;
        scalar drift = 0;

        forAll(m, mi)
        {
            const scalar now = gSum(m[mi].primitiveField()*mesh.V());

            labelList sizeOrder(4, Zero);
            sizeOrder[0] = orders[mi][0];

            const scalar scale =
                max
                (
                    mag(initial[mi]),
                    Umax*mag(initial[indexOf(orders, sizeOrder)])
                );

            drift = max(drift, mag(now - initial[mi])/max(scale, SMALL));

            if (orders[mi][1] + orders[mi][2] + orders[mi][3] == 0)
            {
                negative =
                    max
                    (
                        negative,
                        -gMin(m[mi].primitiveField())/max(gMax(m[mi]), SMALL)
                    );

            }
        }

        Info<< "    " << nLimited << " cells limited, " << nAtHeld
            << " nodes of cells leaving all but a millionth of what they "
            << "hold and " << nBelow << " less, " << overHeld
            << " over it at the most, the gas of a cell " << overSpace
            << " over its space at the most; the volume given up differs "
            << "from the scheme's by " << relinquishedError
            << "; after the step the moments of the size are " << negative
            << " below zero at the worst, and the integrals drift by "
            << drift << endl;

        check(nLimited > 0, "cells are limited");
        check
        (
            nAtHeld > 0,
            "a node that would leave more than its cell holds leaves all but "
            "a millionth of it"
        );
        check(nBelow > 0, "the slowest node is not limited");
        check(overHeld < 1e-10, "no cell loses more of a node than it holds");
        // Not a bound of the limiter: the cells of this case hold at most
        // 0.8 of gas, so that none fills beyond its space in the step
        check
        (
            overSpace < 1e-10,
            "the cells of the case, at most 0.8 of gas, take no more gas than "
            "their space"
        );
        check
        (
            relinquishedError < 1e-10,
            "the volume given up is the difference of the volume fluxes "
            "before and after"
        );
        check(negative < 1e-10, "no moment of the size goes negative");
        check(drift < 1e-10, "the integrals of the moments are kept");
    }

    Info<< nl;

    if (nFailed)
    {
        Info<< nFailed << " of " << nTested << " checks FAILED" << nl << endl;
        return 1;
    }

    Info<< "All " << nTested << " checks passed" << nl << endl;

    return 0;
}


// ************************************************************************* //
