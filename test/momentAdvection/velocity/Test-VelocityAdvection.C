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
    Test-VelocityAdvection

Description
    Checks the velocity moment advection schemes and their boundary
    conditions on a one-dimensional mesh, with populations whose transport
    has properties that hold exactly.

    The scheme is driven as the PDF transport model drives it: the
    quadrature is inverted, the scheme updated, and the moments moved by
    the divergence it returns with the explicit Euler step and no source,
    so that the scheme and its boundary conditions alone are checked.

    The population is a sum of beams the case describes, each a Gaussian
    in velocity with a mean, a temperature in each direction (zero makes
    the beam monokinetic) and a volume fraction that is a cosine bump
    along x, so that every moment is known in closed form at the start and
    after any translation. The time step is set from the Courant number Co
    of the case on the fastest velocity node, and must be within the limit
    the scheme reports, which is always checked. Drifts of an integral are
    relative to its initial value; differences of a moment are relative to
    the larger of its largest magnitude and alpha Umax^n, with n its order,
    alpha the largest volume fraction and Umax the largest value of
    |U| + sqrt(3 Theta) over the beams.

    The checks are selected by the case, in system/advectionTestDict:

    - conservation: on a periodic mesh, the volume fraction, the momentum
      and the kinetic energy of the population drift by less than
      conservationTolerance (1e-12, round-off, by default) at every step.
    - mass: with walls or outflows, the volume fraction drifts by less
      than 1e-12.
    - realizability: at every step, every cell keeps a volume fraction
      above -1e-12 of its largest value and, where it holds more than 1e-8
      of it, variances above -1e-10 Umax^2 in every direction.
    - shift: at a Courant number of one, monokinetic beams of equal speed
      move by exactly one cell per step, so that after a period every
      moment equals its initial value to 1e-12; beams at opposite
      velocities pass through one another exactly.
    - mirror: the beams advected to the right and their mirror images
      advected to the left are mirror images of one another at the end, to
      mirrorTolerance (1e-12 by default), the moments odd in u with their
      sign changed.
    - energy: with walls, the kinetic energy never grows by more than
      energyTolerance (1e-12 by default); with energyConserved, as for a
      restitution coefficient of one, it drifts by less than 1e-12.
    - bulkVelocity: with walls, the mean velocity of the population along
      the walls changes by less than 1e-12 Umax.
    - heating: with walls hotter than the population, its temperature
      rises over the run.
    - emptied: with an outflow, a beam that has had the time to leave
      leaves less than emptiedTolerance (1e-12 by default) of its volume
      fraction, the upwind tail the scheme leaves behind, and no cell
      holds a volume fraction below -1e-12 of the initial peak.
    - sizeRatio: a size-velocity quadrature, the size its first
      coordinate, whose beams carry particles of one size d (size) towards
      walls, outflows, symmetry planes or the walls of a wedge, with empty
      cells next to them, advected for steps steps. Its moments M_{k,l},
      k the order in the size and l the orders in the velocity, are
      d^k M_{0,l} in every cell and in the flux through every face of
      those patches, to sizeRatioTolerance (1e-12 by default) of d^k times
      the scale of M_{0,l}, times Umax |Sf| for a flux. The particles are
      to reach the cells next to the patches and cross their faces. On
      the patches that carry the nodes of the cells, and on the wedges,
      both sides of the faces carry the size of the cell, and on a wedge
      its weight, to the same tolerance of d and of the largest weight.
      The step stays within the Courant limit the scheme reports at every
      step. Run twice: with the boundary values of the moments corrected
      before each inversion, and after it. In the second run the nodes on
      the boundary differ from those of the cells next to it, as the
      quadrature of a patch, the inversion of its own moments, may differ
      from the cell's (a size on another node): the patches carry the
      nodes of the cells alone, and the second run gives the moments of
      every cell and the fluxes through the walls of the first at every
      step, to the same tolerance.
    - faceWeightScheme, with sizeRatio or inletSize: the weights the
      update puts on the two sides of the internal faces are the
      interpolation by that scheme (Minmod for the Vikas scheme) of the
      weights of the cells, to sizeRatioTolerance of the largest weight.
      The boundary value the slope of a cell reads is the node of the
      patch where the nodes of the patch enter (calculated, inflow), and
      that of the cell on the other patches and on wedges.
    - deltaTFactor, with sizeRatio: before every update, the first
      included, the realizable factor of the step of the scheme
      (realizableDeltaTFactor) is the one rebuilt on the faces the update
      then builds, to sizeRatioTolerance. For VikasQuasiSecondOrder, the
      sum over the faces of a cell of the weight of a node on its side
      times the flux leaving, against the weight of the cell, over the
      nodes heavier than minWeight. For firstOrderKinetic, whose faces
      carry the weight of their cell, the sum of the fluxes leaving
      against the volume of the cell, over the nodes a cell holds. Any
      other scheme stops the test.
    - factorLimit, with sizeRatio and firstOrderKinetic alone: the
      realizable factor f of the step is the limit of the scheme. From
      the state after steps steps, one step of f times the step, the
      faces of its update rebuilt node by node: the content w V of a node
      in a cell, less the weight dt out it carries out through the faces
      it leaves by, is at least -1e-14 of the largest content for every
      node and cell, M_0 at least -1e-14 of its largest value, and the
      balances w V - dt out + dt in of the nodes give M_0 of every cell to
      1e-14 of that value. The node and cell of the smallest w V/(dt out)
      on those faces lose their whole content, to 1e-14 of it: the factor
      rebuilt from the faces is f, and the factor asked at the step taken
      is one, to 1e-14. From the same state, one step of 1.05 f times the
      step makes that node lose 5 % more than the cell holds of it, to
      1e-14 of the content, what enters left out. The step is taken on
      the nodes f is measured on, and the state, the time and the step
      are restored afterwards.
    - inletSize: the same quadrature on a domain empty at the start, with
      fixed-value moments on the patch named by inlet, under the
      calculated or the inflow quadrature condition, of a population of
      one size d (alpha, U, Theta of inlet, every node entering). At every
      step M_{k,l} = d^k M_{0,l} in every cell, and in the flux through
      every face of the inlet, to sizeRatioTolerance of d^k times the
      scale of M_{0,l} (times Umax |Sf| for a flux), and the integral of
      M_{1,0} is d times that of M_{0,0}, to the same tolerance, at every
      step where particles have entered, which they are to do: the
      particles carry the size of the inlet.

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "supportType.H"
#include "quadratureApproximations.H"
#include "velocityMomentAdvection.H"
#include "wedgeFvPatch.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * The beams * * * * * * * * * * * * * * * //

//- A beam: a Gaussian in velocity, spread along x as a smooth bump
struct beam
{
    scalar centre;
    scalar width;
    scalar alpha;
    vector U;
    vector Theta;

    beam()
    :
        centre(0), width(0), alpha(0), U(Zero), Theta(Zero)
    {}

    beam(const dictionary& dict)
    :
        centre(dict.get<scalar>("centre")),
        width(dict.get<scalar>("width")),
        alpha(dict.get<scalar>("alpha")),
        U(dict.get<vector>("U")),
        Theta(dict.get<vector>("Theta"))
    {}

    //- The volume fraction at x on the unit periodic interval: a cosine
    //  bump of the given width about the centre, zero outside it
    scalar fraction(const scalar x) const
    {
        scalar d = x - centre;
        d -= std::round(d);

        if (mag(d) >= 0.5*width)
        {
            return 0;
        }

        return alpha*sqr(Foam::cos(constant::mathematical::pi*d/width));
    }

    //- The raw moment of order n of a Gaussian of mean m and variance s
    static scalar gaussianMoment(const label n, const scalar m, const scalar s)
    {
        switch (n)
        {
            case 0: return 1;
            case 1: return m;
            case 2: return sqr(m) + s;
            case 3: return pow3(m) + 3*m*s;
            case 4: return pow4(m) + 6*sqr(m)*s + 3*sqr(s);
        }

        FatalErrorInFunction
            << "No Gaussian moment of order " << n << exit(FatalError);

        return 0;
    }

    //- The moment of the beam at x, of the given orders in u, v and w
    scalar moment(const scalar x, const labelList& order) const
    {
        scalar m = fraction(x);

        forAll(order, cmpt)
        {
            m *= gaussianMoment(order[cmpt], U[cmpt], Theta[cmpt]);
        }

        return m;
    }

    //- The mirror image of the beam about the middle of the interval
    beam mirrored() const
    {
        beam b(*this);
        b.centre = 1.0 - centre;
        b.U.x() = -U.x();
        return b;
    }
};


// * * * * * * * * * * * * * * * * The driver * * * * * * * * * * * * * * * //

//- The cells sorted along x, the spacing and the length of the line
struct meshLine
{
    labelList sorted;
    scalar x0;
    scalar dx;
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

        dx = C[sorted[1]].x() - C[sorted[0]].x();
        length = scalar(n)*dx;
        x0 = C[sorted[0]].x() - 0.5*dx;
    }

    //- The position of a cell on the unit interval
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


//- Set every moment of every cell from the beams
void setBeams
(
    const List<beam>& beams,
    const fvMesh& mesh,
    const meshLine& mesh1D,
    const labelListList& orders,
    volVelocityMomentFieldSet& moments
)
{
    forAll(mesh.C(), celli)
    {
        const scalar x = mesh1D.x(mesh, celli);

        forAll(moments, mi)
        {
            scalar m = 0;

            forAll(beams, bi)
            {
                m += beams[bi].moment(x, orders[mi]);
            }

            moments[mi][celli] = m;
        }
    }

    forAll(moments, mi)
    {
        moments[mi].correctBoundaryConditions();
    }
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


//- The largest departure of the weights the last update put on the two
//  sides of the internal faces from the interpolation by scheme of the
//  weights of the cells, relative to the largest weight. The boundary
//  value the interpolation reads is the node of the patch where the nodes
//  of the patch enter (calculated and inflow conditions), and that of the
//  cell elsewhere and on a wedge, towards which the slope is nil.
scalar faceWeightWorst
(
    const fvMesh& mesh,
    const velocityQuadratureApproximation& quadrature,
    const velocityMomentAdvection& advection,
    const word& scheme
)
{
    const surfaceScalarField own
    (
        IOobject("faceWeights:own", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar("own", dimless, 1.0)
    );

    const surfaceScalarField nei
    (
        IOobject("faceWeights:nei", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar("nei", dimless, -1.0)
    );

    IStringStream ownLimiter(scheme);
    IStringStream neiLimiter(scheme);

    tmp<surfaceInterpolationScheme<scalar>> ownScheme
    (
        fvc::scheme<scalar>(own, ownLimiter)
    );

    tmp<surfaceInterpolationScheme<scalar>> neiScheme
    (
        fvc::scheme<scalar>(nei, neiLimiter)
    );

    scalar worst = 0;

    forAll(quadrature.nodes(), nodei)
    {
        const volScalarField& weight = quadrature.nodes()[nodei].weight();

        volScalarField w
        (
            IOobject("faceWeights:w", mesh.time().timeName(), mesh),
            weight
        );

        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& patch = mesh.boundary()[patchi];
            const word type(advection.boundaries()[patchi].type());

            if
            (
                !patch.coupled()
             && (
                    isA<wedgeFvPatch>(patch)
                 || (type != "calculated" && type != "inflow")
                )
            )
            {
                w.boundaryFieldRef()[patchi] ==
                    w.boundaryField()[patchi].patchInternalField();
            }
        }

        const scalar wMax = max(gMax(weight.primitiveField()), SMALL);

        worst =
            max
            (
                worst,
                max
                (
                    gMax
                    (
                        mag
                        (
                            advection.nodesOwn()[nodei].weight()
                           .primitiveField()
                          - ownScheme().interpolate(w)().primitiveField()
                        )
                    ),
                    gMax
                    (
                        mag
                        (
                            advection.nodesNei()[nodei].weight()
                           .primitiveField()
                          - neiScheme().interpolate(w)().primitiveField()
                        )
                    )
                )/wMax
            );
    }

    return worst;
}


//- The sizeRatio checks of a size-velocity quadrature, whose moments
//  M_{k,l} have the order k in the size and the orders l in the velocity.
//  Returns the exit status of the test.
int sizeRatio
(
    const dictionary& testDict,
    const List<beam>& beams,
    const fvMesh& mesh,
    Time& runTime,
    velocityQuadratureApproximation& quadrature
)
{
    volVelocityMomentFieldSet& moments = quadrature.moments();
    const labelListList& orders = quadrature.momentOrders();
    const meshLine mesh1D(mesh);

    const scalar d = testDict.get<scalar>("size");
    const scalar Co = testDict.get<scalar>("Co");
    const label nSteps = testDict.get<label>("steps");
    const scalar tolerance =
        testDict.getOrDefault<scalar>("sizeRatioTolerance", 1.0e-12);

    const List<supportType> supports
    (
        {supportType::RPlus, supportType::R, supportType::R}
    );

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

    // Each moment, its order in the size, its order in the velocity and
    // the moment of size order zero of the same velocity orders
    labelList sizeOrder(moments.size());
    labelList velocityOrder(moments.size());
    labelList base(moments.size());

    forAll(orders, mi)
    {
        labelList order(orders[mi]);
        sizeOrder[mi] = order[0];
        order[0] = 0;
        base[mi] = indexOf(orders, order);
        velocityOrder[mi] = sum(order);
    }

    const label m000 = indexOf(orders, {0, 0, 0});
    const label m010 = indexOf(orders, {0, 1, 0});

    // The beams, all of the size d, with the boundary values of the
    // moments those of the cells next to them
    auto setSize = [&]()
    {
        forAll(mesh.C(), celli)
        {
            const scalar x = mesh1D.x(mesh, celli);

            forAll(moments, mi)
            {
                labelList order(orders[mi].size() - 1);

                forAll(order, cmpt)
                {
                    order[cmpt] = orders[mi][cmpt + 1];
                }

                scalar m = 0;

                forAll(beams, bi)
                {
                    m += beams[bi].moment(x, order);
                }

                moments[mi][celli] = Foam::pow(d, scalar(sizeOrder[mi]))*m;
            }
        }

        forAll(moments, mi)
        {
            moments[mi].correctBoundaryConditions();
        }
    };

    setSize();

    scalar Umax = 0;

    forAll(beams, bi)
    {
        Umax =
            max
            (
                Umax,
                mag(beams[bi].U) + Foam::sqrt(3.0*cmptMax(beams[bi].Theta))
            );
    }

    // A moment is measured against d^k times the larger of the largest
    // magnitude of its size-zero moment and alpha Umax^n
    const scalar alphaMax = gMax(moments[m000].primitiveField());
    scalarList scale(moments.size(), Zero);

    forAll(moments, mi)
    {
        scale[mi] =
            Foam::pow(d, scalar(sizeOrder[mi]))
           *max
            (
                gMax(mag(moments[base[mi]].primitiveField())),
                alphaMax*Foam::pow(Umax, scalar(velocityOrder[mi]))
            );
    }

    // The walls, and the cells next to them, empty at the start, and the
    // wedges
    labelList wallPatches;
    labelList wedgePatches;

    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& patch = mesh.boundary()[patchi];

        if (isA<wedgeFvPatch>(patch))
        {
            wedgePatches.append(patchi);
        }
        else if (!patch.coupled() && patch.size())
        {
            wallPatches.append(patchi);
        }
    }

    const bool checkFactor =
        testDict.get<wordList>("checks").found("deltaTFactor");

    const bool checkLimit =
        testDict.get<wordList>("checks").found("factorLimit");

    // The reconstruction of the weights on the faces, where the case names
    // it
    const word faceWeightScheme
    (
        testDict.getOrDefault<word>("faceWeightScheme", word::null)
    );

    // The moments of every cell and the fluxes through the walls, over
    // |Sf|, at every step of the first run, which the second is to give
    List<PtrList<scalarField>> cellRecord(nSteps);
    List<PtrList<scalarField>> fluxRecord(nSteps);

    const dictionary& advectionDict = quadrature.subDict("momentAdvection");

    const word schemeName(advectionDict.get<word>("velocityMomentAdvection"));

    const bool reconstructedWeights = schemeName == "Vikas";

    // The factor is rebuilt for these two schemes alone, and its limit
    // checked for the first-order one
    if
    (
        checkFactor
     && !reconstructedWeights
     && schemeName != "firstOrderKinetic"
    )
    {
        FatalErrorInFunction
            << "deltaTFactor rebuilds the realizable factor of the step of "
            << "firstOrderKinetic and Vikas, not of " << schemeName << nl
            << exit(FatalError);
    }

    if (checkLimit && schemeName != "firstOrderKinetic")
    {
        FatalErrorInFunction
            << "factorLimit checks the realizable factor of the step of "
            << "firstOrderKinetic, not of " << schemeName << nl
            << exit(FatalError);
    }

    const scalar minWeight =
        reconstructedWeights
      ? advectionDict.getOrDefault<scalar>("minWeight", 1.0e-6)
      : 0;

    // The factor of the step at which a cell loses the weight of a node it
    // holds, on the face nodes the last update built, over the cells whose
    // node is heavier than minWeight. Where the faces carry the weight of
    // their cell the weight cancels, and is left out
    auto faceFactor = [&](const velocityMomentAdvection& advection)
    {
        const labelUList& own = mesh.owner();
        const labelUList& nei = mesh.neighbour();
        const scalar dt = mesh.time().deltaTValue();

        scalarField factor(mesh.nCells(), GREAT);

        forAll(quadrature.nodes(), nodei)
        {
            const scalarField& w = quadrature.nodes()[nodei].weight();
            const surfaceScalarField& wOwn =
                advection.nodesOwn()[nodei].weight();
            const surfaceScalarField& wNei =
                advection.nodesNei()[nodei].weight();
            const surfaceScalarField phiOwn
            (
                advection.nodesOwn()[nodei].velocityAbscissae() & mesh.Sf()
            );
            const surfaceScalarField phiNei
            (
                advection.nodesNei()[nodei].velocityAbscissae() & mesh.Sf()
            );

            scalarField out(mesh.nCells(), Zero);

            forAll(own, facei)
            {
                out[own[facei]] +=
                    (reconstructedWeights ? wOwn[facei] : 1)
                   *max(phiOwn[facei], scalar(0));
                out[nei[facei]] -=
                    (reconstructedWeights ? wNei[facei] : 1)
                   *min(phiNei[facei], scalar(0));
            }

            forAll(mesh.boundary(), patchi)
            {
                const labelUList& faceCells =
                    mesh.boundary()[patchi].faceCells();
                const scalarField& phip = phiOwn.boundaryField()[patchi];
                const scalarField& wp = wOwn.boundaryField()[patchi];

                forAll(phip, facei)
                {
                    out[faceCells[facei]] +=
                        (reconstructedWeights ? wp[facei] : 1)
                       *max(phip[facei], scalar(0));
                }
            }

            forAll(factor, celli)
            {
                if (w[celli] > minWeight)
                {
                    factor[celli] =
                        min
                        (
                            factor[celli],
                            (reconstructedWeights ? w[celli] : 1)
                           *mesh.V()[celli]/(max(out[celli], SMALL)*dt)
                        );
                }
            }
        }

        return gMin(factor);
    };

    auto wallCellsFilled = [&]()
    {
        scalar filled = 0;

        for (const label patchi : wallPatches)
        {
            for (const label celli : mesh.boundary()[patchi].faceCells())
            {
                filled = max(filled, moments[m000][celli]);
            }
        }

        return filled;
    };

    check
    (
        wallCellsFilled() == 0,
        "the cells next to the walls are empty at the start"
    );

    quadrature.updateQuadrature();

    scalar deltaT = 1;

    {
        autoPtr<velocityMomentAdvection> advection
        (
            velocityMomentAdvection::New
            (
                quadrature.subDict("momentAdvection"),
                quadrature,
                supports
            )
        );

        runTime.setDeltaT(1.0);
        deltaT = Co/advection().CoNum();
        runTime.setDeltaT(deltaT);

        const scalar limit = advection().realizableCo();

        check
        (
            limit >= 1.0 - SMALL,
            "the step of the case is within the scheme's Courant limit ("
          + Foam::name(limit) + " times the step)"
        );
    }

    // The particles advected from the beams for the steps of the case.
    // With lagging, the boundary values of the moments are corrected after
    // the inversion of the step rather than before it, so that the nodes
    // the inversion gives the boundary are not those of the cells next to
    // it: a wall is to carry the nodes of the cells alone.
    auto advect = [&](const bool lagging, const word& runName)
    {
        setSize();

        autoPtr<velocityMomentAdvection> advection
        (
            velocityMomentAdvection::New
            (
                quadrature.subDict("momentAdvection"),
                quadrature,
                supports
            )
        );

        runTime.setDeltaT(deltaT);

        Info<< nl << runName << ": particles of size " << d << ", "
            << nSteps << " steps of " << deltaT << endl;

        scalar cellWorst = 0;
        scalar wallWorst = 0;
        label cellWorstStep = -1;
        label wallWorstStep = -1;
        label reachedStep = -1;
        scalar wallFlux = 0;
        scalar faceWorst = 0;
        scalar factorWorst = 0;
        scalar factorLater = 0;
        scalar factorLowest = GREAT;
        scalar weightWorst = 0;
        scalar limit = GREAT;
        scalar runCellWorst = 0;
        scalar runFluxWorst = 0;

        for (label stepi = 1; stepi <= nSteps; stepi++)
        {
            runTime++;

            quadrature.updateQuadrature();

            if (lagging)
            {
                forAll(moments, mi)
                {
                    moments[mi].correctBoundaryConditions();
                }
            }

            limit = min(limit, advection().realizableCo());

            const scalar factor =
                checkFactor ? advection().realizableDeltaTFactor() : 0;

            advection().update();

            if (checkFactor)
            {
                const scalar onFaces = faceFactor(advection());
                factorLowest = min(factorLowest, onFaces);

                const scalar e = mag(factor - onFaces)/max(factor, onFaces);

                factorWorst = max(factorWorst, e);

                if (stepi > 1)
                {
                    factorLater = max(factorLater, e);
                }
            }

            // The face nodes of the patches that carry the cells' nodes:
            // the scalars of the cells on both sides, and on a wedge their
            // weights, relative to d and to the largest weight
            forAll(quadrature.nodes(), nodei)
            {
                const volVelocityNode& node = quadrature.nodes()[nodei];
                const surfaceVelocityNode& nodeOwn =
                    advection().nodesOwn()[nodei];
                const surfaceVelocityNode& nodeNei =
                    advection().nodesNei()[nodei];
                const scalar wMax = max(gMax(node.weight()), SMALL);

                forAll(mesh.boundary(), patchi)
                {
                    const bool wedge = wedgePatches.found(patchi);

                    if (!wedge && !advection().boundaries()[patchi].cellSide())
                    {
                        continue;
                    }

                    const scalarField a
                    (
                        node.abscissae()[0].boundaryField()[patchi]
                       .patchInternalField()
                    );

                    faceWorst =
                        max
                        (
                            faceWorst,
                            max
                            (
                                gMax
                                (
                                    mag
                                    (
                                        nodeOwn.abscissae()[0]
                                       .boundaryField()[patchi] - a
                                    )
                                ),
                                gMax
                                (
                                    mag
                                    (
                                        nodeNei.abscissae()[0]
                                       .boundaryField()[patchi] - a
                                    )
                                )
                            )/d
                        );

                    if (wedge)
                    {
                        const scalarField w
                        (
                            node.weight().boundaryField()[patchi]
                           .patchInternalField()
                        );

                        faceWorst =
                            max
                            (
                                faceWorst,
                                max
                                (
                                    gMax
                                    (
                                        mag
                                        (
                                            nodeOwn.weight()
                                           .boundaryField()[patchi] - w
                                        )
                                    ),
                                    gMax
                                    (
                                        mag
                                        (
                                            nodeNei.weight()
                                           .boundaryField()[patchi] - w
                                        )
                                    )
                                )/wMax
                            );
                    }
                }
            }

            if (!faceWeightScheme.empty())
            {
                weightWorst =
                    max
                    (
                        weightWorst,
                        faceWeightWorst
                        (
                            mesh,
                            quadrature,
                            advection(),
                            faceWeightScheme
                        )
                    );
            }

            const PtrList<volScalarField>& div = advection().divMoments();
            const PtrList<surfaceScalarField>& flux =
                advection().momentFluxes();

            // The fluxes through the walls against those of the first run
            if (!lagging)
            {
                fluxRecord[stepi - 1].setSize(moments.size());
            }

            forAll(moments, mi)
            {
                scalarField f;

                for (const label patchi : wallPatches)
                {
                    f.append
                    (
                        scalarField
                        (
                            flux[mi].boundaryField()[patchi]
                           /mesh.magSf().boundaryField()[patchi]
                        )
                    );
                }

                if (!lagging)
                {
                    fluxRecord[stepi - 1].set(mi, new scalarField(f));
                }
                else
                {
                    runFluxWorst =
                        max
                        (
                            runFluxWorst,
                            gMax(mag(f - fluxRecord[stepi - 1][mi]))
                           /(scale[mi]*Umax)
                        );
                }
            }

            for (const label patchi : wallPatches)
            {
                const scalarField& magSf = mesh.magSf().boundaryField()[patchi];

                wallFlux =
                    max
                    (
                        wallFlux,
                        gMax(mag(flux[m010].boundaryField()[patchi])/magSf)
                       /(alphaMax*sqr(Umax))
                    );

                forAll(moments, mi)
                {
                    if (sizeOrder[mi] == 0)
                    {
                        continue;
                    }

                    const scalar e =
                        gMax
                        (
                            mag
                            (
                                flux[mi].boundaryField()[patchi]
                              - Foam::pow(d, scalar(sizeOrder[mi]))
                               *flux[base[mi]].boundaryField()[patchi]
                            )/magSf
                        )/(scale[mi]*Umax);

                    if (e > wallWorst)
                    {
                        wallWorst = e;
                        wallWorstStep = stepi;
                    }
                }
            }

            forAll(moments, mi)
            {
                moments[mi].primitiveFieldRef() -=
                    deltaT*div[mi].primitiveField();

                if (!lagging)
                {
                    moments[mi].correctBoundaryConditions();
                }
            }

            if (reachedStep < 0 && wallCellsFilled() > 0)
            {
                reachedStep = stepi;
            }

            // The moments of the cells against those of the first run
            if (!lagging)
            {
                cellRecord[stepi - 1].setSize(moments.size());
            }

            forAll(moments, mi)
            {
                if (!lagging)
                {
                    cellRecord[stepi - 1].set
                    (
                        mi,
                        new scalarField(moments[mi].primitiveField())
                    );
                }
                else
                {
                    runCellWorst =
                        max
                        (
                            runCellWorst,
                            gMax
                            (
                                mag
                                (
                                    moments[mi].primitiveField()
                                  - cellRecord[stepi - 1][mi]
                                )
                            )/scale[mi]
                        );
                }
            }

            forAll(moments, mi)
            {
                if (sizeOrder[mi] == 0)
                {
                    continue;
                }

                const scalar e =
                    gMax
                    (
                        mag
                        (
                            moments[mi].primitiveField()
                          - Foam::pow(d, scalar(sizeOrder[mi]))
                           *moments[base[mi]].primitiveField()
                        )
                    )/scale[mi];

                if (e > cellWorst)
                {
                    cellWorst = e;
                    cellWorstStep = stepi;
                }
            }
        }

        check
        (
            limit >= 1.0 - SMALL,
            "the step of the case is within the scheme's Courant limit at "
            "every step (" + Foam::name(limit) + " times the step at least)"
        );

        check
        (
            reachedStep > 0 && reachedStep < nSteps && wallFlux > 1.0e-3,
            "the particles reach the cells next to the walls (step "
          + Foam::name(reachedStep) + ") and cross their faces (largest "
            "flux of M_{0,1,0} " + Foam::name(wallFlux)
          + " alpha Umax^2 |Sf|)"
        );

        check
        (
            faceWorst < tolerance,
            "on the walls and wedges both sides of the faces carry the "
            "scalars of the cells, and on a wedge their weights (worst "
          + Foam::name(faceWorst) + ")"
        );

        if (checkFactor)
        {
            check
            (
                factorWorst < tolerance && factorLowest < GREAT,
                "the realizable factor of the step before an update is the "
                "one of the faces the update builds (worst "
              + Foam::name(factorWorst) + ", after the first step "
              + Foam::name(factorLater) + ", lowest factor "
              + Foam::name(factorLowest) + ")"
            );
        }

        check
        (
            cellWorst < tolerance,
            "in every cell M_{k,l} = d^k M_{0,l} (worst "
          + Foam::name(cellWorst) + " at step " + Foam::name(cellWorstStep)
          + ")"
        );

        check
        (
            wallWorst < tolerance,
            "through every wall face the flux of M_{k,l} is d^k that of "
            "M_{0,l} (worst " + Foam::name(wallWorst) + " at step "
          + Foam::name(wallWorstStep) + ")"
        );

        if (!faceWeightScheme.empty())
        {
            check
            (
                weightWorst < tolerance,
                "the weights of the internal faces are the " + faceWeightScheme
              + " interpolation of those of the cells, the slope towards "
                "the walls and wedges nil (worst " + Foam::name(weightWorst)
              + ")"
            );
        }

        if (lagging)
        {
            check
            (
                runCellWorst < tolerance && runFluxWorst < tolerance,
                "the moments of every cell and the fluxes through the walls "
                "are those of the first run (worst " + Foam::name(runCellWorst)
              + " and " + Foam::name(runFluxWorst) + ")"
            );
        }
    };

    advect(false, "boundary values corrected before the inversion");
    advect(true, "boundary values corrected after the inversion");

    // The realizable factor of the step as the limit of the scheme, from
    // the state after the steps of the case: one step of that factor times
    // the step, and one of 1.05 times it
    if (checkLimit)
    {
        const scalar roundOff = 1.0e-14;

        setSize();

        {
            autoPtr<velocityMomentAdvection> advection
            (
                velocityMomentAdvection::New
                (
                    quadrature.subDict("momentAdvection"),
                    quadrature,
                    supports
                )
            );

            runTime.setDeltaT(deltaT);

            for (label stepi = 1; stepi <= nSteps; stepi++)
            {
                runTime++;

                quadrature.updateQuadrature();
                advection().update();

                const PtrList<volScalarField>& div = advection().divMoments();

                forAll(moments, mi)
                {
                    moments[mi].primitiveFieldRef() -=
                        deltaT*div[mi].primitiveField();

                    moments[mi].correctBoundaryConditions();
                }
            }
        }

        // The state both steps start from, restored at the end
        PtrList<scalarField> saved(moments.size());

        forAll(moments, mi)
        {
            saved.set(mi, new scalarField(moments[mi].primitiveField()));
        }

        const scalar savedTime = runTime.value();
        const label savedIndex = runTime.timeIndex();
        const scalar m0Max = gMax(moments[m000].primitiveField());

        auto restore = [&]()
        {
            forAll(moments, mi)
            {
                moments[mi].primitiveFieldRef() = saved[mi];
                moments[mi].correctBoundaryConditions();
            }

            runTime.setTime(savedTime, savedIndex);
            runTime.setDeltaT(deltaT, false);
        };

        // What one step of the given multiple of f times the step does to
        // the content of every node in every cell
        struct limitStep
        {
            //- The realizable factor at the step of the case, and at the
            //  step taken
            scalar f = 0;
            scalar fTaken = 0;

            //- The node and cell of the smallest content over the weight
            //  carried out, w V/(dt out), and that ratio
            label node = -1;
            label cell = -1;
            scalar ratio = GREAT;

            //- The content w V of a node in a cell given, and w V - dt out
            scalar content = 0;
            scalar kept = 0;

            //- The lowest w V - dt out over the nodes and cells, against
            //  the largest content
            scalar keptLowest = GREAT;

            //- The lowest M_0 after the step, and the largest departure of
            //  the sum of the balances of the nodes from it, against the
            //  largest M_0 before
            scalar m0Lowest = GREAT;
            scalar balanceWorst = 0;

            //- M_0 of the cell given before and after the step
            scalar m0Before = 0;
            scalar m0After = 0;
        };

        auto stepAt = [&]
        (
            const scalar multiple,
            const label givenNode,
            const label givenCell
        )
        {
            restore();

            autoPtr<velocityMomentAdvection> advection
            (
                velocityMomentAdvection::New
                (
                    quadrature.subDict("momentAdvection"),
                    quadrature,
                    supports
                )
            );

            limitStep s;

            quadrature.updateQuadrature();
            s.f = advection().realizableDeltaTFactor();

            // The step set before the update, the factor asked again on it.
            // The nodes are those f is measured on: an inversion sets the
            // moments from the nodes, and a second one inverts those
            const scalar dt = multiple*s.f*deltaT;
            runTime.setDeltaT(dt, false);
            runTime++;

            s.fTaken = advection().realizableDeltaTFactor();

            advection().update();

            // The weight every node carries out of every cell and into it,
            // on the faces the update built: from the owner side where its
            // flux is positive, from the neighbour side where it is
            // negative, and through the boundary from the inner side out
            // and the outer side in
            const labelUList& own = mesh.owner();
            const labelUList& nei = mesh.neighbour();
            const scalarField& V = mesh.V();
            const PtrList<volVelocityNode>& nodes = quadrature.nodes();

            scalarField balance(mesh.nCells(), Zero);
            scalar contentMax = 0;
            PtrList<scalarField> outs(nodes.size());

            forAll(nodes, nodei)
            {
                const scalarField& w = nodes[nodei].weight();
                const surfaceVelocityNode& nodeOwn =
                    advection().nodesOwn()[nodei];
                const surfaceVelocityNode& nodeNei =
                    advection().nodesNei()[nodei];
                const surfaceScalarField& wOwn = nodeOwn.weight();
                const surfaceScalarField& wNei = nodeNei.weight();
                const surfaceScalarField phiOwn
                (
                    nodeOwn.velocityAbscissae() & mesh.Sf()
                );
                const surfaceScalarField phiNei
                (
                    nodeNei.velocityAbscissae() & mesh.Sf()
                );

                outs.set(nodei, new scalarField(mesh.nCells(), Zero));
                scalarField& out = outs[nodei];
                scalarField in(mesh.nCells(), Zero);

                forAll(own, facei)
                {
                    const scalar fromOwn =
                        wOwn[facei]*max(phiOwn[facei], scalar(0));
                    const scalar fromNei =
                        -wNei[facei]*min(phiNei[facei], scalar(0));

                    out[own[facei]] += fromOwn;
                    in[nei[facei]] += fromOwn;
                    out[nei[facei]] += fromNei;
                    in[own[facei]] += fromNei;
                }

                forAll(mesh.boundary(), patchi)
                {
                    const labelUList& faceCells =
                        mesh.boundary()[patchi].faceCells();
                    const scalarField& phiOwnp =
                        phiOwn.boundaryField()[patchi];
                    const scalarField& phiNeip =
                        phiNei.boundaryField()[patchi];
                    const scalarField& wOwnp = wOwn.boundaryField()[patchi];
                    const scalarField& wNeip = wNei.boundaryField()[patchi];

                    forAll(faceCells, facei)
                    {
                        out[faceCells[facei]] +=
                            wOwnp[facei]*max(phiOwnp[facei], scalar(0));
                        in[faceCells[facei]] -=
                            wNeip[facei]*min(phiNeip[facei], scalar(0));
                    }
                }

                forAll(w, celli)
                {
                    const scalar content = w[celli]*V[celli];
                    const scalar leaving = dt*out[celli];

                    contentMax = max(contentMax, content);
                    s.keptLowest = min(s.keptLowest, content - leaving);
                    balance[celli] += content - leaving + dt*in[celli];

                    if
                    (
                        content > 0
                     && leaving > 0
                     && content/leaving < s.ratio
                    )
                    {
                        s.ratio = content/leaving;
                        s.node = nodei;
                        s.cell = celli;
                    }
                }
            }

            // The node and cell given, else those found
            if (givenNode >= 0)
            {
                s.node = givenNode;
                s.cell = givenCell;
            }

            if (s.node >= 0)
            {
                s.content = nodes[s.node].weight()[s.cell]*V[s.cell];
                s.kept = s.content - dt*outs[s.node][s.cell];
                s.m0Before = moments[m000][s.cell];
            }

            const PtrList<volScalarField>& div = advection().divMoments();

            forAll(moments, mi)
            {
                moments[mi].primitiveFieldRef() -=
                    dt*div[mi].primitiveField();

                moments[mi].correctBoundaryConditions();
            }

            const scalarField& m0 = moments[m000].primitiveField();

            s.keptLowest /= max(contentMax, VSMALL);
            s.m0Lowest = gMin(m0)/m0Max;
            s.balanceWorst = gMax(mag(balance/V - m0))/m0Max;

            if (s.node >= 0)
            {
                s.m0After = m0[s.cell];
            }

            return s;
        };

        const limitStep a(stepAt(1, -1, -1));

        Info<< nl << "realizable factor f as the limit: the state after "
            << nSteps << " steps of " << deltaT << ", f = " << a.f << endl;

        check
        (
            a.f < GREAT && mag(a.fTaken - 1) < roundOff,
            "the realizable factor of the step after the steps of the case, "
          + Foam::name(a.f) + ", is one at the step f deltaT (departure "
          + Foam::name(a.fTaken - 1) + ")"
        );

        check
        (
            a.node >= 0
         && mag(a.ratio - 1) < roundOff
         && mag(a.kept) < roundOff*a.content,
            "at the step f deltaT node " + Foam::name(a.node) + " of cell "
          + Foam::name(a.cell) + " (x = "
          + Foam::name(a.node >= 0 ? mesh1D.x(mesh, a.cell) : -1)
          + "), the smallest content over the weight it carries out, "
            "rebuilt on the faces, loses its whole content (w V - dt out "
          + Foam::name(a.node >= 0 ? a.kept/a.content : GREAT)
          + " of w V), the factor rebuilt being f (departure "
          + Foam::name(a.ratio - 1) + ")"
        );

        check
        (
            a.keptLowest > -roundOff
         && a.m0Lowest > -roundOff
         && a.balanceWorst < roundOff,
            "at the step f deltaT no node leaves a cell more than it holds, "
            "what enters left out (lowest w V - dt out "
          + Foam::name(a.keptLowest) + " of the largest w V), M_0 stays "
            "non-negative (lowest " + Foam::name(a.m0Lowest) + " of its "
            "largest value), the balances of the nodes giving M_0 (worst "
          + Foam::name(a.balanceWorst) + ")"
        );

        const limitStep b(stepAt(1.05, a.node, a.cell));

        check
        (
            a.node >= 0
         && mag(b.f - a.f) < roundOff*a.f
         && mag(b.kept/b.content + 0.05) < roundOff,
            "at the step 1.05 f deltaT node " + Foam::name(a.node)
          + " of cell " + Foam::name(a.cell) + " loses 5 % more than the "
            "cell holds of it, what enters left out (w V - dt out "
          + Foam::name(a.node >= 0 ? b.kept/b.content : GREAT)
          + " of w V, departure from -0.05 "
          + Foam::name(a.node >= 0 ? b.kept/b.content + 0.05 : GREAT) + ")"
        );

        Info<< "  M_0 of cell " << a.cell << " over the step 1.05 f deltaT: "
            << b.m0Before << " to " << b.m0After << "; lowest M_0 "
            << b.m0Lowest << " of its largest value" << endl;

        restore();
    }

    Info<< nl;

    if (nFailed > 0)
    {
        FatalErrorInFunction
            << nFailed << " of " << nTested << " checks failed." << nl
            << exit(FatalError);
    }

    Info<< nTested << " checks passed." << nl << endl;

    Info<< "End" << endl;

    return 0;
}


//- The inletSize checks: a size-velocity quadrature on a domain empty at
//  the start, filled through an inlet of fixed-value moments of one size.
//  Returns the exit status of the test.
int inletSize
(
    const dictionary& testDict,
    const fvMesh& mesh,
    Time& runTime,
    velocityQuadratureApproximation& quadrature
)
{
    volVelocityMomentFieldSet& moments = quadrature.moments();
    const labelListList& orders = quadrature.momentOrders();
    const meshLine mesh1D(mesh);

    const scalar d = testDict.get<scalar>("size");
    const scalar Co = testDict.get<scalar>("Co");
    const label nSteps = testDict.get<label>("steps");
    const scalar tolerance =
        testDict.getOrDefault<scalar>("sizeRatioTolerance", 1.0e-12);

    const word faceWeightScheme
    (
        testDict.getOrDefault<word>("faceWeightScheme", word::null)
    );

    const dictionary& inletDict = testDict.subDict("inlet");
    const label inletPatch =
        mesh.boundaryMesh().findPatchID(inletDict.get<word>("patch"));
    const scalar alpha = inletDict.get<scalar>("alpha");
    const vector U(inletDict.get<vector>("U"));
    const vector Theta(inletDict.get<vector>("Theta"));

    if (inletPatch < 0)
    {
        FatalIOErrorInFunction(inletDict)
            << "No patch " << inletDict.get<word>("patch") << nl
            << exit(FatalIOError);
    }

    const List<supportType> supports
    (
        {supportType::RPlus, supportType::R, supportType::R}
    );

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

    // Each moment, its order in the size, its order in the velocity, the
    // moment of size order zero of the same velocity orders, and its value
    // on the inlet
    labelList sizeOrder(moments.size());
    labelList velocityOrder(moments.size());
    labelList base(moments.size());
    scalarList inletMoment(moments.size());

    forAll(orders, mi)
    {
        labelList order(orders[mi]);
        sizeOrder[mi] = order[0];
        order[0] = 0;
        base[mi] = indexOf(orders, order);
        velocityOrder[mi] = sum(order);

        inletMoment[mi] = alpha*Foam::pow(d, scalar(sizeOrder[mi]));

        for (label cmpt = 1; cmpt < order.size(); cmpt++)
        {
            inletMoment[mi] *=
                beam::gaussianMoment
                (
                    order[cmpt],
                    U[cmpt - 1],
                    Theta[cmpt - 1]
                );
        }
    }

    const label m000 = indexOf(orders, {0, 0, 0});
    const label m100 = indexOf(orders, {1, 0, 0});

    // The domain empty, the inlet holding the population
    forAll(moments, mi)
    {
        moments[mi].primitiveFieldRef() = Zero;
        moments[mi].boundaryFieldRef()[inletPatch] == inletMoment[mi];
        moments[mi].correctBoundaryConditions();
    }

    // The fastest node along x, and the scale of each moment: d^k times
    // the larger of its size-zero moment on the inlet and alpha Umax^n
    const scalar Umax = mag(U) + Foam::sqrt(3.0*cmptMax(Theta));
    const scalar UmaxX = mag(U.x()) + Foam::sqrt(3.0*Theta.x());
    scalarList scale(moments.size(), Zero);

    forAll(moments, mi)
    {
        scale[mi] =
            Foam::pow(d, scalar(sizeOrder[mi]))
           *max
            (
                mag(inletMoment[base[mi]]),
                alpha*Foam::pow(Umax, scalar(velocityOrder[mi]))
            );
    }

    // The step at the Courant number of the case on the fastest node
    const scalar deltaT = Co*mesh1D.dx/UmaxX;
    runTime.setDeltaT(deltaT);

    autoPtr<velocityMomentAdvection> advection
    (
        velocityMomentAdvection::New
        (
            quadrature.subDict("momentAdvection"),
            quadrature,
            supports
        )
    );

    Info<< nl << "Particles of size " << d << " entering through "
        << mesh.boundary()[inletPatch].name() << ", " << nSteps
        << " steps of " << deltaT << endl;

    // The largest departures from M_{k,l} = d^k M_{0,l} in a cell, in the
    // flux through the inlet and in the integral of M_{1,0}, the smallest
    // Courant limit of the scheme, and the integrals at the end
    scalar cellWorst = 0;
    scalar inletWorst = 0;
    scalar integralWorst = 0;
    scalar limit = GREAT;
    scalar inflow = 0;
    label nEntered = 0;
    scalar weightWorst = 0;

    for (label stepi = 1; stepi <= nSteps; stepi++)
    {
        runTime++;

        quadrature.updateQuadrature();
        limit = min(limit, advection().realizableCo());
        advection().update();

        if (!faceWeightScheme.empty())
        {
            weightWorst =
                max
                (
                    weightWorst,
                    faceWeightWorst
                    (
                        mesh,
                        quadrature,
                        advection(),
                        faceWeightScheme
                    )
                );
        }

        const PtrList<volScalarField>& div = advection().divMoments();
        const PtrList<surfaceScalarField>& flux = advection().momentFluxes();
        const scalarField& magSf = mesh.magSf().boundaryField()[inletPatch];

        inflow =
            max
            (
                inflow,
                gMax(-flux[m000].boundaryField()[inletPatch]/magSf)
               /(alpha*Umax)
            );

        forAll(moments, mi)
        {
            if (sizeOrder[mi] == 0)
            {
                continue;
            }

            inletWorst =
                max
                (
                    inletWorst,
                    gMax
                    (
                        mag
                        (
                            flux[mi].boundaryField()[inletPatch]
                          - Foam::pow(d, scalar(sizeOrder[mi]))
                           *flux[base[mi]].boundaryField()[inletPatch]
                        )/magSf
                    )/(scale[mi]*Umax)
                );
        }

        forAll(moments, mi)
        {
            moments[mi].primitiveFieldRef() -=
                deltaT*div[mi].primitiveField();

            moments[mi].correctBoundaryConditions();
        }

        forAll(moments, mi)
        {
            if (sizeOrder[mi] == 0)
            {
                continue;
            }

            cellWorst =
                max
                (
                    cellWorst,
                    gMax
                    (
                        mag
                        (
                            moments[mi].primitiveField()
                          - Foam::pow(d, scalar(sizeOrder[mi]))
                           *moments[base[mi]].primitiveField()
                        )
                    )/scale[mi]
                );
        }

        const scalar N = gSum(moments[m000].primitiveField()*mesh.V());
        const scalar L = gSum(moments[m100].primitiveField()*mesh.V());

        if (N > 0)
        {
            nEntered++;
            integralWorst = max(integralWorst, mag(L - d*N)/(d*N));
        }
    }

    const scalar N = gSum(moments[m000].primitiveField()*mesh.V());
    const scalar L = gSum(moments[m100].primitiveField()*mesh.V());

    check
    (
        limit >= 1.0 - SMALL,
        "the step of the case is within the scheme's Courant limit at "
        "every step (" + Foam::name(limit) + " times the step at least)"
    );

    check
    (
        nEntered == nSteps && inflow > 0.1,
        "the particles enter at every step (largest inflow of M_{0,0} "
      + Foam::name(inflow) + " alpha Umax |Sf|)"
    );

    check
    (
        cellWorst < tolerance,
        "in every cell M_{k,l} = d^k M_{0,l} (worst "
      + Foam::name(cellWorst) + ")"
    );

    check
    (
        inletWorst < tolerance,
        "through the inlet the flux of M_{k,l} is d^k that of M_{0,l} "
        "(worst " + Foam::name(inletWorst) + ")"
    );

    if (!faceWeightScheme.empty())
    {
        check
        (
            weightWorst < tolerance,
            "the weights of the internal faces are the " + faceWeightScheme
          + " interpolation of those of the cells, the slope towards the "
            "inlet that of its nodes (worst " + Foam::name(weightWorst) + ")"
        );
    }

    check
    (
        L > 0 && integralWorst < tolerance,
        "the integral of M_{1,0} is d times that of M_{0,0} (worst "
      + Foam::name(integralWorst) + "; at the end " + Foam::name(L)
      + " against d times " + Foam::name(N) + ")"
    );

    Info<< nl;

    if (nFailed > 0)
    {
        FatalErrorInFunction
            << nFailed << " of " << nTested << " checks failed." << nl
            << exit(FatalError);
    }

    Info<< nTested << " checks passed." << nl << endl;

    Info<< "End" << endl;

    return 0;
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
            "advectionTestDict",
            runTime.system(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const scalar Co = testDict.get<scalar>("Co");
    const wordList checks(testDict.get<wordList>("checks"));

    auto wanted = [&checks](const word& name)
    {
        return checks.found(name);
    };

    List<beam> beams;

    {
        const List<dictionary> beamDicts(testDict.lookup("beams"));

        forAll(beamDicts, bi)
        {
            beams.append(beam(beamDicts[bi]));
        }
    }

    velocityQuadratureApproximation quadrature
    (
        "particles",
        mesh,
        List<supportType>(3, supportType::R)
    );

    if (wanted("sizeRatio"))
    {
        return sizeRatio(testDict, beams, mesh, runTime, quadrature);
    }

    if (wanted("inletSize"))
    {
        return inletSize(testDict, mesh, runTime, quadrature);
    }

    volVelocityMomentFieldSet& moments = quadrature.moments();
    const labelListList& orders = quadrature.momentOrders();
    const label nMoments = moments.size();

    // The moments the checks read
    const label m000 = indexOf(orders, {0, 0, 0});
    const label m100 = indexOf(orders, {1, 0, 0});
    const label m010 = indexOf(orders, {0, 1, 0});
    const label m001 = indexOf(orders, {0, 0, 1});
    const label m200 = indexOf(orders, {2, 0, 0});
    const label m020 = indexOf(orders, {0, 2, 0});
    const label m002 = indexOf(orders, {0, 0, 2});

    const meshLine mesh1D(mesh);
    const label nCells = mesh.nCells();

    // The velocity scale the checks measure against: the fastest beam,
    // with the spread its temperature gives it
    scalar Umax = 0;

    forAll(beams, bi)
    {
        Umax =
            max
            (
                Umax,
                mag(beams[bi].U) + Foam::sqrt(3.0*cmptMax(beams[bi].Theta))
            );
    }

    // A period is the number of cells over the Courant number: for
    // monokinetic beams of equal speed that brings them back where they
    // started, and for any other population it is a length of time
    const scalar periods = testDict.lookupOrDefault<scalar>("periods", 1);
    const label nSteps = label(periods*scalar(nCells)/Co + 0.5);

    // The step, set below from the Courant number of the scheme
    scalar deltaT = 1;

    Info<< "\nAdvecting " << beams.size() << " beam(s) over " << nCells
        << " cells at Co = " << Co << ", " << nSteps << " steps per period"
        << nl << endl;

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

    const dictionary& schemeDict = quadrature.subDict("momentAdvection");

    // The integrals the conservation checks watch: volume fraction, the
    // three components of momentum, and twice the kinetic energy
    auto integrals = [&]()
    {
        scalarList sums(5, Zero);

        forAll(mesh.V(), celli)
        {
            const scalar V = mesh.V()[celli];

            sums[0] += moments[m000][celli]*V;
            sums[1] += moments[m100][celli]*V;
            sums[2] += moments[m010][celli]*V;
            sums[3] += moments[m001][celli]*V;
            sums[4] +=
                (
                    moments[m200][celli]
                  + moments[m020][celli]
                  + moments[m002][celli]
                )*V;
        }

        return sums;
    };

    //- Advect the beams for a number of steps, watching the integrals and
    //  the realizability as it goes. Returns the largest relative drift
    //  of each integral, and the growth of the energy.
    auto run = [&]
    (
        const label steps,
        const word& runName,
        scalarList& drift,
        scalar& energyGrowth,
        bool& realizable
    )
    {
        autoPtr<velocityMomentAdvection> advection
        (
            velocityMomentAdvection::New
            (
                schemeDict,
                quadrature,
                List<supportType>(3, supportType::R)
            )
        );

        runTime.setDeltaT(deltaT);

        const scalarList initial(integrals());
        scalar alphaScale = 0;

        forAll(mesh.C(), celli)
        {
            alphaScale = max(alphaScale, moments[m000][celli]);
        }

        drift = scalarList(5, Zero);
        energyGrowth = 0;
        realizable = true;

        for (label stepi = 0; stepi < steps; stepi++)
        {
            runTime++;

            quadrature.updateQuadrature();
            advection().update();

            const PtrList<volScalarField>& div = advection().divMoments();

            forAll(moments, mi)
            {
                moments[mi].primitiveFieldRef() -=
                    deltaT*div[mi].primitiveField();

                moments[mi].correctBoundaryConditions();
            }

            const scalarList now(integrals());

            forAll(now, i)
            {
                // The momentum along a direction the beams do not move in
                // is zero, and its drift is measured against the volume
                // fraction times the fastest speed instead
                const scalar scale =
                    i == 0 ? mag(initial[0])
                  : i < 4 ? max(mag(initial[i]), initial[0]*Umax)
                  : mag(initial[4]);

                drift[i] = max(drift[i], mag(now[i] - initial[i])/scale);
            }

            energyGrowth = max(energyGrowth, (now[4] - initial[4])/initial[4]);

            if (realizable)
            {
                forAll(mesh.C(), celli)
                {
                    const scalar a = moments[m000][celli];

                    if (a < -1.0e-12*alphaScale)
                    {
                        realizable = false;
                        break;
                    }

                    if (a < 1.0e-8*alphaScale)
                    {
                        continue;
                    }

                    const scalar Ux = moments[m100][celli]/a;
                    const scalar Uy = moments[m010][celli]/a;
                    const scalar Uz = moments[m001][celli]/a;

                    const scalar varianceScale = sqr(Umax);

                    if
                    (
                        moments[m200][celli]/a - sqr(Ux) < -1.0e-10*varianceScale
                     || moments[m020][celli]/a - sqr(Uy) < -1.0e-10*varianceScale
                     || moments[m002][celli]/a - sqr(Uz) < -1.0e-10*varianceScale
                    )
                    {
                        realizable = false;
                        break;
                    }
                }
            }
        }

        Info<< "  " << runName << ": drift of volume fraction "
            << drift[0] << ", momentum (" << drift[1] << " " << drift[2]
            << " " << drift[3] << "), energy " << drift[4] << endl;
    };


    // * * * * * * * * * * * * * * * The checks * * * * * * * * * * * * * //

    setBeams(beams, mesh, mesh1D, orders, moments);

    // The step is set from the Courant number the scheme itself reports
    // for a unit step, which is built on the velocity abscissae of the
    // nodes rather than on the mean velocity of a beam: a thermal beam
    // carries nodes well faster than its mean, and the kinetic scheme is
    // stable only while none of them crosses more than a cell per step.
    // For monokinetic beams the two coincide, and a period is a shift by
    // the number of cells.
    quadrature.updateQuadrature();

    {
        autoPtr<velocityMomentAdvection> advection
        (
            velocityMomentAdvection::New
            (
                schemeDict,
                quadrature,
                List<supportType>(3, supportType::R)
            )
        );

        runTime.setDeltaT(1.0);
        deltaT = Co/advection().CoNum();
    }

    Info<< "Step " << deltaT << " for Co = " << Co
        << " on the fastest node" << nl << endl;

    // The step has to be within the Courant limit the scheme reports for
    // it, or what the scheme guarantees is not guaranteed
    {
        autoPtr<velocityMomentAdvection> advection
        (
            velocityMomentAdvection::New
            (
                schemeDict,
                quadrature,
                List<supportType>(3, supportType::R)
            )
        );

        runTime.setDeltaT(deltaT);

        const scalar limit = advection().realizableCo();

        Info<< "The scheme allows a step up to " << limit
            << " times this one" << nl << endl;

        check
        (
            limit >= 1.0 - SMALL,
            "the step of the case is within the scheme's Courant limit ("
          + Foam::name(limit) + " times the step)"
        );
    }

    setBeams(beams, mesh, mesh1D, orders, moments);

    PtrList<scalarField> initialMoments(nMoments);

    forAll(moments, mi)
    {
        initialMoments.set(mi, new scalarField(moments[mi].primitiveField()));
    }

    scalarList drift;
    scalar energyGrowth;
    bool realizable;

    run(nSteps, "forward", drift, energyGrowth, realizable);

    PtrList<scalarField> forwardMoments(nMoments);

    forAll(moments, mi)
    {
        forwardMoments.set(mi, new scalarField(moments[mi].primitiveField()));
    }

    // The scale each moment is measured against: what it is, or what a
    // moment of its order would be for the population, whichever is
    // larger. A moment odd in a direction the population is symmetric in
    // starts at zero and carries round-off, and is measured against the
    // latter.
    scalarList scale(nMoments, Zero);

    {
        scalar alphaMax = gMax(initialMoments[m000]);

        forAll(moments, mi)
        {
            label order = 0;

            forAll(orders[mi], cmpt)
            {
                order += orders[mi][cmpt];
            }

            scale[mi] =
                max
                (
                    gMax(mag(initialMoments[mi])),
                    alphaMax*Foam::pow(Umax, order)
                );
        }
    }

    const scalar conservationTolerance =
        testDict.lookupOrDefault<scalar>("conservationTolerance", 1.0e-12);

    if (wanted("conservation"))
    {
        check
        (
            drift[0] < conservationTolerance,
            "the volume fraction is conserved to round-off (drift "
          + Foam::name(drift[0]) + ")"
        );

        check
        (
            max(drift[1], max(drift[2], drift[3])) < conservationTolerance,
            "the momentum is conserved to round-off (drift "
          + Foam::name(max(drift[1], max(drift[2], drift[3]))) + ")"
        );

        check
        (
            drift[4] < conservationTolerance,
            "the kinetic energy is conserved to round-off (drift "
          + Foam::name(drift[4]) + ")"
        );
    }

    if (wanted("mass"))
    {
        check
        (
            drift[0] < 1.0e-12,
            "the volume fraction is conserved to round-off (drift "
          + Foam::name(drift[0]) + ")"
        );
    }

    if (wanted("energy"))
    {
        const scalar tolerance =
            testDict.lookupOrDefault<scalar>("energyTolerance", 1.0e-12);

        check
        (
            energyGrowth < tolerance,
            "the kinetic energy does not grow (largest growth "
          + Foam::name(energyGrowth) + ")"
        );

        if (testDict.lookupOrDefault<bool>("energyConserved", false))
        {
            check
            (
                drift[4] < 1.0e-12,
                "the kinetic energy is conserved to round-off (drift "
              + Foam::name(drift[4]) + ")"
            );
        }
    }

    if (wanted("bulkVelocity"))
    {
        // The mean velocity along the walls, over the population
        const scalarList initial
        {
            gSum(initialMoments[m010])/gSum(initialMoments[m000]),
            gSum(initialMoments[m001])/gSum(initialMoments[m000])
        };

        const scalarList final
        {
            gSum(forwardMoments[m010])/gSum(forwardMoments[m000]),
            gSum(forwardMoments[m001])/gSum(forwardMoments[m000])
        };

        const scalar change =
            max(mag(final[0] - initial[0]), mag(final[1] - initial[1]))/Umax;

        check
        (
            change < 1.0e-12,
            "the bulk velocity along the walls is conserved (change "
          + Foam::name(change) + " of the beam speed)"
        );
    }

    if (wanted("heating"))
    {
        auto temperature = [&](const PtrList<scalarField>& m)
        {
            const scalar a = gSum(m[m000]);

            return
                (gSum(m[m200]) + gSum(m[m020]) + gSum(m[m002]))/a
              - (
                    sqr(gSum(m[m100])) + sqr(gSum(m[m010]))
                  + sqr(gSum(m[m001]))
                )/sqr(a);
        };

        const scalar before = temperature(initialMoments);
        const scalar after = temperature(forwardMoments);

        check
        (
            after > before,
            "the walls heat the population (temperature "
          + Foam::name(before) + " to " + Foam::name(after) + ")"
        );
    }

    if (wanted("emptied"))
    {
        const scalar left = gSum(forwardMoments[m000])/gSum(initialMoments[m000]);
        const scalar lowest = gMin(forwardMoments[m000])/gMax(initialMoments[m000]);

        // The cell holding most of what is left, reported
        label fullest = 0;

        forAll(forwardMoments[m000], celli)
        {
            if (forwardMoments[m000][celli] > forwardMoments[m000][fullest])
            {
                fullest = celli;
            }
        }

        Info<< "  most of what is left is in cell " << fullest << " at x = "
            << mesh1D.x(mesh, fullest) << ": "
            << forwardMoments[m000][fullest]/gMax(initialMoments[m000])
            << " of the initial peak" << endl;

        // What the scheme leaves behind: the tail of an upwind scheme
        // never quite reaches zero
        const scalar tolerance =
            testDict.lookupOrDefault<scalar>("emptiedTolerance", 1.0e-12);

        check
        (
            left < tolerance && lowest > -1.0e-12,
            "the beam has left through the outflow and nothing came back "
            "(fraction left " + Foam::name(left) + ", allowed "
          + Foam::name(tolerance) + ")"
        );
    }

    if (wanted("realizability"))
    {
        check
        (
            realizable,
            "every populated cell keeps non-negative volume fraction and "
            "variances"
        );
    }

    if (wanted("shift"))
    {
        scalar worst = 0;

        forAll(moments, mi)
        {
            worst =
                max
                (
                    worst,
                    gMax(mag(forwardMoments[mi] - initialMoments[mi]))/scale[mi]
                );
        }

        check
        (
            worst < 1.0e-12,
            "a period at Co = 1 returns every moment to round-off (worst "
          + Foam::name(worst) + ")"
        );
    }

    if (wanted("mirror"))
    {
        List<beam> mirrored(beams);

        forAll(mirrored, bi)
        {
            mirrored[bi] = beams[bi].mirrored();
        }

        setBeams(mirrored, mesh, mesh1D, orders, moments);

        run(nSteps, "backward", drift, energyGrowth, realizable);

        // A moment odd in u changes sign under the mirror
        scalar worst = 0;

        forAll(moments, mi)
        {
            const scalar sign = orders[mi][0] % 2 == 0 ? 1.0 : -1.0;

            forAll(mesh.C(), celli)
            {
                worst =
                    max
                    (
                        worst,
                        mag
                        (
                            sign*moments[mi][mesh1D.mirror(celli)]
                          - forwardMoments[mi][celli]
                        )/scale[mi]
                    );
            }
        }

        const scalar tolerance =
            testDict.lookupOrDefault<scalar>("mirrorTolerance", 1.0e-12);

        check
        (
            worst < tolerance,
            "the beams advected left are the mirror image of the beams "
            "advected right to " + Foam::name(tolerance) + " (worst "
          + Foam::name(worst) + ")"
        );
    }

    Info<< nl;

    if (nFailed > 0)
    {
        FatalErrorInFunction
            << nFailed << " of " << nTested << " checks failed." << nl
            << exit(FatalError);
    }

    Info<< nTested << " checks passed." << nl << endl;

    Info<< "End" << endl;

    return 0;
}


// ************************************************************************* //
