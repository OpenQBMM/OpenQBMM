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
    Test-RealizableOdeSolver

Description
    Checks that the realizable ODE solver integrates the source of the
    moments over the whole of every global time step, for steps of
    different lengths and for moments much smaller than its absolute
    tolerance, and that it subdivides a step where its tolerances require
    it; and, for a distribution of velocities, that the components of the
    velocity share one scale, with which a step of collisions ends.

    A population of three sizes in one cell evolves under the source the
    case selects, so that the moments are known in closed form. With
    volume fractions w as weights and a diameter x as abscissa, the number
    density of a size is n = w/(pi x^3/6) and the moment of order k at time
    t, the sum of n (pi x^3/6) x^k over the particles, is

    \f[
        m_k(t) = \sum_i \frac{w_i}{x_i^3} x_i(t)^{k + 3}
          + \frac{\pi}{6} J t x_J^{k + 3},
    \f]

    with x_i(t) the size the growth model gives and J the rate at which
    particles of size x_J form. A case whose sizes are the masses of the
    same spheres gives the density of the particles rho in
    0/thermo:rho.populationBalance; a particle of mass x has the volume
    x/rho, and its share in the moment of order k is x^(k + 1)/rho, so that
    w_i/x_i^3 becomes w_i/x_i and pi/6 x_J^(k + 3) becomes
    x_J^(k + 1)/rho. The six moments are compared with these values after
    forty steps of four lengths, 1, 1.7, 0.6 and 1.3 times the step of the
    case, cycled, so that the last substep of a global step is often a
    shortened one. The weights are of order 1e-11, so that every
    moment is below the absolute tolerance ATol: the solver must measure
    its tolerances, and what it takes as a null source, against the scale
    of each moment. A solver that compares with an absolute threshold
    integrates nothing and leaves the moments at their initial values; one
    that starts a global step with a local step longer than it overshoots.
    The relative error of every moment must be below 1e-7.

    The cases are run from their own directories:

    - testCase: growth at the constant rate Cg, x(t) = x(0) + Cg t. The
      moments are polynomials in time of degree up to eight, integrated by
      the third-order scheme with a truncation error far below 1e-7.

    - nucleationCase: nucleation at a constant rate, no growth. The source
      is the same at every stage of a step, so the error estimate of the
      step is exactly zero, and the controller must grow the next step by
      facMax.

    - nucleationMassCase: the nucleationCase with the sizes as masses, at a
      density of 800 kg/m^3: the nuclei add to the moment of order k their
      volume fraction, their mass over the density, times x_J^k.

    - stiffCase: the non-linear evaporation of the same population, the
      d-square law dx/dt = -Cg/(2 pi x), on steps ten times longer, which
      takes the smallest size down to about a seventh of its initial
      value. The rate diverges as a droplet vanishes, so that a step
      suitable at the start is too long at the end: the moments meet 1e-7
      only if the solver subdivides the step.

    - floorCase: the stiffCase with tolerances of 1e-20, which no error
      estimate can meet. The run must stop with a fatal error once the
      local step falls below minLocalDt, rather than halve it without end;
      test/Allrun expects that failure.

    - collisionCase: a population of two sizes, a diameter, and three
      components of the velocity (sizeCHyQMOM) under the Boltzmann
      collision kernel, e = 0.97, for particles of one density, in the
      state of a cell of the riser of diluteVdfTransportFoam: each size
      cold at its own velocity along y, the population at rest across the
      pipe, along x to 1e-44 m/s and along z exactly. Two checks:

      1. The scales of the moments of a cell at rest along x to 1e-44 m/s
         and along z exactly, with a spread along y. The components of the
         velocity share one scale, the root mean square of a component over
         the three, so that the moments of given orders in the size and in
         the velocity have one scale whatever the components they are of,
         and the size keeps its own scale, all to a relative 1e-14. A scale
         per component gives the moments along x that of a velocity of
         1e-44 m/s, and those along z the fallback of one.

      2. One global step of the riser, 1.4374667e-4 s, with its tolerances
         and step controller. The collisions scatter energy from the
         relative motion of the sizes along y into x and z; measured
         against a scale per component, the error estimate of the step
         does not fall below one before the local step reaches its floor,
         and the run stops there. The step has to end, and conserve what
         the collisions conserve: the moments of order zero in the
         velocity, M(k, 0, 0, 0), to a relative 1e-12, about ten thousand
         times the round-off of the inversion they are rebuilt from at
         every stage; and the momentum, which for weights that are volume
         fractions of one density is that of M(0, 1, 0, 0), M(0, 0, 1, 0)
         and M(0, 0, 0, 1), to 1e-9 of the momentum the sizes exchange,
         which is about 1e-4 of the momentum they carry: a thousand times
         the round-off. The exchange is that of two cold streams of hard
         spheres at the rate of the start of the step,

         \f[
             \Delta (\alpha_1 \mathbf{U}_1) =
           - \Delta t \frac{\pi}{2} (1 + e) g_{12} \frac{\mu}{\rho}
             n_1 n_2 d_{12}^2 |\mathbf{g}| \mathbf{g},
         \f]

         with n = alpha/(pi d^3/6), mu the reduced mass of a pair,
         d_12 = (d_1 + d_2)/2, g = U_1 - U_2, and the radial distribution
         of the pair of Santos et al., which for equal volume fractions of
         two sizes is that of one size,

         \f[
             g_{12} = \frac{1}{1 - \alpha}
               + \left(g_0 - \frac{1}{1 - \alpha}\right)
                 \frac{2 d_1 d_2}{(d_1 + d_2) d_{32}},
         \f]

         with g_0 that of Carnahan and Starling at the volume fraction
         alpha of the cell. The relaxation of the relative velocity lowers
         the rate by about 1e-4 over the step, and the exchange has to meet
         this one to 1e-3.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "populationBalanceModel.H"
#include "velocityPDFTransportModel.H"
#include "quadratureApproximations.H"
#include "realizableOdeSolver.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                      Class momentScaleProbe Declaration
\*---------------------------------------------------------------------------*/

//- The realizable ODE solver of a velocity distribution with no source,
//  through which the test reads the scales of the moments of a cell
class momentScaleProbe
:
    public realizableOdeSolver<volVelocityMoment, volVelocityNode>
{
    //- No source
    virtual void updateCellMomentSource(const label)
    {}

    //- No source
    virtual scalar cellMomentSource
    (
        const labelList&,
        const label,
        const velocityQuadratureApproximation&,
        const label
    )
    {
        return 0;
    }


public:

    //- Construct from the mesh and a dictionary holding odeCoeffs
    momentScaleProbe(const fvMesh& mesh, const dictionary& dict)
    :
        realizableOdeSolver<volVelocityMoment, volVelocityNode>(mesh, dict)
    {}

    using realizableOdeSolver<volVelocityMoment, volVelocityNode>
        ::updateMomentScales;
};

} // End namespace Foam


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- The index of the moment of the given orders in the set, -1 if absent
label momentIndex(const labelListList& momentOrders, const labelList& order)
{
    forAll(momentOrders, mi)
    {
        if (momentOrders[mi] == order)
        {
            return mi;
        }
    }

    return -1;
}


//- The order of a moment in the velocity, over all its components
label velocityOrder(const labelList& order, const labelList& velocityIndexes)
{
    label total = 0;

    forAll(velocityIndexes, cmpt)
    {
        total += order[velocityIndexes[cmpt]];
    }

    return total;
}


//- Check 1 of collisionCase: the scales of the moments of a cell at rest
//  along x to 1e-44 m/s and along z exactly, with a spread along y.
//  Returns the number of failures.
label checkMomentScales
(
    const fvMesh& mesh,
    const velocityQuadratureApproximation& quadrature,
    const dictionary& coeffsDict
)
{
    Info<< nl << "Check 1: scales of the moments" << endl;

    const labelListList& momentOrders = quadrature.momentOrders();
    const label nMoments = momentOrders.size();
    const label nDimensions = momentOrders[0].size();

    const volVelocityNode& node0 = quadrature.nodes()[0];
    const labelList& velocityIndexes = node0.velocityIndexes();
    const label sizeIndex = node0.sizeIndex();

    // The two sizes of the riser, each with two velocities along y around
    // its own mean
    const scalarList w({0.0075, 0.0075, 0.0075, 0.0075});
    const scalarList d({120e-6, 120e-6, 185e-6, 185e-6});
    const scalarList ux({1e-44, 1e-44, 1e-44, 1e-44});
    const scalarList uy({8.09e-4, 6.09e-4, -2.28e-4, -3.28e-4});
    const scalarList uz({0, 0, 0, 0});

    scalarList cellMoments(nMoments, Zero);

    forAll(w, nodei)
    {
        scalarList x(nDimensions, Zero);
        x[sizeIndex] = d[nodei];
        x[velocityIndexes[0]] = ux[nodei];
        x[velocityIndexes[1]] = uy[nodei];
        x[velocityIndexes[2]] = uz[nodei];

        forAll(cellMoments, mi)
        {
            const labelList& order = momentOrders[mi];

            scalar m = w[nodei];

            forAll(order, dimi)
            {
                for (label i = 0; i < order[dimi]; i++)
                {
                    m *= x[dimi];
                }
            }

            cellMoments[mi] += m;
        }
    }

    // The moments the solver takes the scales from: the zeroth, and the
    // second order of every coordinate alone
    const label zerothMoment =
        momentIndex(momentOrders, labelList(nDimensions, Zero));

    labelList scaleMoments(nDimensions, -1);
    const labelList scaleWeights(nDimensions, -1);

    forAll(scaleMoments, dimi)
    {
        labelList order(nDimensions, Zero);
        order[dimi] = 2;
        scaleMoments[dimi] = momentIndex(momentOrders, order);
    }

    // A solver of its own name, so that its field of local steps is not
    // that of the population balance
    dictionary probeDict("momentScaleProbe");
    probeDict.add("odeCoeffs", coeffsDict.subDict("odeCoeffs"));

    momentScaleProbe probe(mesh, probeDict);

    scalarList coordinateScales(nDimensions, scalar(1));
    scalarList momentScales(nMoments, scalar(1));

    probe.updateMomentScales
    (
        momentOrders,
        scaleMoments,
        scaleWeights,
        zerothMoment,
        quadrature.moments().supports(),
        velocityIndexes,
        cellMoments,
        coordinateScales,
        momentScales
    );

    Info<< "coordinate scales = " << coordinateScales << endl;

    for (label k = 1; k <= 4; k++)
    {
        Info<< "order " << k << ": scale x, y, z =";

        forAll(velocityIndexes, cmpt)
        {
            labelList order(nDimensions, Zero);
            order[velocityIndexes[cmpt]] = k;

            Info<< " " << momentScales[momentIndex(momentOrders, order)];
        }

        Info<< endl;
    }

    // A scale is a product of the same factors whatever the components:
    // equal scales agree to round-off
    const scalar tolerance = 1e-14;

    label nFailed = 0;
    label nPairs = 0;

    for (label mi = 0; mi < nMoments; mi++)
    {
        for (label mj = mi + 1; mj < nMoments; mj++)
        {
            if
            (
                momentOrders[mi][sizeIndex] != momentOrders[mj][sizeIndex]
             || velocityOrder(momentOrders[mi], velocityIndexes)
             != velocityOrder(momentOrders[mj], velocityIndexes)
            )
            {
                continue;
            }

            nPairs++;

            const scalar difference =
                mag(momentScales[mi] - momentScales[mj])
               /max(momentScales[mi], momentScales[mj]);

            if (!(difference <= tolerance))
            {
                if (nFailed < 5)
                {
                    Info<< "    scale of " << momentOrders[mi] << " = "
                        << momentScales[mi] << ", of " << momentOrders[mj]
                        << " = " << momentScales[mj] << endl;
                }

                nFailed++;
            }
        }
    }

    Info<< "pairs of moments of equal orders = " << nPairs
        << ", with different scales = " << nFailed << endl;

    // The velocity scale is the root mean square of a component over the
    // three, the size scale the root mean square of the size
    const scalar m0 = cellMoments[zerothMoment];

    scalar sumSqr = 0;

    forAll(velocityIndexes, cmpt)
    {
        sumSqr += cellMoments[scaleMoments[velocityIndexes[cmpt]]]/m0;
    }

    scalarList expectedScales(nDimensions);

    expectedScales[sizeIndex] =
        Foam::sqrt(cellMoments[scaleMoments[sizeIndex]]/m0);

    forAll(velocityIndexes, cmpt)
    {
        expectedScales[velocityIndexes[cmpt]] =
            Foam::sqrt(sumSqr/velocityIndexes.size());
    }

    Info<< "expected coordinate scales = " << expectedScales << endl;

    forAll(coordinateScales, dimi)
    {
        if
        (
            !(
                mag(coordinateScales[dimi] - expectedScales[dimi])
             <= tolerance*expectedScales[dimi]
            )
        )
        {
            nFailed++;
        }
    }

    return nFailed;
}


//- Check 2 of collisionCase: one global step of the collisions of the
//  riser, which has to end and conserve what the collisions conserve.
//  Returns the number of failures.
label checkCollisionStep
(
    Time& runTime,
    populationBalanceModel& populationBalance,
    const velocityQuadratureApproximation& quadrature,
    const dictionary& coeffsDict
)
{
    using constant::mathematical::pi;

    Info<< nl << "Check 2: one step of collisions" << endl;

    const label celli = 0;

    const labelListList& momentOrders = quadrature.momentOrders();
    const label nMoments = momentOrders.size();
    const label nDimensions = momentOrders[0].size();
    const labelListList& nodeIndexes = quadrature.nodeIndexes();

    const volVelocityNode& node0 = quadrature.nodes()[0];
    const labelList& velocityIndexes = node0.velocityIndexes();
    const label sizeIndex = node0.sizeIndex();
    const label sizeAbscissa = node0.scalarIndexes().find(sizeIndex);

    const dictionary& kernelDict = coeffsDict.subDict("collisionKernel");
    const scalar e = kernelDict.get<scalar>("e");
    const scalarList rhos(kernelDict.get<scalarList>("rhos"));

    label nSizes = 0;

    forAll(nodeIndexes, nodei)
    {
        nSizes = max(nSizes, nodeIndexes[nodei][sizeIndex] + 1);
    }

    if (nSizes != 2 || rhos.size() != 2 || rhos[0] != rhos[1])
    {
        FatalErrorInFunction
            << "The exchange of momentum is that of two sizes of one "
            << "density." << nl
            << exit(FatalError);
    }

    // The volume fraction, the diameter and the momentum over the density
    // of each size, from its nodes
    scalarList alpha(nSizes);
    scalarList d(nSizes);
    List<vector> p(nSizes);

    auto updateSizes = [&]()
    {
        alpha = Zero;
        p = Zero;

        forAll(quadrature.nodes(), nodei)
        {
            const volVelocityNode& node = quadrature.nodes()[nodei];
            const label sizei = nodeIndexes[nodei][sizeIndex];
            const scalar wi = node.weight()[celli];

            alpha[sizei] += wi;
            p[sizei] += wi*node.velocityAbscissae()[celli];

            if (wi > 0)
            {
                d[sizei] = node.abscissae()[sizeAbscissa][celli];
            }
        }
    };

    auto cellMoments = [&]()
    {
        scalarList m(nMoments);

        forAll(m, mi)
        {
            m[mi] = quadrature.moments()[mi][celli];
        }

        return m;
    };

    updateSizes();

    const scalarList moments0(cellMoments());
    const List<vector> p0(p);

    Info<< "alpha = " << alpha << ", d = " << d << ", U = "
        << List<vector>({p[0]/alpha[0], p[1]/alpha[1]}) << endl;

    // The momentum the first size receives from the second over the step,
    // at the rate of the start of the step
    const scalar deltaT = runTime.deltaTValue();
    const vector g = p[0]/alpha[0] - p[1]/alpha[1];

    const scalar v1 = pi/6*pow3(d[0]);
    const scalar v2 = pi/6*pow3(d[1]);
    const scalar n1 = alpha[0]/v1;
    const scalar n2 = alpha[1]/v2;
    const scalar muByRho = v1*v2/(v1 + v2);
    const scalar d12 = 0.5*(d[0] + d[1]);

    // The radial distribution of the pair: Carnahan and Starling, with its
    // part above that of point particles scaled by the diameter of the pair
    // over the Sauter mean diameter (Santos et al.)
    const scalar alphaCell = alpha[0] + alpha[1];
    const scalar gPoint = 1/(1 - alphaCell);
    const scalar g0 = (2 - alphaCell)/(2*pow3(1 - alphaCell));
    const scalar d32 = alphaCell/(alpha[0]/d[0] + alpha[1]/d[1]);
    const scalar g12 = gPoint + (g0 - gPoint)*2*d[0]*d[1]/((d[0] + d[1])*d32);

    const vector expectedExchange =
      - deltaT*0.5*pi*(1 + e)*g12*muByRho*n1*n2*sqr(d12)*mag(g)*g;

    runTime++;

    Info<< "Integrating the collisions over a step of " << deltaT << " s"
        << endl;

    populationBalance.integrateSources();

    updateSizes();

    const scalarList moments1(cellMoments());

    label nFailed = 0;

    // The moments of order zero in the velocity
    const scalar sizeTolerance = 1e-12;

    forAll(momentOrders, mi)
    {
        if (velocityOrder(momentOrders[mi], velocityIndexes) > 0)
        {
            continue;
        }

        const scalar change = mag(moments1[mi] - moments0[mi])/moments0[mi];

        Info<< "moment " << momentOrders[mi] << ": " << moments0[mi]
            << " -> " << moments1[mi] << ", relative change = " << change
            << endl;

        if (!(change <= sizeTolerance))
        {
            nFailed++;
        }
    }

    // The momentum each size receives, against the closed form
    const vector exchange = p[0] - p0[0];

    const scalar exchangeError =
        mag(exchange - expectedExchange)/mag(expectedExchange);

    Info<< "exchange = " << exchange << ", of the second size = "
        << p[1] - p0[1] << ", expected = " << expectedExchange
        << ", error = " << exchangeError << endl;

    if (!(exchangeError <= 1e-3))
    {
        nFailed++;
    }

    // The momentum of the population, against the exchange
    const scalar momentumTolerance = 1e-9;

    forAll(velocityIndexes, cmpt)
    {
        labelList order(nDimensions, Zero);
        order[velocityIndexes[cmpt]] = 1;

        const label mi = momentIndex(momentOrders, order);

        const scalar change =
            mag(moments1[mi] - moments0[mi])/mag(expectedExchange);

        Info<< "moment " << momentOrders[mi] << ": " << moments0[mi]
            << " -> " << moments1[mi] << ", change/exchange = " << change
            << endl;

        if (!(change <= momentumTolerance))
        {
            nFailed++;
        }
    }

    return nFailed;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    // The global scope carries a second set of these, which makes a call
    // with plain scalars ambiguous
    using Foam::pow;
    using Foam::sqrt;

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    // The population balance takes a flux, which nothing here transports
    // the moments with: the case lives in one cell and advects nothing
    surfaceScalarField phi
    (
        IOobject
        (
            "phi",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar("phi", dimVolume/dimTime, Zero)
    );

    // The density of the particles of a case whose sizes are masses, which
    // a node finds at its construction
    autoPtr<volScalarField> rhoParticles;

    {
        IOobject rhoIO
        (
            "thermo:rho.populationBalance",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        );

        if (rhoIO.typeHeaderOk<volScalarField>(true))
        {
            rhoParticles.reset(new volScalarField(rhoIO, mesh));
        }
    }

    IOdictionary populationBalanceProperties
    (
        IOobject
        (
            "populationBalanceProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    autoPtr<populationBalanceModel> populationBalance
    (
        populationBalanceModel::New
        (
            "populationBalance", populationBalanceProperties, phi
        )
    );

    // A population of sizes and velocities: the checks of collisionCase
    const word modelType
    (
        populationBalanceProperties.get<word>("populationBalanceModel")
    );

    if (modelType == "sizeVelocity")
    {
        const dictionary& coeffsDict =
            populationBalanceProperties.subDict(modelType + "Coeffs");

        const velocityQuadratureApproximation& quadrature =
            dynamic_cast<const PDFTransportModels::velocityPDFTransportModel&>
            (
                populationBalance()
            ).quadrature();

        label nFailed = checkMomentScales(mesh, quadrature, coeffsDict);

        nFailed +=
            checkCollisionStep
            (
                runTime, populationBalance(), quadrature, coeffsDict
            );

        if (nFailed > 0)
        {
            FatalErrorInFunction
                << nFailed << " checks of the scales and of the step of "
                << "collisions failed." << nl
                << exit(FatalError);
        }

        Info<< nl << "The scales and the step of collisions passed." << nl
            << endl;

        Info<< "End" << endl;

        return 0;
    }

    const label celli = 0;
    const label nMoments = 6;

    // The initial population of the case, of diameters of 10, 20 and
    // 40 um: its sizes are the diameters or, where the case gives the
    // density of the particles, the masses of the spheres
    const scalar pi = constant::mathematical::pi;
    const bool onMass = rhoParticles.valid();
    const scalar rhoP = onMass ? rhoParticles()[celli] : 0;

    const scalarList w({2.0e-11, 5.0e-11, 3.0e-11});
    scalarList x({1.0e-5, 2.0e-5, 4.0e-5});

    if (onMass)
    {
        forAll(x, i)
        {
            x[i] = rhoP*pi/6.0*pow3(x[i]);
        }
    }

    // The share of a particle of size y in the moment of order k is
    // c y^(k + q), its volume times y^k: pi/6 y^(k + 3) on a length and
    // y^(k + 1)/rho on a mass; the weight over y^q is the number density
    // times c
    const label q = onMass ? 1 : 3;

    auto shareSize = [&](const scalar y)
    {
        return onMass ? y : pow3(y);
    };

    const dictionary& coeffsDict =
        populationBalanceProperties.subDict("univariateCoeffs");

    // The rate the sizes grow at, where the case grows them
    const bool growth = coeffsDict.get<Switch>("growth");

    if (growth && onMass)
    {
        FatalErrorInFunction
            << "The sizes of growth are those of a diameter: a case on a "
            << "mass forms particles only." << nl
            << exit(FatalError);
    }

    word growthModel;
    scalar Cg = 0;

    if (growth)
    {
        const dictionary& growthDict = coeffsDict.subDict("growthModel");

        growthModel = growthDict.get<word>("growthModel");
        Cg = growthDict.get<scalar>("Cg");
    }

    // The rate particles form at, and the size they form with, where the
    // case forms them
    const bool nucleation = coeffsDict.get<Switch>("nucleation");

    scalar J = 0;
    scalar xNuclei = 0;

    if (nucleation)
    {
        const dictionary& nucleationDict =
            coeffsDict.subDict("nucleationModel");

        J = dimensionedScalar("nucleationRate", nucleationDict).value();
        xNuclei = dimensionedScalar("nucleationSize", nucleationDict).value();
    }

    // The size of a droplet at a time. A constant rate moves it by Cg t.
    // The non-linear evaporation of a length coordinate is the d-square
    // law, dx/dt = -Cg/(2 pi x), which takes x^2 down by Cg t / pi and
    // whose rate diverges as a droplet vanishes: a step that is a fair
    // one at the size a droplet starts at is far too long by the time it
    // has evaporated, which is what the controller is there to see.
    auto size = [&](const scalar x0, const scalar t)
    {
        if (!growth)
        {
            return x0;
        }

        return
            growthModel == "constant"
          ? x0 + Cg*t
          : sqrt
            (
                max(sqr(x0) - Cg*t/pi, scalar(0))
            );
    };

    auto momentName = [](const label k)
    {
        return IOobject::groupName
        (
            IOobject::groupName("moment", Foam::name(k)), "populationBalance"
        );
    };

    auto expected = [&](const label k, const scalar t)
    {
        scalar m = 0;

        forAll(w, i)
        {
            m += w[i]/shareSize(x[i])*pow(size(x[i], t), k + q);
        }

        // The weights are volume fractions, so the particles that formed
        // add their number times their volume times x^k
        m +=
            onMass
          ? J*t/rhoP*pow(xNuclei, k + 1)
          : J*t*pi/6.0*pow(xNuclei, k + 3);

        return m;
    };


    // * * * * * * * * * * * * * * * * The steps * * * * * * * * * * * * * //

    // Four lengths of step, none a multiple of another, cycled through, in
    // units of the step the case gives: a case whose source is stiff asks
    // for a longer one, which the solver is then to subdivide itself
    const scalar deltaT0 = runTime.deltaTValue();

    const scalarList deltaTs
    ({
        1.0*deltaT0, 1.7*deltaT0, 0.6*deltaT0, 1.3*deltaT0
    });

    const label nSteps = 40;

    Info<< "\nMoving the population over " << nSteps
        << " steps of four lengths, the longest " << deltaTs[1] << " s"
        << endl;

    for (label stepi = 0; stepi < nSteps; stepi++)
    {
        runTime.setDeltaT(deltaTs[stepi % deltaTs.size()]);
        runTime++;
        populationBalance->solve();
    }

    const scalar t = runTime.value();


    // * * * * * * * * * * * * * * * * The checks * * * * * * * * * * * * * //

    Info<< "\nThe moments after " << t << " s" << endl;

    // Constant growth leaves the moments polynomials in time of degree up
    // to eight, which the third-order scheme integrates to a truncation
    // error far below this; evaporation is met at this accuracy only by a
    // solver that subdivides the step it is given
    const scalar tolerance = 1.0e-7;

    label nFailed = 0;

    for (label k = 0; k < nMoments; k++)
    {
        const scalar computed =
            mesh.lookupObject<volScalarField>(momentName(k))[celli];

        const scalar reference = expected(k, t);
        const scalar start = expected(k, 0);

        // The change the population has undergone, as the fraction of the
        // moment it changed by: what a frozen cell would miss entirely
        const scalar growth = mag(reference - start)/mag(reference);
        const scalar error = mag(computed - reference)/mag(reference);

        Info<< "  moment " << k << ": " << computed
            << ", expected " << reference
            << " (grew by " << growth << ", error " << error << ")" << endl;

        if (!(error <= tolerance))
        {
            nFailed++;
        }
    }

    if (nFailed > 0)
    {
        FatalErrorInFunction
            << nFailed << " of " << nMoments << " moments were not "
            << "integrated to the growth the population underwent." << nl
            << exit(FatalError);
    }

    Info<< "\nEvery moment was integrated over every step." << nl << endl;

    Info<< "End" << endl;

    return 0;
}


// ************************************************************************* //
