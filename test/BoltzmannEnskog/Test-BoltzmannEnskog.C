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
    Test-BoltzmannEnskog

Description
    The first-order (Enskog) terms of the Boltzmann collision kernel, the
    collisional flux and the source in the gradients of the moments
    (Marchisio and Fox, 2013, section 6.5), on nodes set by the test on a
    line of cells graded along x between two planes of symmetry, every
    moment field the moment of the nodes of its cell unless stated:

    - rest: a state at rest, a node of no velocity among them, has the
      collisional pressure of its second-order moments on every face, the
      planes of symmetry included, 4 omega g0 n^2 sigma (Table 6.4), no
      flux of mass or of tangential momentum, and no first-order source.
    - uniform: a uniform state of arbitrary nodes has the collisional
      stress of its covariance through the inner faces,
      (4 omega/5) g0 n^2 (tr(sigma) + 2 sigma_11) and
      (8 omega/5) g0 n^2 sigma_1j; a plane of symmetry takes no tangential
      momentum and no energy.
    - normal: a uniform state of mean velocity U normal to the planes has
      through a plane the flux of normal momentum of the pairs of a node of
      the cell and one of its mirror image, summed over the nodes by the
      test, (4 omega/5) g0 n^2 (tr(sigma) + 2 sigma_11 + 6 U^2), plus the
      dissipation a |S| n U, which takes normal momentum out of the cell
      through both planes.
    - oneNode: one node collides with nothing: no flux and no source.
    - conserved: for arbitrary nodes in every cell the first-order source
      of mass and of momentum is nil, and for elastic collisions that of
      the energy; for inelastic ones it is not. The collisional flux of
      mass is that of its dissipation alone, -a_f |S| (n_N - n_O)/2 with
      a_f the larger of the speeds of the waves of the collisional flux of
      the two cells, and nil through the planes of symmetry.
    - dissipation: uniform nodes of no odd central moment under moment
      fields set apart from them and varying from cell to cell: through
      every inner face the flux of mass and of the moments (1 0 0),
      (2 0 0) and (1 1 0) is the pair flux of the nodes, with g0 of the
      linear face value of the volume fraction, plus the dissipation of the
      transported moments, -a |S| (M_N - M_O)/2.
    - gradient: two nodes U(x) +- s along x of weights n/2, with a
      velocity gradient a, have the first-order sources
      g0 (72 omega (7 - 5 omega)/35) n^2 s^2 a of the moment (2 0 0) and
      -g0 (72 omega^2/35) n^2 s^2 a of (0 2 0) and (0 0 2), which the
      gradients of the weights alone do not give, in every cell but the one
      against the plane at x = 1, which the linear velocity does not
      mirror into itself.
    - step: the Courant number of the collisional flux is a dt/dx of the
      smallest cell of the line.

    Each for a restitution coefficient of 1 and of 0.8. Run from the case
    directory. The case refusedReflective, a wall of restitution
    coefficient 0.9, has to stop with the refusal of the kernel.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "supportType.H"
#include "quadratureApproximations.H"
#include "velocityMomentAdvection.H"
#include "BoltzmannCollision.H"
#include "Random.H"

using namespace Foam;

typedef populationBalanceSubModels::collisionKernel collisionKernel;
typedef populationBalanceSubModels::collisionKernels::BoltzmannCollision
    BoltzmannCollision;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

label nChecks = 0;
label nFailed = 0;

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


//- Radial distribution function of the kernel, pinned to its numbers in
//  main
scalar g0(const scalar alpha)
{
    return collisionKernel::g0(alpha);
}


//- Speed of the waves of the collisional flux in the dense gas of pressure
//  alpha Theta Z, Z = 1 + 4 omega g0 alpha, and energy 3 Theta/2: the
//  square of the speed of the acoustic waves,
//  Theta (d(alpha Z)/dalpha + 2 Z^2/3), less that of the free transport,
//  5 Theta/3
scalar waveSpeed(const scalar alpha, const scalar Theta, const scalar omega)
{
    const scalar h = 1e-6*alpha;

    auto alphaZ = [&](const scalar a)
    {
        return a*(1.0 + 4.0*omega*g0(a)*a);
    };

    const scalar Z = alphaZ(alpha)/alpha;
    const scalar dalphaZ = (alphaZ(alpha + h) - alphaZ(alpha - h))/(2.0*h);

    return Foam::sqrt(Theta*(dalphaZ - 1.0 + 2.0*(sqr(Z) - 1.0)/3.0));
}


//- Moment of orders (i j k) of a set of nodes, sum_a w_a u_a^i v_a^j w_a^k
scalar nodeMoment
(
    const labelList& order,
    const scalarList& w,
    const List<vector>& u
)
{
    scalar moment = 0;

    forAll(w, a)
    {
        scalar psi = w[a];

        for (direction cmpt = 0; cmpt < vector::nComponents; cmpt++)
        {
            for (label k = 0; k < order[cmpt]; k++)
            {
                psi *= u[a][cmpt];
            }
        }

        moment += psi;
    }

    return moment;
}


//- Set the nodes of every cell, weights[celli][nodei] and velocities
//  likewise, the nodes beyond the ones given left without weight, and every
//  moment field to the moment of the nodes of its cell, its boundary by its
//  conditions
void setNodes
(
    velocityQuadratureApproximation& quadrature,
    const List<scalarList>& weights,
    const List<List<vector>>& velocities
)
{
    mappedPtrList<volVelocityNode>& nodes = quadrature.nodes();

    forAll(nodes, nodei)
    {
        volScalarField& w = nodes[nodei].weight();
        volVectorField& u = nodes[nodei].velocityAbscissae();

        forAll(w, celli)
        {
            const bool given = (nodei < weights[celli].size());

            w[celli] = given ? weights[celli][nodei] : scalar(0);
            u[celli] = given ? velocities[celli][nodei] : vector::zero;
        }

        w.correctBoundaryConditions();
        u.correctBoundaryConditions();
    }

    forAll(quadrature.moments(), mi)
    {
        volVelocityMoment& m = quadrature.moments()[mi];

        forAll(m, celli)
        {
            m[celli] =
                nodeMoment(m.cmptOrders(), weights[celli], velocities[celli]);
        }

        m.correctBoundaryConditions();
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    Info<< nl << "Radial distribution functions" << endl;
    {
        // Carnahan and Starling up to the freezing point, 0.49, then that
        // of Torquato, diverging at 0.64
        const scalar gF = (2.0 - 0.49)/(2.0*pow3(1.0 - 0.49));

        check(mag(g0(0.3) - 2.478134110787172) < 1e-12, "g0(0.3)");
        check(mag(g0(0.49) - gF) < 1e-12, "g0 at the freezing point");
        check
        (
            mag(g0(0.55) - gF*0.15/0.09) < 1e-12,
            "g0(0.55) above the freezing point"
        );
        check
        (
            mag(collisionKernel::dg0dAlpha(0.3) - 4.4/(2.0*pow4(0.7)))
          < 1e-12,
            "dg0/dalpha(0.3)"
        );
        check
        (
            mag(collisionKernel::dg0dAlpha(0.55) - gF*0.15/sqr(0.09))
          < 1e-10,
            "dg0/dalpha(0.55)"
        );

        // The pair distribution of one size, or of a pair of sizes equal to
        // the Sauter mean diameter, is g0; that of a pair larger than it is
        // above g0, by the excess of g0 over 1/(1 - alpha) scaled by the
        // diameter of the pair
        const scalar d = 1e-3;

        check
        (
            mag(collisionKernel::g0Pair(0.3, d, d, d) - g0(0.3)) < 1e-12,
            "g0Pair of one size"
        );
        check
        (
            mag
            (
                collisionKernel::g0Pair(0.3, d, 2.0*d, 2.0*d)
              - (1.0/0.7 + 2.0*(g0(0.3) - 1.0/0.7))
            ) < 1e-12,
            "g0Pair of a pair twice the Sauter diameter"
        );
    }

    velocityQuadratureApproximation quadrature
    (
        "particles",
        mesh,
        List<supportType>(3, supportType::R)
    );

    const labelListList& orders = quadrature.momentOrders();
    const label nCells = mesh.nCells();
    const label nNodes = quadrature.nodes().size();

    const dictionary& schemeDict
    (
        quadrature.subDict("momentAdvection")
    );

    autoPtr<velocityMomentAdvection> advection
    (
        velocityMomentAdvection::New
        (
            schemeDict,
            quadrature,
            List<supportType>(3, supportType::R)
        )
    );

    const labelList o000({0, 0, 0});
    const labelList o100({1, 0, 0});
    const labelList o010({0, 1, 0});
    const labelList o001({0, 0, 1});
    const labelList o200({2, 0, 0});
    const labelList o020({0, 2, 0});
    const labelList o002({0, 0, 2});
    const labelList o110({1, 1, 0});

    const surfaceVectorField& Sf = mesh.Sf();
    const volVectorField& centres = mesh.C();
    const surfaceVectorField& faceCentres = mesh.Cf();

    // Lengths of the cells along x, from their points
    scalarField dx(nCells);

    forAll(dx, celli)
    {
        const labelList& cellPoints = mesh.cellPoints()[celli];

        scalar xMin = GREAT;
        scalar xMax = -GREAT;

        forAll(cellPoints, pointi)
        {
            const scalar x = mesh.points()[cellPoints[pointi]].x();

            xMin = min(xMin, x);
            xMax = max(xMax, x);
        }

        dx[celli] = xMax - xMin;
    }

    const scalar dxMin = min(dx);

    Random rng(1234);

    // Largest of the flux of a moment over the area along x, relative to
    // an expected value, on the inner faces and on the patches
    auto innerError = [&]
    (
        const surfaceScalarField& phi,
        const scalar expected,
        const scalar scale
    )
    {
        scalar error = 0;

        forAll(phi, facei)
        {
            error = max(error, mag(phi[facei]/Sf[facei].x() - expected));
        }

        return error/scale;
    };

    auto patchError = [&]
    (
        const surfaceScalarField& phi,
        const scalar expected,
        const scalar scale
    )
    {
        scalar error = 0;

        forAll(phi.boundaryField(), patchi)
        {
            const scalarField& pPhi = phi.boundaryField()[patchi];
            const vectorField& pSf = Sf.boundaryField()[patchi];

            forAll(pPhi, i)
            {
                error = max(error, mag(pPhi[i]/pSf[i].x() - expected));
            }
        }

        return error/scale;
    };

    // Largest of a source over the cells from first to last
    auto cellMax = [&]
    (
        const volScalarField& C,
        const label first,
        const label last
    )
    {
        scalar value = 0;

        for (label celli = first; celli <= last; celli++)
        {
            value = max(value, mag(C[celli]));
        }

        return value;
    };

    // Random velocity in the cube [-1/2, 1/2]^3
    auto randomVelocity = [&]()
    {
        const scalar ux = rng.sample01<scalar>() - 0.5;
        const scalar uy = rng.sample01<scalar>() - 0.5;
        const scalar uz = rng.sample01<scalar>() - 0.5;

        return vector(ux, uy, uz);
    };

    const scalarList restitution({1.0, 0.8});

    {
        for (const scalar e : restitution)
        {
            Info<< nl << "e = " << e << nl << endl;

            const scalar omega = 0.5*(1.0 + e);

            dictionary kernelDict;
            kernelDict.add("collisionKernel", "Boltzmann");
            kernelDict.add("e", e);
            kernelDict.add("d", 1e-3);
            kernelDict.add("rho", 2000.0);
            kernelDict.add("Enskog", true);

            autoPtr<collisionKernel> kernelPtr
            (
                collisionKernel::New(kernelDict, mesh, quadrature)
            );

            BoltzmannCollision& kernel =
                refCast<BoltzmannCollision>(kernelPtr());

            auto update = [&]()
            {
                advection().update();
                kernel.updateSpatialTerms(advection());
            };


            // rest

            {
                Info<< "  rest" << endl;

                const scalar s = 0.7;
                const scalar w0 = 0.1;
                const scalar w1 = 0.03;

                scalarList w({w0, w1, w1, w1, w1, w1, w1});
                List<vector> u
                ({
                    vector::zero,
                    vector(s, 0, 0), vector(-s, 0, 0),
                    vector(0, s, 0), vector(0, -s, 0),
                    vector(0, 0, s), vector(0, 0, -s)
                });

                setNodes
                (
                    quadrature,
                    List<scalarList>(nCells, w),
                    List<List<vector>>(nCells, u)
                );

                update();

                const scalar n = w0 + 6.0*w1;
                const scalar sigma = 2.0*w1*sqr(s)/n;
                const scalar p = 4.0*omega*g0(n)*sqr(n)*sigma;

                const surfaceScalarField& phi100 = kernel.collisionalFlux(o100);

                check
                (
                    innerError(phi100, p, p) < 1e-12,
                    "collisional pressure on the inner faces"
                );

                check
                (
                    patchError(phi100, p, p) < 1e-12,
                    "collisional pressure on the planes of symmetry"
                );

                check
                (
                    innerError(kernel.collisionalFlux(o000), 0, p) < 1e-12
                 && patchError(kernel.collisionalFlux(o000), 0, p) < 1e-12
                 && innerError(kernel.collisionalFlux(o010), 0, p) < 1e-12
                 && patchError(kernel.collisionalFlux(o010), 0, p) < 1e-12
                 && innerError(kernel.collisionalFlux(o001), 0, p) < 1e-12
                 && patchError(kernel.collisionalFlux(o001), 0, p) < 1e-12,
                    "no flux of mass or of tangential momentum"
                );

                scalar source = 0;

                forAll(orders, mi)
                {
                    source = max
                    (
                        source,
                        cellMax
                        (
                            kernel.firstOrderSource(orders[mi]),
                            0,
                            nCells - 1
                        )
                    );
                }

                check(source < 1e-12*p/dxMin, "no first-order source");
            }


            // uniform

            {
                Info<< "  uniform" << endl;

                const label nSet = 6;
                scalarList w(nSet);
                List<vector> u(nSet);

                scalar n = 0;
                vector mean(Zero);

                forAll(w, a)
                {
                    w[a] = 0.02 + 0.03*rng.sample01<scalar>();
                    u[a] = randomVelocity();

                    n += w[a];
                    mean += w[a]*u[a];
                }

                mean /= n;

                symmTensor sigma(Zero);

                forAll(w, a)
                {
                    sigma += w[a]*sqr(u[a] - mean)/n;
                }

                setNodes
                (
                    quadrature,
                    List<scalarList>(nCells, w),
                    List<List<vector>>(nCells, u)
                );

                update();

                const scalar c = omega*g0(n)*sqr(n)/5.0;
                const scalar p = 4.0*c*(tr(sigma) + 2.0*sigma.xx());

                check
                (
                    innerError(kernel.collisionalFlux(o100), p, p) < 1e-12
                 && innerError
                    (
                        kernel.collisionalFlux(o010), 8.0*c*sigma.xy(), p
                    ) < 1e-12
                 && innerError
                    (
                        kernel.collisionalFlux(o001), 8.0*c*sigma.xz(), p
                    ) < 1e-12
                 && innerError(kernel.collisionalFlux(o000), 0, p) < 1e-12,
                    "collisional stress of the covariance on the inner faces"
                );

                surfaceScalarField energyFlux
                (
                    "energyFlux",
                    kernel.collisionalFlux(o200)
                  + kernel.collisionalFlux(o020)
                  + kernel.collisionalFlux(o002)
                );

                check
                (
                    patchError(kernel.collisionalFlux(o000), 0, p) < 1e-12
                 && patchError(kernel.collisionalFlux(o010), 0, p) < 1e-12
                 && patchError(kernel.collisionalFlux(o001), 0, p) < 1e-12
                 && patchError(energyFlux, 0, p) < 1e-12,
                    "no mass, tangential momentum or energy through a plane "
                    "of symmetry"
                );

                scalar source = 0;

                forAll(orders, mi)
                {
                    source = max
                    (
                        source,
                        cellMax
                        (
                            kernel.firstOrderSource(orders[mi]),
                            1,
                            nCells - 2
                        )
                    );
                }

                check
                (
                    source < 1e-12*p/dxMin,
                    "no first-order source away from the planes"
                );
            }


            // normal

            {
                Info<< "  normal" << endl;

                // Arbitrary nodes moved to the mean velocity (U 0 0)
                const scalar U = 0.4;
                const label nSet = 6;

                scalarList w(nSet);
                List<vector> u(nSet);

                scalar n = 0;
                vector mean(Zero);

                forAll(w, a)
                {
                    w[a] = 0.02 + 0.03*rng.sample01<scalar>();
                    u[a] = randomVelocity();

                    n += w[a];
                    mean += w[a]*u[a];
                }

                mean /= n;

                scalar Theta = 0;

                forAll(u, a)
                {
                    u[a] += vector(U, 0, 0) - mean;
                    Theta += w[a]*magSqr(u[a] - vector(U, 0, 0))/(3.0*n);
                }

                setNodes
                (
                    quadrature,
                    List<scalarList>(nCells, w),
                    List<List<vector>>(nCells, u)
                );

                update();

                // Through a plane of normal x the pairs of a node of the cell
                // and a node of its mirror image, of velocity
                // (-v_x, v_y, v_z), carry the flux of (1 0 0) along x
                //     (3 g0/2) (sum_{a in O, b in M} + sum_{a in M, b in O})
                //     n_a n_b I(x)_100(v_a - v_b),
                // I(x)_100 = (2 omega/15) (g^2 + 2 g_x^2), g0 that of the
                // cell; for nodes of mean (U 0 0) and covariance sigma it is
                // (4 omega/5) g0 n^2 (tr(sigma) + 2 sigma_xx + 6 U^2)
                auto Ix100 = [&](const vector& g)
                {
                    return 2.0*omega/15.0*(magSqr(g) + 2.0*sqr(g.x()));
                };

                auto mirror = [](const vector& v)
                {
                    return vector(-v.x(), v.y(), v.z());
                };

                scalar pairSum = 0;

                forAll(w, a)
                {
                    forAll(w, b)
                    {
                        pairSum += w[a]*w[b]*Ix100(u[a] - mirror(u[b]));
                        pairSum += w[a]*w[b]*Ix100(mirror(u[a]) - u[b]);
                    }
                }

                const scalar P = 1.5*g0(n)*pairSum;

                // The other side of the plane holds the mirrored nodes, of
                // moment (1 0 0) -n U, so that the dissipation
                // -(1/2) a |S| (M_N - M_O) is a |S| n U on either plane
                const scalar a = waveSpeed(n, Theta, omega);

                const surfaceScalarField& phi100 = kernel.collisionalFlux(o100);

                scalar error = 0;
                scalar scale = 0;
                label nPlaneFaces = 0;

                for (const word patchName : {"left", "right"})
                {
                    const label patchi =
                        mesh.boundaryMesh().findPatchID(patchName);

                    const scalarField& pPhi = phi100.boundaryField()[patchi];
                    const vectorField& pSf = Sf.boundaryField()[patchi];

                    forAll(pPhi, i)
                    {
                        const scalar pair = P*pSf[i].x();
                        const scalar dissipation = a*mag(pSf[i])*n*U;

                        error =
                            max(error, mag(pPhi[i] - pair - dissipation));

                        scale = max(scale, mag(pair) + mag(dissipation));

                        nPlaneFaces++;
                    }
                }

                // To the error of the derivative of the wave speed by finite
                // differences
                check
                (
                    nPlaneFaces == 2 && scale > SMALL && error < 1e-8*scale,
                    "flux of normal momentum through the planes of symmetry: "
                    "the pairs with the mirror image and the dissipation"
                );
            }


            // oneNode

            {
                Info<< "  oneNode" << endl;

                setNodes
                (
                    quadrature,
                    List<scalarList>(nCells, scalarList(1, 0.2)),
                    List<List<vector>>
                    (
                        nCells,
                        List<vector>(1, vector(1, 0.5, -0.3))
                    )
                );

                update();

                scalar flux = 0;
                scalar source = 0;

                forAll(orders, mi)
                {
                    flux = max
                    (
                        flux,
                        innerError(kernel.collisionalFlux(orders[mi]), 0, 1)
                    );

                    source = max
                    (
                        source,
                        cellMax
                        (
                            kernel.firstOrderSource(orders[mi]),
                            1,
                            nCells - 2
                        )
                    );
                }

                check
                (
                    flux < 1e-14 && source < 1e-14,
                    "no flux and no source of one node"
                );
            }


            // conserved

            {
                Info<< "  conserved" << endl;

                const label nSet = min(label(5), nNodes);

                List<scalarList> w(nCells, scalarList(nSet));
                List<List<vector>> u(nCells, List<vector>(nSet));

                forAll(w, celli)
                {
                    forAll(w[celli], a)
                    {
                        w[celli][a] = 0.01 + 0.04*rng.sample01<scalar>();
                        u[celli][a] = randomVelocity();
                    }
                }

                setNodes(quadrature, w, u);

                update();

                const volScalarField energySource
                (
                    "energySource",
                    kernel.firstOrderSource(o200)
                  + kernel.firstOrderSource(o020)
                  + kernel.firstOrderSource(o002)
                );

                const scalar scale =
                    cellMax(kernel.firstOrderSource(o200), 0, nCells - 1);

                check
                (
                    scale > SMALL
                 && cellMax(kernel.firstOrderSource(o000), 0, nCells - 1)
                  < 1e-12*scale
                 && cellMax(kernel.firstOrderSource(o100), 0, nCells - 1)
                  < 1e-12*scale
                 && cellMax(kernel.firstOrderSource(o010), 0, nCells - 1)
                  < 1e-12*scale
                 && cellMax(kernel.firstOrderSource(o001), 0, nCells - 1)
                  < 1e-12*scale,
                    "no first-order source of mass or of momentum"
                );

                const scalar energy =
                    cellMax(energySource, 0, nCells - 1)/scale;

                if (e == 1)
                {
                    check
                    (
                        energy < 1e-12,
                        "no first-order source of energy, elastic"
                    );
                }
                else
                {
                    check
                    (
                        energy > 1e-6,
                        "a first-order source of energy, inelastic"
                    );
                }

                // The flux of mass is that of the dissipation: the wave
                // speed of every cell from its nodes
                scalarField a(nCells);
                scalarField n(nCells, Zero);

                forAll(a, celli)
                {
                    vector U(Zero);

                    forAll(w[celli], nodei)
                    {
                        n[celli] += w[celli][nodei];
                        U += w[celli][nodei]*u[celli][nodei];
                    }

                    U /= n[celli];

                    scalar Theta = 0;

                    forAll(w[celli], nodei)
                    {
                        Theta +=
                            w[celli][nodei]*magSqr(u[celli][nodei] - U)
                           /(3.0*n[celli]);
                    }

                    a[celli] = waveSpeed(n[celli], Theta, omega);
                }

                const surfaceScalarField& phi000 =
                    kernel.collisionalFlux(o000);

                scalar massError = 0;
                scalar massScale = 0;

                forAll(phi000, facei)
                {
                    const label own = mesh.owner()[facei];
                    const label nei = mesh.neighbour()[facei];

                    const scalar expected =
                       -0.5*max(a[own], a[nei])*mag(Sf[facei])
                       *(n[nei] - n[own]);

                    massError = max(massError, mag(phi000[facei] - expected));
                    massScale = max(massScale, mag(expected));
                }

                check
                (
                    massScale > SMALL && massError < 1e-8*massScale,
                    "collisional flux of mass that of the dissipation"
                );

                check
                (
                    patchError(phi000, 0, scale*dxMin) < 1e-12,
                    "no flux of mass through the planes of symmetry"
                );
            }


            // dissipation

            {
                Info<< "  dissipation" << endl;

                // Uniform nodes U +- c_k of equal weights and a node at U: no
                // odd central moment, so that the pair flux of a moment of
                // order two is the collisional stress P carried by U,
                // G_200 = 2 U_x P_xx and G_110 = U_x P_xy + U_y P_xx
                const vector U(0.3, -0.2, 0.1);
                const label nPairs = 3;

                scalarList w(2*nPairs + 1);
                List<vector> u(2*nPairs + 1);

                w[0] = 0.04;
                u[0] = U;

                for (label k = 0; k < nPairs; k++)
                {
                    const vector c(randomVelocity());

                    w[2*k + 1] = 0.02 + 0.03*rng.sample01<scalar>();
                    w[2*k + 2] = w[2*k + 1];
                    u[2*k + 1] = U + c;
                    u[2*k + 2] = U - c;
                }

                const scalar n = sum(w);

                symmTensor sigma(Zero);

                forAll(w, a)
                {
                    sigma += w[a]*sqr(u[a] - U)/n;
                }

                setNodes
                (
                    quadrature,
                    List<scalarList>(nCells, w),
                    List<List<vector>>(nCells, u)
                );

                // The moment fields, the volume fraction among them, set
                // apart from the nodes and varying from cell to cell: the
                // dissipation reads the transported moments, the pair flux
                // the nodes and the volume fraction
                forAll(quadrature.moments(), mi)
                {
                    volVelocityMoment& m = quadrature.moments()[mi];

                    forAll(m, celli)
                    {
                        m[celli] =
                            m[celli]*(0.6 + 0.8*rng.sample01<scalar>())
                          + 0.01*(rng.sample01<scalar>() - 0.5);
                    }

                    m.correctBoundaryConditions();
                }

                update();

                const scalar a = waveSpeed(n, tr(sigma)/3.0, omega);

                const volScalarField& M0 = quadrature.moments()(o000);

                const List<labelList> checked({o000, o100, o200, o110});

                forAll(checked, ci)
                {
                    const volScalarField& M = quadrature.moments()(checked[ci]);

                    const surfaceScalarField& phi =
                        kernel.collisionalFlux(checked[ci]);

                    scalar error = 0;
                    scalar scale = 0;

                    forAll(phi, facei)
                    {
                        const label own = mesh.owner()[facei];
                        const label nei = mesh.neighbour()[facei];

                        // Volume fraction of the face, linear between the
                        // centres of the cells
                        const scalar xO = centres[own].x();
                        const scalar xN = centres[nei].x();
                        const scalar xf = faceCentres[facei].x();

                        const scalar alphaf =
                            ((xN - xf)*M0[own] + (xf - xO)*M0[nei])/(xN - xO);

                        const scalar c = omega*g0(alphaf)*sqr(n)/5.0;
                        const scalar Pxx = 4.0*c*(tr(sigma) + 2.0*sigma.xx());
                        const scalar Pxy = 8.0*c*sigma.xy();

                        const scalarList G
                        ({
                            0,
                            Pxx,
                            2.0*U.x()*Pxx,
                            U.x()*Pxy + U.y()*Pxx
                        });

                        const scalar pair = G[ci]*Sf[facei].x();

                        const scalar dissipation =
                           -0.5*a*mag(Sf[facei])*(M[nei] - M[own]);

                        error =
                            max(error, mag(phi[facei] - pair - dissipation));

                        scale = max(scale, mag(pair) + mag(dissipation));
                    }

                    // To the error of the derivative of the wave speed by
                    // finite differences
                    OStringStream what;
                    what<< "flux of (" << checked[ci][0] << " "
                        << checked[ci][1] << " " << checked[ci][2]
                        << ") through the inner faces: the pair flux of the "
                        << "nodes and the dissipation of the moments";

                    check
                    (
                        scale > SMALL && error < 1e-8*scale,
                        what.str()
                    );
                }
            }


            // gradient

            {
                Info<< "  gradient" << endl;

                const scalar n = 0.3;
                const scalar s = 1.0;
                const scalar a = 1e-3;

                List<scalarList> w(nCells, scalarList(2, 0.5*n));
                List<List<vector>> u(nCells, List<vector>(2));

                forAll(u, celli)
                {
                    const scalar U = a*centres[celli].x();

                    u[celli][0] = vector(U + s, 0, 0);
                    u[celli][1] = vector(U - s, 0, 0);
                }

                setNodes(quadrature, w, u);

                update();

                const scalar c = g0(n)*72.0*omega/35.0*sqr(n)*sqr(s)*a;
                const scalar C200 = c*(7.0 - 5.0*omega);
                const scalar C0x0 = -c*omega;

                scalar error = 0;

                for (label celli = 0; celli < nCells - 1; celli++)
                {
                    error = max
                    (
                        error,
                        mag(kernel.firstOrderSource(o200)[celli] - C200)
                    );

                    error = max
                    (
                        error,
                        mag(kernel.firstOrderSource(o020)[celli] - C0x0)
                    );

                    error = max
                    (
                        error,
                        mag(kernel.firstOrderSource(o002)[celli] - C0x0)
                    );
                }

                // The plane at x = 0 mirrors U = a x into itself, and the
                // cell against it is checked too. The pair sums are cubic in
                // the velocities and their gradient is taken on linear face
                // values: a relative error of order (a dx/s)^2, 2.5e-9 on
                // this mesh; with the weights of the two cells of a face
                // exchanged it is 5e-3 inside and 5e-2 against the plane
                check
                (
                    error < 1e-6*mag(C200),
                    "first-order sources of the second-order moments in a "
                    "velocity gradient"
                );

                // The largest over the cells of sum_f (1/2) a |S_f| dt/V, a
                // dt/dx of the smallest cell on a line
                const scalar Co =
                    waveSpeed(n, sqr(s)/3.0, omega)
                   *runTime.deltaTValue()/dxMin;

                check
                (
                    mag(kernel.CoNum() - Co) < 1e-8*Co,
                    "Courant number of the collisional flux"
                );
            }
        }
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
