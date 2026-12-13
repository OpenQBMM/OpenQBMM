/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2015-2018 by Alberto Passalacqua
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

\*---------------------------------------------------------------------------*/

#include "BoltzmannCollision.H"
#include "constants.H"
#include "velocityMomentAdvection.H"
#include "reflectiveFvQuadraturePatch.H"
#include "symmetryFvQuadraturePatch.H"
#include "firstOrderKineticVelocityAdvection.H"
#include "emptyFvPatch.H"
#include "cyclicFvPatch.H"
#include "processorFvPatch.H"
#include "processorCyclicFvPatch.H"
#include "linear.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace collisionKernels
{
    defineTypeNameAndDebug(BoltzmannCollision, 0);

    addToRunTimeSelectionTable
    (
        collisionKernel,
        BoltzmannCollision,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * * //

void
Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision::updateI
(
    const vector& u1,
    const vector& u2,
    const scalar omega,
    const bool zeroOrder,
    const bool firstOrder
)
{
    // Store powers of velocities to reduce evaluations
    vector g = u1 - u2;
    scalarList omegaPow(6, omega);
    vectorList gPow(6, g);
    scalar gMagSqr(magSqr(g));
    vectorList vPow(6, u1);

    forAll(gPow, powi)
    {
        omegaPow[powi] = pow(omega, powi);
        for (label cmpt = 0; cmpt < 3; cmpt++)
        {
            gPow[powi][cmpt] = pow(g[cmpt], powi);
            vPow[powi][cmpt] = pow(u1[cmpt], powi);
        }
    }

    // Update coefficients for zero order terms
    if (zeroOrder)
    {
        forAllIter(List<momentFunction>, coefficientFunctions_, iter)
        {
            (*iter)(Is_, omegaPow, gPow, gMagSqr, vPow);
        }
    }

    // Update first order (Enskog) terms
    if (firstOrder)
    {
        forAll(enskogFunctions_, cmpt)
        {
            forAllIter(List<momentFunction>, enskogFunctions_[cmpt], iter)
            {
                (*iter)(I1s_[cmpt], omegaPow, gPow, gMagSqr, vPow);
            }
        }
    }
}


Foam::scalar
Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision
::waveSpeed
(
    const scalar alpha,
    const scalar Theta
) const
{
    // With Z = 1 + 4 omega g0 alpha and the energy (nD/2) Theta of nD
    // velocity components, the acoustic waves of the dense gas have
    // c^2 = Theta (d(alpha Z)/dalpha + 2 Z^2/nD), of which
    // (1 + 2/nD) Theta is the share of the free transport, which its own
    // flux carries, and the rest that of the collisional flux. It vanishes
    // with g0 alpha
    const scalar g = g0(alpha);

    const scalar dg0 = dg0dAlpha(alpha);
    const scalar Z = 1.0 + 4.0*omega_*g*alpha;

    const scalar dalphaZ =
        1.0 + 8.0*omega_*alpha*g + 4.0*omega_*sqr(alpha)*dg0;

    return sqrt
    (
        max(Theta, scalar(0))
       *(dalphaZ - 1.0 + 2.0*(sqr(Z) - 1.0)/nDimensions_)
    );
}


Foam::scalar
Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision
::nodeMoment
(
    const label momenti,
    const scalarList& w,
    const List<vector>& u
) const
{
    const labelList& momentOrder = momentOrders_[momenti];

    scalar moment = 0;

    forAll(w, a)
    {
        scalar psi = w[a];

        forAll(velocityIndexes_, cmpt)
        {
            psi *= pow(u[a][cmpt], momentOrder[velocityIndexes_[cmpt]]);
        }

        moment += psi;
    }

    return moment;
}


void
Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision
::addPairSum
(
    const scalarList& wA,
    const List<vector>& uA,
    const scalarList& wB,
    const List<vector>& uB,
    const vector& S,
    const scalar factor,
    scalarList& sum
)
{
    forAll(wA, a)
    {
        if (wA[a] <= 0)
        {
            continue;
        }

        forAll(wB, b)
        {
            if (wB[b] <= 0)
            {
                continue;
            }

            updateI(uA[a], uB[b], omega_, false, true);

            const scalar coeff = factor*wA[a]*wB[b];

            forAll(sum, momenti)
            {
                const label orderi = velocityOrderIndex_[momenti];

                scalar IS = 0;

                forAll(I1s_, m)
                {
                    IS += I1s_[m][orderi]*S[m];
                }

                sum[momenti] += coeff*IS;
            }
        }
    }
}


void
Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision
::faceFlux
(
    const scalarList& wOwn,
    const List<vector>& uOwn,
    const scalarList& wNei,
    const List<vector>& uNei,
    const vector& S,
    scalarList& flux
)
{
    // The pairs of particles in contact through the face are those of a
    // particle of one side and one of the other
    addPairSum(wOwn, uOwn, wNei, uNei, S, 0.5, flux);
    addPairSum(wNei, uNei, wOwn, uOwn, S, 0.5, flux);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision
::BoltzmannCollision
(
    const dictionary& dict,
    const fvMesh& mesh,
    const velocityQuadratureApproximation& quadrature
)
:
    collisionKernel(dict, mesh, quadrature),
    e_(readScalar(dict.lookup("e"))),
    omega_((1.0 + e_)*0.5),
    Enskog_(dict.lookupOrDefault("Enskog", false)),
    scalarIndexes_(quadrature.nodes()[0].scalarIndexes()),
    Is_(velocityMomentOrders_.size(), velocityMomentOrders_, Zero),
    I1s_(velocityIndexes_.size()),
    Cs_(momentOrders_.size(), momentOrders_),
    velocityOrderIndex_(momentOrders_.size(), 0),
    phiGs_(momentOrders_.size(), momentOrders_),
    C1s_(momentOrders_.size(), momentOrders_),
    spatialTermsTimeIndex_(-1)
{
    implicit_ = false;
    forAll(Cs_, mi)
    {
        const labelList& momentOrder = momentOrders_[mi];
        Cs_.set
        (
            momentOrder,
            new volScalarField
            (
                IOobject
                (
                    "collisionalSource."
                  + mappedList<scalar>::listToWord(momentOrder),
                    mesh_.time().timeName(),
                    mesh_
                ),
                mesh_,
                dimensionedScalar
                (
                    "zero",
                    quadrature.moments()[mi].dimensions()/dimTime,
                    Zero
                )
            )
        );
    }

    if (Enskog_)
    {
        // The first-order terms are those of a monodisperse system of one
        // velocity distribution
        if (sizeIndex_ != -1 || scalarIndexes_.size())
        {
            FatalIOErrorInFunction(dict)
                << "The first-order terms of the Boltzmann collision "
                << "integral (Enskog on) are available for a monodisperse "
                << "system with no internal coordinate other than the "
                << "velocity." << exit(FatalIOError);
        }

        // One list of functions for each component of the velocity
        enskogFunctions_.setSize(velocityIndexes_.size());

        forAll(velocityIndexes_, cmpt)
        {
            I1s_.set
            (
                cmpt,
                new mappedScalarList
                (
                    velocityMomentOrders_.size(),
                    velocityMomentOrders_,
                    Zero
                )
            );
        }

        forAll(momentOrders_, mi)
        {
            const labelList& momentOrder = momentOrders_[mi];

            phiGs_.set
            (
                mi,
                new surfaceScalarField
                (
                    IOobject
                    (
                        IOobject::groupName
                        (
                            IOobject::groupName
                            (
                                "collisionalFlux",
                                mappedScalarList::listToWord(momentOrder)
                            ),
                            quadrature_.moments()[0].group()
                        ),
                        mesh.time().timeName(),
                        mesh
                    ),
                    mesh,
                    dimensionedScalar
                    (
                        "zero",
                        quadrature_.moments()[mi].dimensions()
                       *dimVelocity*dimArea,
                        Zero
                    )
                )
            );

            C1s_.set
            (
                mi,
                new volScalarField
                (
                    IOobject
                    (
                        IOobject::groupName
                        (
                            IOobject::groupName
                            (
                                "collisionalSource1",
                                mappedScalarList::listToWord(momentOrder)
                            ),
                            quadrature_.moments()[0].group()
                        ),
                        mesh.time().timeName(),
                        mesh
                    ),
                    mesh,
                    dimensionedScalar
                    (
                        "zero",
                        quadrature_.moments()[mi].dimensions()/dimTime,
                        Zero
                    )
                )
            );
        }
    }

    //- Check if moments exist and add coefficient functions
    mappedLabelList map(velocityMomentOrders_.size(), velocityMomentOrders_, 0);

    addIFunction1(map, 0)

    addIFunction3(map, 0,0,1)
    addIFunction2(map, 0,1)
    addIFunction1(map, 1)

    addIFunction3(map, 0,0,2)
    addIFunction3(map, 0,1,1)
    addIFunction2(map, 0,2)
    addIFunction3(map, 1,0,1)
    addIFunction2(map, 1,1)
    addIFunction1(map, 2)

    addIFunction3(map, 0,0,3)
    addIFunction3(map, 0,1,2)
    addIFunction3(map, 0,2,1)
    addIFunction2(map, 0,3)
    addIFunction3(map, 1,0,2)
    addIFunction3(map, 1,1,1)
    addIFunction2(map, 1,2)
    addIFunction3(map, 2,0,1)
    addIFunction2(map, 2,1)
    addIFunction1(map, 3)
//
    addIFunction3(map, 0,0,4)
//     addIFunction3(map, 0,1,3)
//     addIFunction3(map, 0,2,2)
//     addIFunction3(map, 0,3,1)
    addIFunction2(map, 0,4)
//     addIFunction3(map, 1,0,3)
//     addIFunction2(map, 1,3)
//     addIFunction3(map, 2,0,2)
//     addIFunction2(map, 2,2)
//     addIFunction3(map, 3,0,1)
//     addIFunction2(map, 3,1)
    addIFunction1(map, 4)
//
//     addIFunction3(map, 0,0,5)
//     addIFunction3(map, 0,1,4)
//     addIFunction3(map, 0,2,3)
//     addIFunction3(map, 0,3,2)
//     addIFunction3(map, 0,4,1)
//     addIFunction2(map, 0,5)
//     addIFunction3(map, 1,0,4)
//     addIFunction2(map, 1,4)
//     addIFunction3(map, 2,0,3)
//     addIFunction2(map, 2,3)
//     addIFunction3(map, 3,0,2)
//     addIFunction2(map, 3,2)
//     addIFunction3(map, 4,0,1)
//     addIFunction2(map, 4,1)
//     addIFunction1(map, 5)
//
//     addIFunction3(map, 0,1,5)
//     addIFunction3(map, 0,2,4)
//     addIFunction3(map, 0,4,2)
//     addIFunction3(map, 0,5,1)
//     addIFunction3(map, 1,0,5)
//     addIFunction2(map, 1,5)
//     addIFunction3(map, 2,0,4)
//     addIFunction2(map, 2,4)
//     addIFunction3(map, 4,0,2)
//     addIFunction2(map, 4,2)
//     addIFunction3(map, 5,0,1)
//     addIFunction2(map, 5,1)
//
//     addIFunction3(map, 0,2,5)
//     addIFunction3(map, 0,5,1)
//     addIFunction3(map, 2,0,5)
//     addIFunction2(map, 2,5)
//     addIFunction3(map, 5,0,2)
//     addIFunction2(map, 5,2)

    forAll(momentOrders_, mi)
    {
        labelList vMomentOrder(velocityIndexes_.size(), 0);

        forAll(velocityIndexes_, cmpt)
        {
            vMomentOrder[cmpt] = momentOrders_[mi][velocityIndexes_[cmpt]];
        }

        forAll(velocityMomentOrders_, vmi)
        {
            if (velocityMomentOrders_[vmi] == vMomentOrder)
            {
                velocityOrderIndex_[mi] = vmi;
            }
        }
    }

    // A velocity moment left unmarked has no coefficient function, and the
    // kernel would give it no source
    labelListList missingOrders;

    forAll(map, mi)
    {
        if (map[mi] == 0)
        {
            missingOrders.append(velocityMomentOrders_[mi]);
        }
    }

    if (missingOrders.size())
    {
        FatalIOErrorInFunction(dict)
            << "The Boltzmann collision kernel has no coefficients for the "
            << "velocity moments of orders" << nl;

        forAll(missingOrders, mi)
        {
            FatalIOError
                << "        " << missingOrders[mi] << nl;
        }

        FatalIOError
            << "    of the moment set." << nl
            << "    Its coefficients cover the orders up to three, and "
            << "(4 0 0), (0 4 0) and (0 0 4)." << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision
::~BoltzmannCollision()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision
::updateCells
(
    const label celli
)
{
    forAll(Cs_, momenti)
    {
        Cs_[momenti][celli] = Zero;
    }

    const scalar alpha = quadrature_.moments()(0)[celli];

    // Monodisperse case
    if (sizeIndex_ == -1)
    {
        const scalar g0c = g0(alpha);

        forAll(quadrature_.nodes(), nodei)
        {
            const volVelocityNode& node1 = quadrature_.nodes()[nodei];

            forAll(quadrature_.nodes(), nodej)
            {
                const volVelocityNode& node2 = quadrature_.nodes()[nodej];
                updateI
                (
                    node1.velocityAbscissae()[celli],
                    node2.velocityAbscissae()[celli],
                    omega_,
                    true,
                    false
                );

                forAll(Cs_, momenti)
                {
                    const labelList& momentOrder = momentOrders_[momenti];
                    labelList vMomentOrder(velocityIndexes_.size(), 0);

                    forAll(velocityIndexes_, cmpt)
                    {
                        vMomentOrder[cmpt] = 
                            momentOrder[velocityIndexes_[cmpt]];
                    }

                    //- Zero order source term
                    scalar cSource =
                        6.0*g0c/dp_()[celli]
                       *node1.weight()[celli]
                       *node2.weight()[celli]
                       *mag
                        (
                            node1.velocityAbscissae()[celli]
                          - node2.velocityAbscissae()[celli]
                        )
                       *Is_(vMomentOrder);

                    // Integrate over non-velocity components
                    forAll(scalarIndexes_, cmpt)
                    {
                        scalar absCmpt =
                            pow
                            (
                                node1.abscissae()[scalarIndexes_[cmpt]][celli],
                                momentOrder[scalarIndexes_[cmpt]]
                            );

                        cSource *= absCmpt;
                    }

                    Cs_[momenti][celli] += cSource;
                }
            }
        }

        return;
    }

    // Polydisperse case. The radial distribution of a pair is that of
    // Santos et al., on the Sauter mean diameter of all the nodes of the
    // cell, of every size and velocity, that carry particles, as in BGK:
    // the diameter of a node of residual weight collapses on minD, and
    // would weigh on the sum through 1/d. The weight of a node is its
    // volume fraction, so that the diameter is sum_k w_k/sum_k (w_k/d_k).
    scalar sumW = 0;
    scalar sumWByD = 0;

    forAll(quadrature_.nodes(), nodei)
    {
        const scalar w = quadrature_.nodes()[nodei].weight()[celli];

        if (w > minM0_)
        {
            sumW += w;
            sumWByD += w/d(nodeIndexes_[nodei][sizeIndex_], celli);
        }
    }

    if (sumWByD <= 0)
    {
        return;
    }

    const scalar d32 = sumW/sumWByD;

    forAll(quadrature_.nodes(), nodei)
    {
        const label sizei = nodeIndexes_[nodei][sizeIndex_];
        const volVelocityNode& node1 = quadrature_.nodes()[nodei];
        scalar d1 = d(sizei, celli);
        scalar V1 = Foam::constant::mathematical::pi/6.0*pow3(d1);
        scalar mass1 = V1*rhos_[sizei];

        forAll(quadrature_.nodes(), nodej)
        {
            const label sizej = nodeIndexes_[nodej][sizeIndex_];
            const volVelocityNode& node2 = quadrature_.nodes()[nodej];
            scalar d2 = d(sizej, celli);
            scalar V2 = Foam::constant::mathematical::pi/6.0*pow3(d2);
            scalar mass2 = V2*rhos_[sizej];

            scalar d12 = (d1 + d2)*0.5;
            scalar XiSqr = sqr(d12/d2);
            scalar omega = mass2*(1.0 + e_)/(mass1 + mass2);

            const scalar g012 = g0Pair(alpha, d32, d1, d2);

            if (omega > SMALL)
            {
                updateI
                (
                    node1.velocityAbscissae()[celli],
                    node2.velocityAbscissae()[celli],
                    omega,
                    true,
                    false
                );

                forAll(Cs_, momenti)
                {
                    const labelList& momentOrder = momentOrders_[momenti];
                    labelList vMomentOrder(velocityIndexes_.size(), 0);

                    forAll(velocityIndexes_, cmpt)
                    {
                        vMomentOrder[cmpt] = 
                            momentOrder[velocityIndexes_[cmpt]];
                    }

                    //- Zero order source term
                    scalar cSource =
                        6.0*XiSqr*g012/d2
                       *node1.weight()[celli]
                       *node2.weight()[celli]
                       *mag
                        (
                            node1.velocityAbscissae()[celli]
                          - node2.velocityAbscissae()[celli]
                        )
                       *Is_(vMomentOrder);

                    // Integrate over non-velocity abscissae
                    forAll(scalarIndexes_, cmpt)
                    {
                        scalar absCmpt =
                            pow
                            (
                                node1.abscissae()[scalarIndexes_[cmpt]][celli],
                                momentOrder[scalarIndexes_[cmpt]]
                            );
                        cSource *= absCmpt;
                    }

                    Cs_[momenti][celli] += cSource;
                }
            }
        }
    }
}


void
Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision
::checkPatches(const velocityMomentAdvection& advection) const
{
    // The flux is that of the nodes a kinetic scheme puts on the faces
    if (!isA<velocityAdvection::firstOrderKinetic>(advection))
    {
        FatalErrorInFunction
            << "The first-order terms of the collision integral (Enskog on) "
            << "are available with the kinetic advection schemes, not with "
            << advection.type() << abort(FatalError);
    }

    const fvBoundaryMesh& bMesh = mesh_.boundary();
    const PtrList<fvQuadraturePatch>& boundaries = advection.boundaries();

    forAll(bMesh, patchi)
    {
        const fvPatch& patch = bMesh[patchi];

        // Across a cyclic or a processor patch the nodes are those of the
        // cell of the other side. Those of a processor patch that is part
        // of a cyclic one with a rotation are not turned
        if
        (
            isA<emptyFvPatch>(patch)
         || isA<cyclicFvPatch>(patch)
         || (
                isA<processorFvPatch>(patch)
             && (
                    !isA<processorCyclicFvPatch>(patch)
                 || refCast<const coupledFvPatch>(patch).parallel()
                )
            )
        )
        {
            continue;
        }

        if (patch.coupled())
        {
            FatalErrorInFunction
                << "The first-order terms of the collision integral (Enskog "
                << "on) are not available on the coupled patch "
                << patch.name() << " of type " << patch.type()
                << abort(FatalError);
        }

        const fvQuadraturePatch& qPatch = boundaries[patchi];

        // A plane of symmetry and a specular wall put the mirrored nodes
        // on the other side of the face
        if
        (
            isType<symmetryFvQuadraturePatch>(qPatch)
         || (
                isType<reflectiveFvQuadraturePatch>(qPatch)
             && refCast<const reflectiveFvQuadraturePatch>(qPatch).e() == 1
            )
        )
        {
            continue;
        }

        FatalErrorInFunction
            << "The first-order terms of the collision integral (Enskog on) "
            << "are available on cyclic and processor patches, on symmetry "
            << "patches and on reflective patches of unit restitution "
            << "coefficient." << nl
            << "    Patch " << patch.name() << " has the condition "
            << qPatch.type() << " on a patch of type " << patch.type()
            << abort(FatalError);
    }
}


void
Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision
::updateSpatialTerms(const velocityMomentAdvection& advection)
{
    if (spatialTermsTimeIndex_ == -1)
    {
        checkPatches(advection);
    }

    spatialTermsTimeIndex_ = mesh_.time().timeIndex();

    const PtrList<volVelocityNode>& nodes = quadrature_.nodes();
    const PtrList<surfaceVelocityNode>& nodesOwn = advection.nodesOwn();
    const PtrList<surfaceVelocityNode>& nodesNei = advection.nodesNei();

    const label nNodes = nodes.size();

    const volScalarField& alpha = quadrature_.moments()(0);

    // The radial distribution function of a face is that of the volume
    // fraction at the face, where the particles are in contact
    const surfaceScalarField alphaf(linearInterpolate(alpha));

    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const surfaceVectorField& Sf = mesh_.Sf();
    const surfaceScalarField& weights = mesh_.weights();

    forAll(phiGs_, mi)
    {
        phiGs_[mi] = dimensionedScalar(phiGs_[mi].dimensions(), Zero);
        C1s_[mi] = dimensionedScalar(C1s_[mi].dimensions(), Zero);
    }

    scalarList wO(nNodes);
    scalarList wN(nNodes);
    List<vector> uO(nNodes);
    List<vector> uN(nNodes);
    scalarList sum(momentOrders_.size());

    // Speed of the waves of the collisional flux in every cell
    const volScalarField cs(waveSpeeds());

    const PtrList<volVelocityMoment>& moments = quadrature_.moments();

    forAll(own, facei)
    {
        const label o = own[facei];
        const label n = nei[facei];
        const vector& S = Sf[facei];

        // Collisional flux, on the nodes the advection put on the face
        forAll(nodes, a)
        {
            wO[a] = nodesOwn[a].weight()[facei];
            uO[a] = nodesOwn[a].velocityAbscissae()[facei];
            wN[a] = nodesNei[a].weight()[facei];
            uN[a] = nodesNei[a].velocityAbscissae()[facei];
        }

        sum = Zero;
        faceFlux(wO, uO, wN, uN, S, sum);

        const scalar g0f = g0(alphaf[facei]);

        // The collisional flux carries waves of its own, which the nodes
        // do not: it is given the dissipation of their speed, the flux of
        // the moments from the cell that holds more of them to the one
        // that holds less
        const scalar af = max(cs[o], cs[n])*mag(S);

        forAll(sum, mi)
        {
            phiGs_[mi][facei] =
                3.0*g0f*sum[mi]
              - 0.5*af*(moments[mi][n] - moments[mi][o]);
        }

        // First-order source. The sums over the nodes of a cell of
        // n_i I(v_i, v_i - v_j) and of n_j I(v_i, v_i - v_j), with the
        // other velocity that of a node of the cell the source is of, are
        // linear in the moments of the nodes, of orders up to one above
        // that of the moment: their gradient is taken by the theorem of
        // Gauss on linear face values. The sums of a cell with itself
        // cancel, and those with the cell across the face are left
        forAll(nodes, a)
        {
            wO[a] = nodes[a].weight()[o];
            uO[a] = nodes[a].velocityAbscissae()[o];
            wN[a] = nodes[a].weight()[n];
            uN[a] = nodes[a].velocityAbscissae()[n];
        }

        sum = Zero;
        addPairSum(wN, uN, wO, uO, S, 1.0, sum);
        addPairSum(wO, uO, wN, uN, S, -1.0, sum);

        const scalar w = weights[facei];

        forAll(sum, mi)
        {
            C1s_[mi][o] += (1.0 - w)*sum[mi];
            C1s_[mi][n] += w*sum[mi];
        }
    }

    forAll(mesh_.boundary(), patchi)
    {
        const fvPatch& patch = mesh_.boundary()[patchi];

        if (isA<emptyFvPatch>(patch) || !patch.size())
        {
            continue;
        }

        const labelUList& faceCells = patch.faceCells();
        const vectorField& pSf = patch.Sf();
        const scalarField& pWeights = weights.boundaryField()[patchi];
        const scalarField& pAlphaf = alphaf.boundaryField()[patchi];

        // Fluxes of the moments through the patch
        UPtrList<scalarField> pPhiGs(phiGs_.size());

        forAll(phiGs_, mi)
        {
            pPhiGs.set(mi, &phiGs_[mi].boundaryFieldRef()[patchi]);
        }

        // Nodes of the cells across a coupled patch
        List<scalarField> wAcross(nNodes);
        List<vectorField> uAcross(nNodes);

        scalarField aAcross;

        if (patch.coupled())
        {
            aAcross = cs.boundaryField()[patchi].patchNeighbourField();

            forAll(nodes, a)
            {
                wAcross[a] =
                    nodes[a].weight().boundaryField()[patchi]
                   .patchNeighbourField();

                uAcross[a] =
                    nodes[a].velocityAbscissae().boundaryField()[patchi]
                   .patchNeighbourField();
            }
        }

        forAll(faceCells, i)
        {
            const label celli = faceCells[i];
            const vector& S = pSf[i];

            forAll(nodes, a)
            {
                wO[a] = nodesOwn[a].weight().boundaryField()[patchi][i];
                uO[a] =
                    nodesOwn[a].velocityAbscissae().boundaryField()[patchi][i];
                wN[a] = nodesNei[a].weight().boundaryField()[patchi][i];
                uN[a] =
                    nodesNei[a].velocityAbscissae().boundaryField()[patchi][i];
            }

            sum = Zero;
            faceFlux(wO, uO, wN, uN, S, sum);

            // Against its mirror image the cell is at its own volume
            // fraction
            const scalar g0f =
                g0(patch.coupled() ? pAlphaf[i] : alpha[celli]);

            forAll(sum, mi)
            {
                pPhiGs[mi][i] = 3.0*g0f*sum[mi];
            }

            // Across a coupled patch the cell of the other side; on a
            // plane of symmetry or a specular wall the nodes of the cell
            // mirrored, the face value being the mean of the two
            scalar faceShare = 0.5;

            forAll(nodes, a)
            {
                wO[a] = nodes[a].weight()[celli];
                uO[a] = nodes[a].velocityAbscissae()[celli];
            }

            if (patch.coupled())
            {
                faceShare = 1.0 - pWeights[i];

                forAll(nodes, a)
                {
                    wN[a] = wAcross[a][i];
                    uN[a] = uAcross[a][i];
                }
            }
            else
            {
                const vector nf(S/mag(S));

                forAll(nodes, a)
                {
                    wN[a] = wO[a];
                    uN[a] = uO[a] - 2.0*(uO[a] & nf)*nf;
                }
            }

            sum = Zero;
            addPairSum(wN, uN, wO, uO, S, 1.0, sum);
            addPairSum(wO, uO, wN, uN, S, -1.0, sum);

            // Dissipation of the flux, on the moments of the cell and of
            // the nodes across the patch
            const scalar af =
                mag(S)
               *(patch.coupled() ? max(cs[celli], aAcross[i]) : cs[celli]);

            forAll(sum, mi)
            {
                C1s_[mi][celli] += faceShare*sum[mi];

                pPhiGs[mi][i] -=
                    0.5*af*(nodeMoment(mi, wN, uN) - nodeMoment(mi, wO, uO));
            }
        }
    }

    const scalarField& V = mesh_.V();

    forAll(C1s_, mi)
    {
        scalarField& C1 = C1s_[mi].primitiveFieldRef();

        forAll(C1, celli)
        {
            C1[celli] *= 3.0*g0(alpha[celli])/V[celli];
        }
    }
}


Foam::tmp<Foam::volScalarField>
Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision
::waveSpeeds() const
{
    const PtrList<volVelocityNode>& nodes = quadrature_.nodes();

    tmp<volScalarField> tcs
    (
        new volScalarField
        (
            IOobject
            (
                "collisionalWaveSpeed",
                mesh_.time().timeName(),
                mesh_
            ),
            mesh_,
            dimensionedScalar(dimVelocity, Zero)
        )
    );

    volScalarField& cs = tcs.ref();

    // The volume fraction and the granular temperature of the nodes
    forAll(cs, celli)
    {
        scalar n = 0;
        vector U(Zero);

        forAll(nodes, nodei)
        {
            n += nodes[nodei].weight()[celli];
            U +=
                nodes[nodei].weight()[celli]
               *nodes[nodei].velocityAbscissae()[celli];
        }

        if (n > SMALL)
        {
            U /= n;

            scalar Theta = 0;

            forAll(nodes, nodei)
            {
                Theta +=
                    nodes[nodei].weight()[celli]
                   *magSqr(nodes[nodei].velocityAbscissae()[celli] - U);
            }

            cs[celli] = waveSpeed(n, Theta/(nDimensions_*n));
        }
    }

    cs.correctBoundaryConditions();

    return tcs;
}


Foam::scalar
Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision
::CoNum() const
{
    if (!Enskog_)
    {
        return 0;
    }

    // The dissipation of the collisional flux takes out of a cell, over a
    // step, the share sum_f a_f |S_f| dt/(2 V) of its moments
    const volScalarField cs(waveSpeeds());

    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const surfaceScalarField& magSf = mesh_.magSf();

    scalarField rate(mesh_.nCells(), Zero);

    forAll(own, facei)
    {
        const scalar af = 0.5*max(cs[own[facei]], cs[nei[facei]])*magSf[facei];

        rate[own[facei]] += af;
        rate[nei[facei]] += af;
    }

    forAll(mesh_.boundary(), patchi)
    {
        const fvPatch& patch = mesh_.boundary()[patchi];

        if (isA<emptyFvPatch>(patch) || !patch.size())
        {
            continue;
        }

        const labelUList& faceCells = patch.faceCells();
        const scalarField& pMagSf = magSf.boundaryField()[patchi];

        scalarField csAcross;

        if (patch.coupled())
        {
            csAcross = cs.boundaryField()[patchi].patchNeighbourField();
        }

        forAll(faceCells, i)
        {
            const label celli = faceCells[i];

            rate[celli] +=
                0.5*pMagSf[i]
               *(patch.coupled() ? max(cs[celli], csAcross[i]) : cs[celli]);
        }
    }

    rate /= mesh_.V().field();

    return gMax(rate)*mesh_.time().deltaTValue();
}


Foam::scalar
Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision
::explicitCollisionSource
(
    const labelList& momentOrder,
    const label celli
) const
{
    return Cs_(momentOrder)[celli];
}


Foam::tmp<Foam::fvScalarMatrix>
Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision
::implicitCollisionSource(const volVelocityMoment& m) const
{
    tmp<fvScalarMatrix> iSource
    (
        new fvScalarMatrix
        (
            m,
            m.dimensions()*dimVolume/dimTime
        )
    );

    // The first-order terms are those of the spatial operator: minus the
    // divergence of the collisional flux, and the source in the gradients
    // of the moments
    if (Enskog_)
    {
        if (spatialTermsTimeIndex_ != mesh_.time().timeIndex())
        {
            FatalErrorInFunction
                << "The first-order terms of the collision integral were "
                << "not updated in this time step."
                << abort(FatalError);
        }

        iSource.ref() -= fvc::div(phiGs_(m.cmptOrders()))();
        iSource.ref() += C1s_(m.cmptOrders());
    }

    return iSource;

}


// ************************************************************************* //
