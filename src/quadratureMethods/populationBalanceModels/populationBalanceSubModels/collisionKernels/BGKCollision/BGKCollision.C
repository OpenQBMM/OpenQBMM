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

#include "BGKCollision.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace collisionKernels
{
    defineTypeNameAndDebug(BGKCollision, 0);

    addToRunTimeSelectionTable
    (
        collisionKernel,
        BGKCollision,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * Protected Functions * * * * * * * * * * * * * * //

Foam::symmTensor
Foam::populationBalanceSubModels::collisionKernels::BGKCollision::identity()
const
{
    symmTensor I(Zero);
    I.xx() = 1;

    if (nDimensions_ > 1)
    {
        I.yy() = 1;

        if (nDimensions_ > 2)
        {
            I.zz() = 1;
        }
    }

    return I;
}


Foam::symmTensor
Foam::populationBalanceSubModels::collisionKernels::BGKCollision
::cellCovariance
(
    const label celli,
    const scalar& u,
    const scalar& v,
    const scalar& w
) const
{
    symmTensor sigma(Zero);

    const volVelocityMomentFieldSet& moments = quadrature_.moments();
    scalar m0 = max(moments(0)[celli], SMALL);
    sigma.xx() = moments(2)[celli]/m0 - sqr(u);

    if (nDimensions_ > 1)
    {
        sigma.xy() = moments(1,1)[celli]/m0 - u*v;
        sigma.yy() = moments(0,2)[celli]/m0 - sqr(v);

        if (nDimensions_ > 2)
        {
            sigma.xz() = moments(1,0,1)[celli]/m0 - u*w;
            sigma.yz() = moments(0,1,1)[celli]/m0 - v*w;
            sigma.zz() = moments(0,0,2)[celli]/m0 - sqr(w);
        }
    }

    // A component without spread has no covariance with the others
    if (sigma.xx() < 0)
    {
        sigma.xx() = 0;
        sigma.xy() = 0;
        sigma.xz() = 0;
    }

    if (sigma.yy() < 0)
    {
        sigma.yy() = 0;
        sigma.xy() = 0;
        sigma.yz() = 0;
    }

    if (sigma.zz() < 0)
    {
        sigma.zz() = 0;
        sigma.xz() = 0;
        sigma.yz() = 0;
    }

    return sigma;
}


Foam::symmTensor
Foam::populationBalanceSubModels::collisionKernels::BGKCollision
::equilibriumCovariance
(
    const label celli,
    const scalar& u,
    const scalar& v,
    const scalar& w
)
{
    // The granular temperature, which elastic collisions conserve
    return (tr(cellCovariance(celli, u, v, w))/nDimensions_)*identity();
}


Foam::scalar
Foam::populationBalanceSubModels::collisionKernels::BGKCollision::tau
(
    const label
) const
{
    return tauCollisional_.value();
}


Foam::symmTensor
Foam::populationBalanceSubModels::collisionKernels::BGKCollision::covariance
(
    const mappedScalarList& moments,
    const scalar& u,
    const scalar& v,
    const scalar& w
)
{
    symmTensor sigma(Zero);
    scalar m0 = moments(0);

    if (m0 < SMALL)
    {
        return sigma;
    }

    sigma.xx() = max(moments(2)/m0 - sqr(u), scalar(0));

    if (nDimensions_ > 1)
    {
        sigma.xy() = moments(1,1)/m0 - u*v;
        sigma.yy() = max(moments(0,2)/m0 - sqr(v), scalar(0));

        if (nDimensions_ > 2)
        {
            sigma.xz() = moments(1,0,1)/m0 - u*w;
            sigma.yz() = moments(0,1,1)/m0 - v*w;
            sigma.zz() = max(moments(0,0,2)/m0 - sqr(w), scalar(0));
        }
    }

    return sigma;
}


// * * * * * * * * * * * * * * Private Functions * * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::collisionKernels::BGKCollision
::updateCells(const label celli)
{
    //- Monodisperse case
    const volVelocityMomentFieldSet& moments = quadrature_.moments();

    scalar m0 = moments(0)[celli];

    if (nSizes_ == 0)
    {
        scalar u = moments(1)[celli]/max(m0, SMALL);
        scalar v = 0;
        scalar w = 0;

        if (nDimensions_ > 1)
        {
            v = moments(0,1)[celli]/max(m0, SMALL);

            if (nDimensions_ > 2)
            {
                w = moments(0,0,1)[celli]/max(m0, SMALL);
            }
        }

        symmTensor sigma = equilibriumCovariance(celli, u, v, w);

        // Equilibrium moments, from zero. The constructor checks that every
        // moment of the list has a function that writes it.
        mappedScalarList tmpMoments(momentOrders_.size(), momentOrders_, Zero);

        // Compute equilibrium distribuition moments given mean velocity
        // and covariance tensor
        forAllIter(List<momentFunction>, equilibriumMomentFunctions_, iter)
        {
            (*iter)(tmpMoments, m0, u, v, w, sigma);
        }

        forAll(moments, mi)
        {
            Meq_[mi][celli] = tmpMoments[mi];
        }

        return;
    }

    // Reset moment sources
    forAll(Meq_, mi)
    {
        Meq_[mi][celli] = Zero;
    }

    // A cell that carries no particles has no collisions. The test is on
    // the volume fraction, which is dimensionless and so does not have to
    // be chosen against the size of the particles of the case, and not on
    // a diameter, which does. Without it the size abscissae of an empty
    // cell collapse on the minimum diameter, and the ratio of diameters of
    // the collision time scale, which is cubed, is then unbounded.
    if (m0 < minM0_)
    {
        return;
    }

    // Construct conditional moments
    forAll(velocityMoments_, sizei)
    {
        Ks_[sizei] = scalarList(nSizes_, Zero);
        forAll(velocityMomentOrders_, mi)
        {
            velocityMoments_[sizei][mi] = Zero;
            forAll(velocityMoments_, sizej)
            {
                Gs_[sizei][sizej][mi] = Zero;
            }
        }
    }

    // Particle diameters
    scalarList ds(nSizes_);

    // Size conditioned mean velocities
    List<vector> Us(nSizes_, Zero);

    // Size conditioned covariance tensors
    List<symmTensor> Sigmas(nSizes_, Zero);

    // Volume fraction of sizes
    scalarList weights(nSizes_, Zero);

    // Compute size conditioned velocity moments
    forAll(quadrature_.nodes(), nodei)
    {
        const labelList& nodeIndex = nodeIndexes_[nodei];
        const volVelocityNode& node = quadrature_.nodes()[nodei];
        label sizei = nodeIndex[sizeIndex_];

        forAll(velocityMomentOrders_, mi)
        {
            const labelList& vOrder = velocityMomentOrders_[mi];

            scalar mCmpt = node.weight()[celli];

            forAll(vOrder, cmpt)
            {
                mCmpt *=
                    pow(node.velocityAbscissae()[celli][cmpt], vOrder[cmpt]);
            }
            
            velocityMoments_[sizei](vOrder) += mCmpt;
        }
    }

    // Set size conditioned mean velocities and covariance tensors
    forAll(velocityMoments_, sizei)
    {
        scalar m0i = velocityMoments_[sizei](0);
        weights[sizei] = m0i;

        ds[sizei] =
            max
            (
                quadrature_.nodes()(sizei).abscissae()[sizeIndex_][celli],
                minD_
            );

        // Only compute variance and mean if m0 is not SMALL
        if (m0i > minM0_)
        {
            Us[sizei].x() = velocityMoments_[sizei](1)/m0i;

            if (nDimensions_ > 1)
            {
                Us[sizei].y() = velocityMoments_[sizei](0,1)/m0i;

                if (nDimensions_ > 2)
                {
                    Us[sizei].z() = velocityMoments_[sizei](0,0,1)/m0i;
                }
            }

            // The covariance of the size, and not the relaxation tensor
            // of the model: the pair equilibrium below is built from it
            // with its own restitution factors, so a covariance that
            // already carries them, as the one of esBGK does, would apply
            // the inelasticity of the collision twice.
            Sigmas[sizei] =
                BGKCollision::covariance
                (
                    velocityMoments_[sizei],
                    Us[sizei].x(),
                    Us[sizei].y(),
                    Us[sizei].z()
                );
        }
    }

    // The radial distribution of a pair is that of Santos et al., on the
    // Sauter mean diameter of the sizes that carry particles, those that
    // collide below; the weight of a size is its volume fraction, so that
    // the diameter is sum_k w_k/sum_k (w_k/d_k)
    scalar sumW = 0;
    scalar sumWByD = 0;

    forAll(weights, sizei)
    {
        if (weights[sizei] > minM0_)
        {
            sumW += weights[sizei];
            sumWByD += weights[sizei]/ds[sizei];
        }
    }

    const scalar d32 = sumWByD > 0 ? sumW/sumWByD : scalar(0);

    // Compute source term coefficients and pair equilibrium distributions
    forAll(velocityMoments_, sizei)
    {
        scalar di = ds[sizei];
        scalar Vi = Foam::constant::mathematical::pi/6.0*pow3(di);

        forAll(velocityMoments_, sizej)
        {
            //- Do not compute null moment sets. Both sizes are required,
            //  and not only their sum: a size that carries no particles
            //  has no collisions, and its mean velocity and its covariance
            //  are left null above rather than computed.
            if (weights[sizei] > minM0_ && weights[sizej] > minM0_)
            {
                scalar dj = ds[sizej];
                scalar Vj = Foam::constant::mathematical::pi/6.0*pow3(dj);
                scalar dij = (di + dj)*0.5;

                vector Uij = Us[sizei];
                symmTensor Sigmaij = Sigmas[sizei];

                const scalar g0ij = g0Pair(m0, d32, di, dj);

                if (sizei == sizej)
                {
                    // Total granular temperature
                    scalar Thetai =
                        max(tr(Sigmas[sizei]), scalar(0))/nDimensions_;
                    symmTensor Si = Sigmas[sizei] + symmTensor::I*Thetai;

                    // Covariance tensor
                    Sigmaij +=
                        0.5*(1.0 + e())*(0.25*(1.0 + e())*Si - Sigmas[sizei]);

                    // Collision time scale
                    Ks_[sizei][sizej] =
                        24.0*g0ij*weights[sizej]*sqrt(Thetai)
                       /(sqrt(Foam::constant::mathematical::pi)*di);
                }
                else
                {
                    // Granular temperatures of the two sizes
                    scalar Thetai =
                        max(tr(Sigmas[sizei]), scalar(0))/nDimensions_;

                    scalar Thetaj =
                        max(tr(Sigmas[sizej]), scalar(0))/nDimensions_;

                    // Energy of the pair, the mean square of a component of
                    // the relative velocity of the two sizes (Kong and Fox,
                    // 2020, Eq. 21; Fox et al., 2024, Eq. A.6, in three
                    // dimensions),
                    // E_ij = Theta_i + Theta_j + |U_i - U_j|^2/n_D,
                    // which does not depend on the amount of either size.
                    // The rate of Eq. A.7 of Fox et al. (2024),
                    // 24 g_ij alpha_j chi_ij^3 sqrt(E_ij)/(sqrt(2 pi) d_ij),
                    // is that below with Theta_ij = E_ij/2.
                    scalar Thetaij =
                        0.5*(Thetai + Thetaj)
                      + 0.5*magSqr(Us[sizei] - Us[sizej])/nDimensions_;

                    // Second moment tensor of the pair. Its trace is the
                    // sum of the traces of the two covariances and the
                    // energy of the relative motion of their means, which
                    // is what leaves the energy of the pair unchanged when
                    // e is one. The relative motion enters it isotropic,
                    // as it does E_ij above (Fox et al., 2024, Eq. A.6). It
                    // is the tensor of the branch above when the two sizes
                    // are the same.
                    symmTensor Sij =
                        0.5*(Sigmas[sizei] + Sigmas[sizej])
                      + symmTensor::I*0.5*(Thetai + Thetaj)
                      + symmTensor::I*0.5
                       *magSqr(Us[sizej] - Us[sizei])/nDimensions_;

                    scalar XiPow3 = pow3(dij/dj);
                    scalar massi = Vi*rhos_[sizei];
                    scalar massj = Vj*rhos_[sizej];
                    scalar muij = 2.0*massj/(massi + massj);

                    // Collision time scale calculation
                    Ks_[sizei][sizej] =
                        24.0*g0ij*weights[sizej]*XiPow3*sqrt(Thetaij)
                       /(sqrt(Foam::constant::mathematical::pi)*dij);

                    // Covariance
                    Sigmaij +=
                        0.5*(1.0 + e())
                       *muij*(0.25*(1.0 + e())*muij*Sij - Sigmas[sizei]);

                    // Mean velocity
                    Uij += 0.25*(1.0 + e())*muij*(Us[sizej] - Us[sizei]);
                }

                // Compute equilibrium distribuition moments given mean velocity
                // and covariance tensor
                forAllIter
                (
                    List<momentFunction>, equilibriumMomentFunctions_,
                    iter
                )
                {
                    (*iter)
                    (
                        Gs_[sizei][sizej],
                        1.0,
                        Uij.x(),
                        Uij.y(),
                        Uij.z(),
                        Sigmaij
                    );
                }
            }
        }
    }

    // Compute source terms
    forAll(momentOrders_, mi)
    {
        const labelList& momentOrder = momentOrders_[mi];
        label si = momentOrder[sizeIndex_];
        labelList order(velocityIndexes_.size(), 0);

        forAll(velocityIndexes_, cmpt)
        {
            order[cmpt] = momentOrder[velocityIndexes_[cmpt]];
        }

        scalar& Meqi = Meq_(momentOrder)[celli];

        forAll(velocityMoments_, sizei)
        {
            scalar mCmpt = 0;

            forAll(velocityMoments_, sizej)
            {
                mCmpt +=
                    Ks_[sizei][sizej]
                   *(
                        Gs_[sizei][sizej](order)*weights[sizei]
                      - velocityMoments_[sizei](order)
                    );
            }

            if (si > 0)
            {
                mCmpt *=
                    pow
                    (
                        quadrature_.nodes()(sizei).abscissae()[sizeIndex_][celli],
                        si
                    );
            }

            Meqi += mCmpt;
        }
    }
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::collisionKernels::BGKCollision::BGKCollision
(
    const dictionary& dict,
    const fvMesh& mesh,
    const velocityQuadratureApproximation& quadrature
)
:
    collisionKernel(dict, mesh, quadrature),
    tauCollisional_
    (
        dimensionedScalar::lookupOrDefault("tau", dict, dimTime, SMALL)
    ),
    Meq_(momentOrders_.size(), momentOrders_),
    Ks_(nSizes_, scalarList(nSizes_, Zero)),
    implicitDeltaT_(0)
{
    // The equilibrium is that of the velocity, for each size where there
    // is one: a moment in another coordinate has none
    if
    (
        quadrature.nodes()[0].scalarIndexes().size()
      > (sizeIndex_ != -1 ? 1 : 0)
    )
    {
        FatalIOErrorInFunction(dict)
            << "The " << typeName << " collision kernels are available for "
            << "a velocity distribution with no internal coordinate other "
            << "than the size." << exit(FatalIOError);
    }

    // The first-order terms are those of the Boltzmann collision integral
    if (dict.lookupOrDefault("Enskog", false))
    {
        FatalIOErrorInFunction(dict)
            << "The first-order terms of the collision integral (Enskog on) "
            << "are available with the Boltzmann collision kernel."
            << exit(FatalIOError);
    }

    // The kernel relaxes to a Maxwellian at the temperature of the cell and
    // is elastic: a restitution coefficient other than one in the
    // dictionary is reported and not used. esBGK, derived from this class,
    // reads it, so the test is on the selected kernel, typeName being that
    // of this class whatever class is constructed.
    const bool selected = word(dict.lookup("collisionKernel")) == typeName;

    // Without a size coordinate the time scale is an input of the case
    if (selected && nSizes_ == 0 && !dict.found("tau"))
    {
        FatalIOErrorInFunction(dict)
            << "The " << typeName << " collision kernel without a size "
            << "coordinate needs its collisional time scale, the entry tau."
            << exit(FatalIOError);
    }

    if (selected && nSizes_ == 0 && tauCollisional_.value() <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "The collisional time scale tau = " << tauCollisional_.value()
            << " is not positive." << exit(FatalIOError);
    }

    if (selected && dict.found("e"))
    {
        const scalar eDict = readScalar(dict.lookup("e"));

        if (mag(eDict - 1.0) > SMALL)
        {
            WarningInFunction
                << "The " << typeName << " collision kernel is elastic, "
                << "and the restitution coefficient e = " << eDict
                << " of the dictionary is not used." << nl
                << "    Select the esBGK kernel for an inelastic "
                << "collision, or remove the entry." << endl;
        }
    }

    if (nSizes_ > 0)
    {
        implicit_ = false;
    }

    forAll(momentOrders_, mi)
    {
        const labelList& momentOrder = momentOrders_[mi];

        Meq_.set
        (
            momentOrder,
            new volScalarField
            (
                IOobject
                (
                    IOobject::groupName
                    (
                        "Meq",
                        mappedList<scalar>::listToWord(momentOrder)
                    ),
                    mesh_.time().timeName(),
                    mesh_
                ),
                mesh_,
                dimensionedScalar
                (
                    "zero",
                    quadrature.moments()[mi].dimensions(),
                    Zero
                )
            )
        );
    }

    // Equilibrium moment functions. Without a size coordinate they write the
    // list of the moments of the set; with one, the list of the velocity
    // moments of the equilibrium of every pair of sizes. A function is added
    // when its moment is an element of that list, and the element is marked.
    const labelListList& equilibriumOrders =
        nSizes_ > 0 ? velocityMomentOrders_ : momentOrders_;

    mappedLabelList map(equilibriumOrders.size(), equilibriumOrders, 0);

    addMomentFunction1(map, equilibriumMomentFunctions_, 0)

    addMomentFunction3(map, equilibriumMomentFunctions_, 0,0,1)
    addMomentFunction2(map, equilibriumMomentFunctions_, 0,1)
    addMomentFunction1(map, equilibriumMomentFunctions_, 1)

    addMomentFunction3(map, equilibriumMomentFunctions_, 0,0,2)
    addMomentFunction3(map, equilibriumMomentFunctions_, 0,1,1)
    addMomentFunction2(map, equilibriumMomentFunctions_, 0,2)
    addMomentFunction3(map, equilibriumMomentFunctions_, 1,0,1)
    addMomentFunction2(map, equilibriumMomentFunctions_, 1,1)
    addMomentFunction1(map, equilibriumMomentFunctions_, 2)

    addMomentFunction3(map, equilibriumMomentFunctions_, 0,0,3)
    addMomentFunction3(map, equilibriumMomentFunctions_, 0,1,2)
    addMomentFunction3(map, equilibriumMomentFunctions_, 0,2,1)
    addMomentFunction2(map, equilibriumMomentFunctions_, 0,3)
    addMomentFunction3(map, equilibriumMomentFunctions_, 1,0,2)
    addMomentFunction3(map, equilibriumMomentFunctions_, 1,1,1)
    addMomentFunction2(map, equilibriumMomentFunctions_, 1,2)
    addMomentFunction3(map, equilibriumMomentFunctions_, 2,0,1)
    addMomentFunction2(map, equilibriumMomentFunctions_, 2,1)
    addMomentFunction1(map, equilibriumMomentFunctions_, 3)

    addMomentFunction3(map, equilibriumMomentFunctions_, 0,0,4)
    addMomentFunction3(map, equilibriumMomentFunctions_, 0,1,3)
    addMomentFunction3(map, equilibriumMomentFunctions_, 0,2,2)
    addMomentFunction3(map, equilibriumMomentFunctions_, 0,3,1)
    addMomentFunction2(map, equilibriumMomentFunctions_, 0,4)
    addMomentFunction3(map, equilibriumMomentFunctions_, 1,0,3)
    addMomentFunction2(map, equilibriumMomentFunctions_, 1,3)
    addMomentFunction3(map, equilibriumMomentFunctions_, 2,0,2)
    addMomentFunction2(map, equilibriumMomentFunctions_, 2,2)
    addMomentFunction3(map, equilibriumMomentFunctions_, 3,0,1)
    addMomentFunction2(map, equilibriumMomentFunctions_, 3,1)
    addMomentFunction1(map, equilibriumMomentFunctions_, 4)

    addMomentFunction3(map, equilibriumMomentFunctions_, 0,0,5)
    addMomentFunction3(map, equilibriumMomentFunctions_, 0,1,4)
    addMomentFunction3(map, equilibriumMomentFunctions_, 0,2,3)
    addMomentFunction3(map, equilibriumMomentFunctions_, 0,3,2)
    addMomentFunction3(map, equilibriumMomentFunctions_, 0,4,1)
    addMomentFunction2(map, equilibriumMomentFunctions_, 0,5)
    addMomentFunction3(map, equilibriumMomentFunctions_, 1,0,4)
    addMomentFunction2(map, equilibriumMomentFunctions_, 1,4)
    addMomentFunction3(map, equilibriumMomentFunctions_, 2,0,3)
    addMomentFunction2(map, equilibriumMomentFunctions_, 2,3)
    addMomentFunction3(map, equilibriumMomentFunctions_, 3,0,2)
    addMomentFunction2(map, equilibriumMomentFunctions_, 3,2)
    addMomentFunction3(map, equilibriumMomentFunctions_, 4,0,1)
    addMomentFunction2(map, equilibriumMomentFunctions_, 4,1)
    addMomentFunction1(map, equilibriumMomentFunctions_, 5)

    addMomentFunction3(map, equilibriumMomentFunctions_, 0,1,5)
    addMomentFunction3(map, equilibriumMomentFunctions_, 0,2,4)
    addMomentFunction3(map, equilibriumMomentFunctions_, 0,4,2)
    addMomentFunction3(map, equilibriumMomentFunctions_, 0,5,1)
    addMomentFunction3(map, equilibriumMomentFunctions_, 1,0,5)
    addMomentFunction2(map, equilibriumMomentFunctions_, 1,5)
    addMomentFunction3(map, equilibriumMomentFunctions_, 2,0,4)
    addMomentFunction2(map, equilibriumMomentFunctions_, 2,4)
    addMomentFunction3(map, equilibriumMomentFunctions_, 4,0,2)
    addMomentFunction2(map, equilibriumMomentFunctions_, 4,2)
    addMomentFunction3(map, equilibriumMomentFunctions_, 5,0,1)
    addMomentFunction2(map, equilibriumMomentFunctions_, 5,1)

    addMomentFunction3(map, equilibriumMomentFunctions_, 0,2,5)
    addMomentFunction3(map, equilibriumMomentFunctions_, 0,5,2)
    addMomentFunction3(map, equilibriumMomentFunctions_, 2,0,5)
    addMomentFunction2(map, equilibriumMomentFunctions_, 2,5)
    addMomentFunction3(map, equilibriumMomentFunctions_, 5,0,2)
    addMomentFunction2(map, equilibriumMomentFunctions_, 5,2)

    // A moment of the list left unmarked has no equilibrium, and the kernel
    // does not close the moment set
    labelListList missingOrders;

    forAll(map, mi)
    {
        if (map[mi] == 0)
        {
            missingOrders.append(equilibriumOrders[mi]);
        }
    }

    if (missingOrders.size())
    {
        FatalIOErrorInFunction(dict)
            << "The " << word(dict.lookup("collisionKernel"))
            << " collision kernel has no equilibrium for the "
            << (nSizes_ > 0 ? "velocity moments" : "moments")
            << " of orders" << nl;

        forAll(missingOrders, mi)
        {
            FatalIOError
                << "        " << missingOrders[mi] << nl;
        }

        FatalIOError
            << "    of the moment set." << nl
            << "    Its equilibria cover the velocity moment sets of "
            << "CHyQMOM and CHyQMOMPlus, in one, two and three dimensions, "
            << "with or without a size coordinate." << nl
            << exit(FatalIOError);
    }

    if (nSizes_ > 0)
    {
        // Equilibrium conditional distributions
        velocityMoments_.resize(nSizes_);
        Gs_.resize(nSizes_);

        forAll(Gs_, cmi)
        {
            Gs_.set(cmi, new PtrList<mappedScalarList>(nSizes_));

            forAll(Gs_[cmi], cmj)
            {
                Gs_[cmi].set
                (
                    cmj,
                    new mappedScalarList
                    (
                        velocityMomentOrders_.size(),
                        velocityMomentOrders_,
                        Zero
                    )
                );
            }

            velocityMoments_.set
            (
                cmi,
                new mappedScalarList
                (
                    velocityMomentOrders_.size(),
                    velocityMomentOrders_,
                    Zero
                )
            );
        }
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::collisionKernels::BGKCollision
::~BGKCollision()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::collisionKernels::BGKCollision
::explicitCollisionSource
(
    const labelList& momentOrder,
    const label celli
) const
{
    if (implicit_)
    {
        return 0.0;
    }

    //- Return calculated source
    if (nSizes_ > 0)
    {
        return Meq_(momentOrder)[celli];
    }

    return
    (
        Meq_(momentOrder)[celli]
      - quadrature_.moments()(momentOrder)[celli]
    )/tauCollisional_.value();
}


Foam::tmp<Foam::fvScalarMatrix>
Foam::populationBalanceSubModels::collisionKernels::BGKCollision
::implicitCollisionSource(const volVelocityMoment& m) const
{
    // No source in the transport of the moments: the implicit kernel
    // relaxes the transported moments
    return tmp<fvScalarMatrix>
    (
        new fvScalarMatrix
        (
            m,
            m.dimensions()*dimVolume/dimTime
        )
    );
}


void Foam::populationBalanceSubModels::collisionKernels::BGKCollision::relax
(
    volVelocityMomentFieldSet& moments,
    const scalar deltaT
)
{
    if (!implicit_)
    {
        return;
    }

    // The equilibrium is built on the moments of the quadrature
    if (&moments != &quadrature_.moments())
    {
        FatalErrorInFunction
            << "The moments to relax are not those of the quadrature of "
            << "the kernel." << abort(FatalError);
    }

    // The collisions conserve the number and the momentum: the moments of
    // order two and above in the velocity are relaxed
    boolList relaxed(moments.size(), false);

    forAll(moments, mi)
    {
        label order = 0;

        forAll(velocityIndexes_, cmpt)
        {
            order += momentOrders_[mi][velocityIndexes_[cmpt]];
        }

        relaxed[mi] = order > 1;
    }

    // The equilibrium of the end of the step: its number and mean velocity
    // are those of the transported moments, its covariance that of
    // equilibriumCovariance over the step
    implicitDeltaT_ = deltaT;

    forAll(moments[0], celli)
    {
        // A cell that carries no particles has no collisions
        if (moments(0)[celli] < minM0_)
        {
            continue;
        }

        updateCells(celli);

        const scalar r = deltaT/tau(celli);

        forAll(moments, mi)
        {
            if (relaxed[mi])
            {
                moments[mi][celli] =
                    (moments[mi][celli] + r*Meq_[mi][celli])/(1 + r);
            }
        }
    }

    implicitDeltaT_ = 0;

    forAll(moments, mi)
    {
        moments[mi].correctBoundaryConditions();
    }
}


// ************************************************************************* //
