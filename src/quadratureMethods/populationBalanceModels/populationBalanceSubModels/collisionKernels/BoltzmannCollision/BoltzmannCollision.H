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

Class
    Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision

Description
    Analytical expansion of the Boltzmann collision integral for
    monodisperse and polydisperse particulate systems.

    The radial distribution functions, of a monodisperse system and of a
    pair of sizes of a polydisperse one, are those of collisionKernel.

    With Enskog on, for a monodisperse system, the terms of first order in
    the diameter of the particles are added (Marchisio and Fox, 2013,
    section 6.5): the collisional flux of the moment of order l,

    \f[
        G_{m,l} = 3 g_0 \sum_a \sum_b n_a n_b
        I^{(m)}_l(\omega, v_a, v_a - v_b)
    \f]

    which is part of the spatial flux of the moment, and the source

    \f[
        C^{(1)}_l = 3 g_0 \sum_m \int \int I^{(m)}_l(\omega, v_1, v_1 - v_2)
        \left(
            f(v_2) \frac{\partial f(v_1)}{\partial x_m}
          - f(v_1) \frac{\partial f(v_2)}{\partial x_m}
        \right) dv_2 dv_1
    \f]

    in which the integrals over the velocities are linear in the moments of
    the nodes, of orders up to one above that of the moment, so that their
    gradients are those of the moments, taken by the theorem of Gauss on
    linear face values. Both are evaluated once per time step on
    the quadrature of the start of the step and enter the transport
    equations of the moments; the source of order zero is integrated with
    the ODE solver.

    Through a face the flux is that of the pairs of particles in contact
    through it, a node of one side with a node of the other,

    \f[
        \phi_{G,l} = \frac{3 g_{0,f}}{2}
        \left(
            \sum_{a \in O} \sum_{b \in N} + \sum_{a \in N} \sum_{b \in O}
        \right)
        n_a n_b S_m I^{(m)}_l(\omega, v_a, v_a - v_b)
      - \frac{a_f |S|}{2} (M_{l,N} - M_{l,O})
    \f]

    with the radial distribution function on the volume fraction of the
    face. The collisional flux carries waves that the nodes do not: with
    the pressure \f$\alpha \Theta Z\f$,
    \f$Z = 1 + 4 \omega g_0 \alpha\f$, of the dense gas of \f$n_D\f$
    velocity components, their speed is

    \f[
        a^2 = \Theta
        \left[
            \frac{d (\alpha Z)}{d \alpha} - 1 + \frac{2}{n_D} (Z^2 - 1)
        \right]
    \f]

    the square of the speed of the acoustic waves less the share of the
    free transport, which vanishes with \f$g_0 \alpha\f$. The last term of
    the flux is the dissipation of that speed, \f$a_f\f$ the larger of
    those of the two cells (the local Lax-Friedrichs flux), and the time
    step is bounded by it (CoNum). On a plane of symmetry or a specular
    wall the other side holds the nodes of the cell mirrored.

    The terms are of first order in the diameter: the collisional pressure
    and the collisional transfer of the kinetic stress, with no collisional
    viscosity or conductivity. They are explicit in time, and the moments
    are not guaranteed realizable under them. A polydisperse system, the
    advection schemes that are not kinetic, node fluxes set by a solver and
    the boundary conditions other than cyclic, processor, symmetry and
    specular wall are refused.

Note
    The coefficient of \f$(g^2 + 2 g_1^2) g_2 v_2\f$ in
    \f$I^{(1)}_{120}\f$ is \f$-4 \omega^2/35\f$; Table 6.6 of the
    reference prints 2 for the 4.

    References
    \verbatim
        "Computational Models for Polydisperse Particulate and Multiphase
        Systems"
        D L Marchisio, R O Fox
        Cambridge University Press, 2013
    \endverbatim

Usage
    \verbatim
    collisionKernel
    {
        collisionKernel         Boltzmann;
        e                       1;
        Enskog                  on;
    }
    \endverbatim

    \table
        Property     | Description                      | Required | Default
        e            | coefficient of restitution       | yes      |
        Enskog       | terms of first order in the diameter | no   | off
    \endtable

SourceFiles
    BoltzmannCollision.C
    ICoefficientFunctions.C
    IxCoefficientFunctions.C
    IyCoefficientFunctions.C
    IzCoefficientFunctions.C

\*---------------------------------------------------------------------------*/

#ifndef BoltzmannCollision_H
#define BoltzmannCollision_H

#include "collisionKernel.H"
#include "mappedLists.H"
#include "vectorList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace collisionKernels
{

#define defineIFuncs(i,j,k)                                                     \
static void I##i##j##k                                                          \
(                                                                               \
    mappedScalarList& Is,                                                       \
    const scalarList& omegaPow,                                                 \
    const vectorList& gPow,                                                     \
    const scalar& gMagSqr,                                                  \
    const vectorList& vPow                                                      \
);                                                                              \
                                                                                \
static void Ix##i##j##k                                                         \
(                                                                               \
    mappedScalarList& Is,                                                       \
    const scalarList& omegaPow,                                                 \
    const vectorList& gPow,                                                     \
    const scalar& gMagSqr,                                                  \
    const vectorList& vPow                                                      \
);                                                                              \
                                                                                \
static void Iy##i##j##k                                                         \
(                                                                               \
    mappedScalarList& Is,                                                       \
    const scalarList& omegaPow,                                                 \
    const vectorList& gPow,                                                     \
    const scalar& gMagSqr,                                                  \
    const vectorList& vPow                                                      \
);                                                                              \
                                                                                \
static void Iz##i##j##k                                                         \
(                                                                               \
    mappedScalarList& Is,                                                       \
    const scalarList& omegaPow,                                                 \
    const vectorList& gPow,                                                     \
    const scalar& gMagSqr,                                                  \
    const vectorList& vPow                                                      \
);

/*---------------------------------------------------------------------------*\
                    Class BoltzmannCollision Declaration
\*---------------------------------------------------------------------------*/

class BoltzmannCollision
:
    public collisionKernel
{
    //- Typedef of function pointer list
    typedef void (*momentFunction)
    (
        mappedScalarList& Is,
        const scalarList& omegaPow,
        const vectorList& gPow,
        const scalar& gMagSqr,
        const vectorList& vPow
    );

    // Private data

        //- Coefficient of restitution
        scalar e_;

        //- Modified coefficient of restitution
        scalar omega_;

        //- Is the Enskog term used
        Switch Enskog_;

        //- List of scalar indexes
        const labelList& scalarIndexes_;

        //- Zero order collisional coefficients sources
        mappedScalarList Is_;

        //- Functions that compute the zero-order collisional coefficients
        List<momentFunction> coefficientFunctions_;

        //- Enskog (first order) collisional coefficients sources
        PtrList<mappedScalarList> I1s_;

        //- Functions that compute the Enskog collisional coefficients
        List<List<momentFunction>> enskogFunctions_;

        //- Collision sources
        mappedPtrList<volScalarField> Cs_;

        //- Index of the velocity order of every moment in the lists of
        //  coefficients
        labelList velocityOrderIndex_;

        //- Collisional flux of every moment through the faces
        mappedPtrList<surfaceScalarField> phiGs_;

        //- First-order source of every moment
        mappedPtrList<volScalarField> C1s_;

        //- Time index of the last update of the first-order terms
        label spatialTermsTimeIndex_;

    // Protected functions

        //- Functions that define the collisional coefficients
        defineIFuncs(0,0,0)

        defineIFuncs(0,0,1)
        defineIFuncs(0,1,0)
        defineIFuncs(1,0,0)

        defineIFuncs(0,0,2)
        defineIFuncs(0,1,1)
        defineIFuncs(0,2,0)
        defineIFuncs(1,0,1)
        defineIFuncs(1,1,0)
        defineIFuncs(2,0,0)

        defineIFuncs(0,0,3)
        defineIFuncs(0,1,2)
        defineIFuncs(0,2,1)
        defineIFuncs(0,3,0)
        defineIFuncs(1,0,2)
        defineIFuncs(1,1,1)
        defineIFuncs(1,2,0)
        defineIFuncs(2,0,1)
        defineIFuncs(2,1,0)
        defineIFuncs(3,0,0)

        defineIFuncs(0,0,4)
//         defineIFuncs(0,1,3)
//         defineIFuncs(0,2,2)
//         defineIFuncs(0,3,1)
        defineIFuncs(0,4,0)
//         defineIFuncs(1,0,3)
//         defineIFuncs(1,3,0)
//         defineIFuncs(2,0,2)
//         defineIFuncs(2,2,0)
//         defineIFuncs(3,0,1)
//         defineIFuncs(3,1,0)
        defineIFuncs(4,0,0)


        //- Update the coefficients of order zero, of order one, or both,
        //  for a pair of velocities
        void updateI
        (
            const vector& u1,
            const vector& u2,
            const scalar omega,
            const bool zeroOrder,
            const bool firstOrder
        );

        //- Speed of the waves the collisional flux carries in the dense
        //  gas of volume fraction alpha and granular temperature Theta, of
        //  pressure alpha Theta (1 + 4 omega g0 alpha): the square of the
        //  speed of its acoustic waves less that of the free transport
        scalar waveSpeed(const scalar alpha, const scalar Theta) const;

        //- Speed of the waves of the collisional flux in every cell, on
        //  the volume fraction and the granular temperature of its nodes
        tmp<volScalarField> waveSpeeds() const;

        //- Moment of a set of nodes
        scalar nodeMoment
        (
            const label momenti,
            const scalarList& w,
            const List<vector>& u
        ) const;

        //- Add to sum, for every moment, factor times the sum over the
        //  nodes a of A and b of B of n_a n_b S.I_l(omega, v_a, v_a - v_b)
        void addPairSum
        (
            const scalarList& wA,
            const List<vector>& uA,
            const scalarList& wB,
            const List<vector>& uB,
            const vector& S,
            const scalar factor,
            scalarList& sum
        );

        //- Collisional flux of every moment through a face of area S, that
        //  of the pairs of a node of one side and one of the other
        void faceFlux
        (
            const scalarList& wOwn,
            const List<vector>& uOwn,
            const scalarList& wNei,
            const List<vector>& uNei,
            const vector& S,
            scalarList& flux
        );

        //- Stop where the advection scheme or a patch is given no rule for
        //  the first-order terms
        void checkPatches(const velocityMomentAdvection& advection) const;


public:

        //- Runtime type information
        TypeName("Boltzmann");


    // Constructors

        //- Construct from components
        BoltzmannCollision
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const velocityQuadratureApproximation& quadrature
        );


    //- Destructor
    virtual ~BoltzmannCollision();


    // Member Functions

        //- Update equilibrium moments
        virtual void updateCells(const label celli);

        //- Whether the first-order terms are used
        virtual bool spatialTerms() const
        {
            return Enskog_;
        }

        //- Update the collisional flux and the first-order source on the
        //  nodes the advection has put on the faces
        virtual void updateSpatialTerms
        (
            const velocityMomentAdvection& advection
        );

        //- Collisional flux of a moment through the faces, as the last
        //  update of the first-order terms left it
        const surfaceScalarField& collisionalFlux
        (
            const labelList& momentOrder
        ) const
        {
            if (!Enskog_)
            {
                FatalErrorInFunction
                    << "No collisional flux without the first-order terms."
                    << abort(FatalError);
            }

            return phiGs_(momentOrder);
        }

        //- First-order source of a moment
        const volScalarField& firstOrderSource
        (
            const labelList& momentOrder
        ) const
        {
            if (!Enskog_)
            {
                FatalErrorInFunction
                    << "No first-order source without the first-order terms."
                    << abort(FatalError);
            }

            return C1s_(momentOrder);
        }

        //- Courant number of the collisional flux: the largest share of
        //  the moments of a cell its dissipation takes out over a step,
        //  sum_f a_f |S_f| dt/(2 V)
        virtual scalar CoNum() const;

        //- Return explicit collision source term
        virtual scalar explicitCollisionSource
        (
            const labelList& momentOrder,
            const label celli
        ) const;

        //- Return implicit collision source matrix
        virtual tmp<fvScalarMatrix> implicitCollisionSource
        (
            const volVelocityMoment& m
        ) const;
};

//- Add the coefficient functions of the velocity moment of orders (i j k),
//  given without its trailing zeros, when the moment is an element of map,
//  and mark that element with one
#define addIFunction1(map,i)                                                    \
if (map.found(i))                                                               \
{                                                                               \
    coefficientFunctions_.append(&I##i##00);                                    \
    map(i) = 1;                                                                 \
    if (Enskog_)                                                                \
    {                                                                           \
        enskogFunctions_[0].append(&Ix##i##00);                                 \
        if (velocityIndexes_.size() > 1)                                        \
        {                                                                       \
            enskogFunctions_[1].append(&Iy##i##00);                             \
        }                                                                       \
        if (velocityIndexes_.size() > 2)                                        \
        {                                                                       \
            enskogFunctions_[2].append(&Iz##i##00);                             \
        }                                                                       \
    }                                                                           \
}

#define addIFunction2(map,i,j)                                                  \
if (map.found(i,j))                                                             \
{                                                                               \
    coefficientFunctions_.append(&I##i##j##0);                                  \
    map(i,j) = 1;                                                               \
    if (Enskog_)                                                                \
    {                                                                           \
        enskogFunctions_[0].append(&Ix##i##j##0);                               \
        if (velocityIndexes_.size() > 1)                                        \
        {                                                                       \
            enskogFunctions_[1].append(&Iy##i##j##0);                           \
        }                                                                       \
        if (velocityIndexes_.size() > 2)                                        \
        {                                                                       \
            enskogFunctions_[2].append(&Iz##i##j##0);                           \
        }                                                                       \
    }                                                                           \
}

#define addIFunction3(map,i,j,k)                                                \
if (map.found(i,j,k))                                                           \
{                                                                               \
    coefficientFunctions_.append(&I##i##j##k);                                  \
    map(i,j,k) = 1;                                                             \
    if (Enskog_)                                                                \
    {                                                                           \
        enskogFunctions_[0].append(&Ix##i##j##k);                               \
        if (velocityIndexes_.size() > 1)                                        \
        {                                                                       \
            enskogFunctions_[1].append(&Iy##i##j##k);                           \
        }                                                                       \
        if (velocityIndexes_.size() > 2)                                        \
        {                                                                       \
            enskogFunctions_[2].append(&Iz##i##j##k);                           \
        }                                                                       \
    }                                                                           \
}

#define IFuncHeader(i,j,k)                                                      \
void                                                                            \
Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision::        \
I##i##j##k                                                                      \
(                                                                               \
    mappedScalarList& Is,                                                       \
    const scalarList& omegaPow,                                                 \
    const vectorList& gPow,                                                     \
    const scalar& gMagSqr,                                                  \
    const vectorList& vPow                                                      \
)

#define IxFuncHeader(i,j,k)                                                     \
void                                                                            \
Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision::        \
Ix##i##j##k                                                                     \
(                                                                               \
    mappedScalarList& Ix,                                                       \
    const scalarList& omegaPow,                                                 \
    const vectorList& gPow,                                                     \
    const scalar& gMagSqr,                                                  \
    const vectorList& vPow                                                      \
)

#define IyFuncHeader(i,j,k)                                                     \
void                                                                            \
Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision::        \
Iy##i##j##k                                                                     \
(                                                                               \
    mappedScalarList& Iy,                                                       \
    const scalarList& omegaPow,                                                 \
    const vectorList& gPow,                                                     \
    const scalar& gMagSqr,                                                  \
    const vectorList& vPow                                                      \
)

#define IzFuncHeader(i,j,k)                                                     \
void                                                                            \
Foam::populationBalanceSubModels::collisionKernels::BoltzmannCollision::        \
Iz##i##j##k                                                                     \
(                                                                               \
    mappedScalarList& Iz,                                                       \
    const scalarList& omegaPow,                                                 \
    const vectorList& gPow,                                                     \
    const scalar& gMagSqr,                                                  \
    const vectorList& vPow                                                      \
)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace collisionKernels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
