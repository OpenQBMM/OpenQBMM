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
    Foam::populationBalanceSubModels::collisionKernels::BGKCollision

Description
    Collision model which returns the velocity distribution to a Maxwellian
    at a collisional time scale. Without a size coordinate the Maxwellian
    is the isotropic Gaussian of the mean velocity and of the granular
    temperature of the cell, which the collisions conserve with the number
    of particles, and the time scale \f$\tau\f$ is a constant of the case,
    the entry tau. It is the base class of esBGK, which has a different
    covariance tensor and a time scale that depends on the moments. With a
    size coordinate the time scale is that of the rates below.

    Without a size coordinate the kernel is implicit by default: the
    moments are transported over the step \f$\Delta t\f$ without the
    collisions, to \f$m^*\f$, and relaxed in each cell,

    \f[
        m^{n+1} = \frac{m^* + r m_{eq}}{1 + r}, \quad r = \Delta t/\tau
    \f]

    with \f$m_{eq}\f$ the moments of the equilibrium of \f$m^{n+1}\f$:
    its number, mean velocity and, for elastic collisions, temperature are
    those of \f$m^*\f$, so that the moments of order zero and one are not
    changed and take the whole of their fluxes at any \f$r\f$. A cell
    that holds less than minM0 is not relaxed. The step is of first order
    in time, \f$\Delta t\f$ being the step of the run as the Euler scheme
    takes it, and realizable, a mean of two realizable sets; at large
    \f$r\f$ it returns the equilibrium at every step, with a viscosity of
    the order of the step in place of that of the collisions.

    With a size coordinate the radial distribution of a pair of sizes is
    that of collisionKernel, on the Sauter mean diameter of the sizes that
    carry particles. The rate of collision of size \f$i\f$ with size
    \f$j\f$ is (Fox et al., 2024, Eq. A.7)

    \f[
        \kappa_{ij} = \frac{24 g_{ij} \alpha_j \chi_{ij}^3 E_{ij}^{1/2}}
            {\sqrt{2 \pi} d_{ij}},
        \quad
        E_{ij} = \Theta_i + \Theta_j + \frac{1}{n_D} |U_i - U_j|^2
    \f]

    with \f$d_{ij} = (d_i + d_j)/2\f$, \f$\chi_{ij} = d_{ij}/d_j\f$,
    \f$\alpha_j\f$ the volume fraction of size \f$j\f$, \f$\Theta_i\f$
    and \f$U_i\f$ the granular temperature and the mean velocity of size
    \f$i\f$ and \f$n_D\f$ the number of velocity components (Eq. A.6 of
    Fox et al., 2024, and Eq. 21 of Kong and Fox, 2020, with
    \f$n_D = 3\f$).

    References
    \verbatim
        "A moment-based kinetic theory model for polydisperse gas-particle
        flows"
        B Kong, R O Fox
        Powder Technology
        Volume 365, Pages 92-105, 2020

        "A kinetic-based model for polydisperse, high-speed, fluid-particle
        flows"
        R O Fox, J W Posey, R W Houim, F Laurent
        International Journal of Multiphase Flow
        Volume 171, Article 104698, 2024
    \endverbatim

SourceFiles
    BGKCollision.C
    equilibriumMomentFunctions.C

\*---------------------------------------------------------------------------*/

#ifndef BGKCollision_H
#define BGKCollision_H

#include "collisionKernel.H"
#include "mappedPtrList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace collisionKernels
{

#define defineMFunc(i,j,k)                                                      \
static void moment##i##j##k                                                     \
(                                                                               \
    mappedScalarList& Meq_,                                                     \
    const scalar& m0,                                                           \
    const scalar& u,                                                            \
    const scalar& v,                                                            \
    const scalar& w,                                                            \
    const symmTensor& sigma                                                     \
)

/*---------------------------------------------------------------------------*\
                    Class BGKCollision Declaration
\*---------------------------------------------------------------------------*/

class BGKCollision
:
    public collisionKernel
{
    // Private data

        //- Collisional time scale
        dimensionedScalar tauCollisional_;


protected:

    //- Typedef of function pointer list
    typedef void (*momentFunction)
    (
        mappedScalarList& Meq,
        const scalar&,
        const scalar&,
        const scalar&,
        const scalar&,
        const symmTensor&
    );

    // Protected data

        //- Equilibrium velocity moments (for each size)
        mappedPtrList<volScalarField> Meq_;

        //- List of functions used to calculate equilibrium moments
        List<momentFunction> equilibriumMomentFunctions_;

        //- Conditioned velocity moments
        PtrList<mappedScalarList> velocityMoments_;

        //- Size conditioned equilibrium veloicity moments (Gaussian)
        PtrList<PtrList<mappedScalarList>> Gs_;

        //- Collisional times
        scalarListList Ks_;

        //- Step over which the equilibrium is taken implicitly while the
        //  moments are relaxed, and zero otherwise
        scalar implicitDeltaT_;


    // Protected functions

        //- The unit tensor on the velocity components of the set
        symmTensor identity() const;

        //- Covariance tensor of the velocity in a cell, from its moments.
        //  A variance that round-off has left negative is zero, with the
        //  covariances of its component
        symmTensor cellCovariance
        (
            const label celli,
            const scalar& u,
            const scalar& v,
            const scalar& w
        ) const;

        //- Covariance tensor of the equilibrium of a cell: isotropic, at
        //  the granular temperature of the cell
        virtual symmTensor equilibriumCovariance
        (
            const label celli,
            const scalar& u,
            const scalar& v,
            const scalar& w
        );

        //- Return the covariance tensor given a list of moments
        symmTensor covariance
        (
            const mappedScalarList& moments,
            const scalar& u,
            const scalar& v,
            const scalar& w
        );

        //- Collisional time scale in a cell without a size coordinate
        virtual scalar tau(const label celli) const;

        //- Return the coefficient of restitution
        virtual scalar e() const
        {
            return 1.0;
        }

        //- Functions used to define equilibrium moments
        //  Stored in a list so that moment existance does not have to be 
        // checked at every cell, for every itteration. The implementation of 
        // equilibrium moment functions are in equilibriumMomentFunctions.C
        defineMFunc(0,0,0);

        defineMFunc(0,0,1);
        defineMFunc(0,1,0);
        defineMFunc(1,0,0);

        defineMFunc(0,0,2);
        defineMFunc(0,1,1);
        defineMFunc(0,2,0);
        defineMFunc(1,0,1);
        defineMFunc(1,1,0);
        defineMFunc(2,0,0);

        defineMFunc(0,0,3);
        defineMFunc(0,1,2);
        defineMFunc(0,2,1);
        defineMFunc(0,3,0);
        defineMFunc(1,0,2);
        defineMFunc(1,1,1);
        defineMFunc(1,2,0);
        defineMFunc(2,0,1);
        defineMFunc(2,1,0);
        defineMFunc(3,0,0);

        defineMFunc(0,0,4);
        defineMFunc(0,1,3);
        defineMFunc(0,2,2);
        defineMFunc(0,3,1);
        defineMFunc(0,4,0);
        defineMFunc(1,0,3);
        defineMFunc(1,3,0);
        defineMFunc(2,0,2);
        defineMFunc(2,2,0);
        defineMFunc(3,0,1);
        defineMFunc(3,1,0);
        defineMFunc(4,0,0);

        defineMFunc(0,0,5);
        defineMFunc(0,1,4);
        defineMFunc(0,2,3);
        defineMFunc(0,3,2);
        defineMFunc(0,4,1);
        defineMFunc(0,5,0);
        defineMFunc(1,0,4);
        defineMFunc(1,4,0);
        defineMFunc(2,0,3);
        defineMFunc(2,3,0);
        defineMFunc(3,0,2);
        defineMFunc(3,2,0);
        defineMFunc(4,0,1);
        defineMFunc(4,1,0);
        defineMFunc(5,0,0);

        defineMFunc(0,1,5);
        defineMFunc(0,2,4);
        defineMFunc(0,4,2);
        defineMFunc(0,5,1);
        defineMFunc(2,0,4);
        defineMFunc(2,4,0);
        defineMFunc(1,0,5);
        defineMFunc(1,5,0);
        defineMFunc(4,0,2);
        defineMFunc(4,2,0);
        defineMFunc(5,0,1);
        defineMFunc(5,1,0);

        defineMFunc(0,2,5);
        defineMFunc(0,5,2);
        defineMFunc(2,0,5);
        defineMFunc(2,5,0);
        defineMFunc(5,0,2);
        defineMFunc(5,2,0);


public:

        //- Runtime type information
        TypeName("BGK");


    // Constructors

        //- Construct from components
        BGKCollision
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const velocityQuadratureApproximation& quadrature
        );


    //- Destructor
    virtual ~BGKCollision();


    // Member Functions

        //- Whether the kernel is implicit, its moments relaxed in relax and
        //  not integrated with the explicit sources
        virtual bool implicit() const
        {
            return implicit_;
        }

        //- Update equilibrium moments
        virtual void updateCells(const label celli);

        //- Relax the moments of the quadrature over a step towards the
        //  equilibrium, where the kernel is implicit
        virtual void relax
        (
            volVelocityMomentFieldSet& moments,
            const scalar deltaT
        );

        //- Return explicit collision source term
        virtual scalar explicitCollisionSource
        (
            const labelList& momentOrder,
            const label celli
        ) const;

        //- Source of the kernel in the transport of a moment: none
        virtual tmp<fvScalarMatrix> implicitCollisionSource
        (
            const volVelocityMoment& m
        ) const;

};

//- Add to funcs the equilibrium function of the moment of orders (i j k),
//  given without its trailing zeros, when the moment is an element of map,
//  and mark that element with one. The function writes the element of the
//  same orders of the list it is given, which has the orders of map.
#define addMomentFunction1(map,funcs,i)                                         \
if (map.found(i))                                                               \
{                                                                               \
    funcs.append(&moment##i##00);                                               \
    map(i) = 1;                                                                 \
}

#define addMomentFunction2(map,funcs,i,j)                                       \
if (map.found(i,j))                                                             \
{                                                                               \
    funcs.append(&moment##i##j##0);                                             \
    map(i,j) = 1;                                                               \
}

#define addMomentFunction3(map,funcs,i,j,k)                                     \
if (map.found(i,j,k))                                                           \
{                                                                               \
    funcs.append(&moment##i##j##k);                                             \
    map(i,j,k) = 1;                                                             \
}

#define momentFuncHeader(i,j,k)                                                 \
void                                                                            \
Foam::populationBalanceSubModels::collisionKernels::BGKCollision::moment##i##j##k\
(                                                                               \
    mappedScalarList& moments,                                                  \
    const scalar& m0,                                                           \
    const scalar& u,                                                            \
    const scalar& v,                                                            \
    const scalar& w,                                                            \
    const symmTensor& sigma                                                     \
)

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace collisionKernels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
