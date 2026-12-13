/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2018 by Alberto Passalacqua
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
    Foam::populationBalanceSubModels::collisionKernels::esBGKCollision

Description
    Extension of the BGK collisional model that includes the coefficient
    of restitution \f$e\f$ and a covariance of the equilibrium that keeps
    part of that of the cell,

    \f[
        \boldsymbol{\lambda} = a_1 \Theta \mathbf{I}
          + b_1 \boldsymbol{\sigma}, \quad
        a_1 = \gamma \omega^2, \quad
        b_1 = a_1 - 2 \gamma \omega + 1
    \f]

    with \f$\omega = (1 + e)/2\f$, \f$\gamma = 1 - b\f$,
    \f$\boldsymbol{\sigma}\f$ the covariance of the velocity and
    \f$\Theta\f$ the granular temperature. The entry b is such that
    \f$\boldsymbol{\lambda}\f$ is not negative for any covariance:
    \f$b \le 1\f$ and \f$a_1 + n_D b_1 \ge 0\f$, with \f$n_D\f$ the
    number of velocity components. The radial distribution function of a
    monodisperse system is that of collisionKernel, and the time scale

    \f[
        \tau = \frac{\zeta \sqrt{\pi} d}{12 g_0 \alpha \sqrt{\Theta}}
    \f]

    The implicit kernel relaxes the moments as BGK does. Here the
    covariance of the equilibrium changes with the collisions, and is
    taken at the end of the step: with \f$r = \Delta t/\tau\f$ and
    \f$\tau\f$ on the transported moments,

    \f[
        \Theta^{n+1} = \frac{\Theta^*}{1 + r (1 - a_1 - b_1)}, \quad
        \boldsymbol{\sigma}^{n+1} =
        \frac{\boldsymbol{\sigma}^* + r a_1 \Theta^{n+1} \mathbf{I}}
        {1 + r (1 - b_1)}
    \f]

    which is the implicit Euler step of the second moments, so that the
    energy of inelastic collisions decays at any \f$r\f$.

SourceFiles
    esBGKCollision.C

\*---------------------------------------------------------------------------*/

#ifndef esBGKCollision_H
#define esBGKCollision_H

#include "BGKCollision.H"
#include "mappedPtrList.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace collisionKernels
{

/*---------------------------------------------------------------------------*\
                    Class esBGKCollision Declaration
\*---------------------------------------------------------------------------*/

class esBGKCollision
:
    public BGKCollision
{
    // Private data

        //- Coefficient of restitution
        scalar e_;

        //- ES-BGK parameter
        scalar b_;

        //- Coefficients
        scalar a1_, b1_;

        //- Granular temperature
        volScalarField Theta_;

        //- Coefficient related to Prandtl number
        scalar zeta_;


protected:

    // Protected Functions

        //- Covariance tensor of the equilibrium of a cell, at the end of
        //  the step where the moments are being relaxed. Sets the granular
        //  temperature of the cell, which tau reads
        virtual symmTensor equilibriumCovariance
        (
            const label celli,
            const scalar& u,
            const scalar& v,
            const scalar& w
        );

        //- Collisional time scale in a cell, at its granular temperature
        virtual scalar tau(const label celli) const;

        //- Return the coefficient of restitution
        virtual scalar e() const
        {
            return e_;
        }


public:

        //- Runtime type information
        TypeName("esBGK");


    // Constructors

        //- Construct from components
        esBGKCollision
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const velocityQuadratureApproximation& quadrature
        );


    //- Destructor
    virtual ~esBGKCollision();


    // Member Functions

        //- Return explicit collision source term
        virtual scalar explicitCollisionSource
        (
            const labelList& momentOrder,
            const label celli
        ) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace collisionKernels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
