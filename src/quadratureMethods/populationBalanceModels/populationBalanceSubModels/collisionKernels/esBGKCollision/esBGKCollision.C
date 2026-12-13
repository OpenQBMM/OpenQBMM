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

\*---------------------------------------------------------------------------*/

#include "esBGKCollision.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace collisionKernels
{
    defineTypeNameAndDebug(esBGKCollision, 0);

    addToRunTimeSelectionTable
    (
        collisionKernel,
        esBGKCollision,
        dictionary
    );
}
}
}

// * * * * * * * * * * * * * Protected Functions * * * * * * * * * * * * * * //

Foam::symmTensor
Foam::populationBalanceSubModels::collisionKernels::esBGKCollision
::equilibriumCovariance
(
    const label celli,
    const scalar& u,
    const scalar& v,
    const scalar& w
)
{
    const symmTensor sigma(cellCovariance(celli, u, v, w));
    const symmTensor I(identity());

    // Granular temperature of the cell, on which the time scale is taken
    Theta_[celli] = tr(sigma)/nDimensions_;

    // The second moments at the end of the step over which the moments
    // are relaxed; those of the cell otherwise
    const scalar r =
        implicitDeltaT_ > 0 ? implicitDeltaT_/tau(celli) : scalar(0);

    const scalar Theta = Theta_[celli]/(1 + r*(1 - a1_ - b1_));

    return
        a1_*Theta*I
      + b1_*(sigma + r*a1_*Theta*I)/(1 + r*(1 - b1_));
}


Foam::scalar
Foam::populationBalanceSubModels::collisionKernels::esBGKCollision::tau
(
    const label celli
) const
{
    // Radial distribution of collisionKernel, which stops the run at or
    // above packing
    const scalar alpha = quadrature_.moments()(0)[celli];

    return
        zeta_*sqrt(Foam::constant::mathematical::pi)*dp_()[celli]
       /max(12.0*g0(alpha)*alpha*sqrt(Theta_[celli]), 1e-10);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::collisionKernels::esBGKCollision
::esBGKCollision
(
    const dictionary& dict,
    const fvMesh& mesh,
    const velocityQuadratureApproximation& quadrature
)
:
    BGKCollision(dict, mesh, quadrature),
    e_(readScalar(dict.lookup("e"))),
    b_(dict.lookupOrDefault<scalar>("b", 0)),
    Theta_
    (
        IOobject
        (
            "esBGK:Theta",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar("0", sqr(dimVelocity), Zero)
    ),
    zeta_(dict_.lookupOrDefault<scalar>("zeta", 1))
{
    scalar omega = (1.0 + e_)/2.0;
    scalar gamma = 1.0 - b_;
    a1_ = gamma*sqr(omega);
    b1_ = a1_ - 2.0*gamma*omega + 1.0;

    // The covariance of the equilibrium, a1 Theta I + b1 sigma, is not
    // negative for any covariance sigma of trace nD Theta
    if (a1_ < 0 || a1_ + nDimensions_*b1_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "b = " << b_ << " with e = " << e_ << " gives a covariance "
            << "of the equilibrium that can be negative: a1 = " << a1_
            << ", b1 = " << b1_ << "." << nl
            << "    b is at most one, and such that a1 + " << nDimensions_
            << " b1 is not negative." << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::collisionKernels::esBGKCollision
::~esBGKCollision()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::collisionKernels::esBGKCollision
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

    if (nSizes_ > 0)
    {
        return Meq_(momentOrder)[celli];
    }

    return
        (
            Meq_(momentOrder)[celli]
          - quadrature_.moments()(momentOrder)[celli]
        )/tau(celli);
}


// ************************************************************************* //
