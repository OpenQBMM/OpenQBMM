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

Class
    Foam::velocityAdvection::firstOrderFluidVelocity

Description
    First-order transport of the moments of a distribution whose nodes all
    move with the velocity of the fluid that carries them, as the mixture
    fraction and the compositions conditioned on it.

    Every moment obeys
    \f[
        \frac{\partial m}{\partial t} + \nabla \cdot (U m) = 0,
    \f]
    and the moments of a face are those of the cell upwind of it, so that
    the moments and the conditional means of a cell stay realizable up to a
    Courant number of one. The flux is the one of the fluid, named by phi.
    Where it is a mass flux the distribution is mass-weighted and the
    scheme gives div(rho U m), rho named by rho; realizability then holds
    where the solver solves the continuity equation with the same flux
    before the moments.

SourceFiles
    firstOrderFluidVelocityAdvection.C

\*---------------------------------------------------------------------------*/

#ifndef firstOrderFluidVelocityAdvection_H
#define firstOrderFluidVelocityAdvection_H

#include "velocityMomentAdvection.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace velocityAdvection
{

/*---------------------------------------------------------------------------*\
                       Class firstOrderFluidVelocity Declaration
\*---------------------------------------------------------------------------*/

class firstOrderFluidVelocity
:
    public velocityMomentAdvection
{
    // Private data

        //- Name of the flux of the fluid that carries the distribution
        const word phiName_;

        //- Name of the density of the fluid, read where the flux is a
        //  mass flux
        const word rhoName_;

        //- The mesh, to find the flux on
        const fvMesh& mesh_;


    // Private Member Functions

        //- The flux of the fluid
        const surfaceScalarField& phi() const;


public:

    //- Runtime type information
    TypeName("firstOrderFluidVelocity");


    // Constructors

        //- Construct from a dictionary and a quadrature approximation
        firstOrderFluidVelocity
        (
            const dictionary& dict,
            const velocityQuadratureApproximation& quadrature,
            const List<supportType>& supports
        );


    //- Destructor
    virtual ~firstOrderFluidVelocity();


    // Member Functions

        //- Whether the flux of the fluid is a mass flux
        virtual bool densityWeighted() const;

        //- The largest Courant number the moments stay realizable at: the
        //  moments of a cell are a convex combination of those it is
        //  updated from up to one
        virtual scalar realizableCo() const;

        //- The factor on the step at which the Courant number of the flux
        //  of the fluid reaches realizableCo(), GREAT where nothing flows
        virtual scalar realizableDeltaTFactor() const;

        //- The Courant number of the flux of the fluid
        virtual scalar CoNum() const;

        //- Update the advection terms of the moments
        virtual void update();

        //- Update them with the flux given instead of the one of the fluid
        virtual void update
        (
            const surfaceScalarField& phi,
            const bool wallCollisions
        );

        //- Not used by a distribution whose nodes share their velocity
        virtual void update
        (
            const mappedPtrList<volVectorField>& Us,
            const bool wallCollisions
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace velocityAdvection
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
