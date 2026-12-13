/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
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
    Foam::fluxFunctions::AUSM

Description
    Face fluxes of the Euler equations by the advection upstream splitting
    method (AUSM) of Liou and Steffen (1993).

    The Mach numbers normal to the face, \f$ M_L = \mathbf{u}_L \cdot
    \mathbf{n}/a_L \f$ of the owner and \f$ M_R = \mathbf{u}_R \cdot
    \mathbf{n}/a_R \f$ of the neighbour, are each on the speed of sound of
    their side. For \f$ |M| < 1 \f$ the split Mach numbers and pressures are

    \f[
        M^\pm(M) = \pm \frac{(M \pm 1)^2}{4}, \qquad
        P^\pm(M) = \frac{(M \pm 1)^2 (2 \mp M)}{4},
    \f]

    and for \f$ |M| \geq 1 \f$ they are the upwind values
    \f$ M^\pm = (M \pm |M|)/2 \f$, \f$ P^\pm = (1 \pm \mathrm{sign}\,M)/2 \f$.
    The interface Mach number \f$ m = M^+(M_L) + M^-(M_R) \f$ convects the
    upwind state, the owner for \f$ m \geq 0 \f$ and the neighbour
    otherwise, and the split pressure acts on the momentum:

    \f[
        \mathbf{F} = m
        \left(\rho a, \rho a \mathbf{u}, \rho a H\right)_{L/R}
      + \left(0, p_{1/2} \mathbf{n}, 0\right), \qquad
        p_{1/2} = P^+(M_L) p_L + P^-(M_R) p_R.
    \f]

    Equal states give the Euler flux, a gas at rest the pressure alone, and
    two sides supersonic in the same direction the Euler flux of the upwind
    side; with one side subsonic the flux is not purely upwind.

    Reference
    \verbatim
        "A new flux splitting scheme"
        M-S Liou, C J Steffen Jr
        Journal of Computational Physics
        Volume 107, Pages 23-39, 1993
    \endverbatim

SourceFiles
    AUSMFlux.C

\*---------------------------------------------------------------------------*/

#ifndef AUSMFlux_H
#define AUSMFlux_H

#include "fluxFunction.H"
#include "volFields.H"
#include "surfaceFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fluxFunctions
{

/*---------------------------------------------------------------------------*\
                            Class AUSM Declaration
\*---------------------------------------------------------------------------*/

class AUSM : public fluxFunction
{
public:

    //- Runtime type information
    TypeName("AUSM");

    //- Construct from the mesh
    AUSM(const fvMesh& mesh);


    //- Destructor
    virtual ~AUSM();


    // Public Functions

        //- Update fluxes
        virtual void updateFluxes
        (
            surfaceScalarField& massFlux,
            surfaceVectorField& momentumFlux,
            surfaceScalarField& energyFlux,
            const volScalarField& rho,
            const volVectorField& U,
            const volScalarField& H,
            const volScalarField& p,
            const volScalarField& a
        );
};

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam
} // End namespace fluxFunctions

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif
