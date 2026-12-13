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
    Foam::fluxFunctions::AUSMPlus

Description
    Face fluxes of the Euler equations by the AUSM+ scheme of Liou (1996).

    The two sides share the speed of sound of the interface, here the
    geometric mean \f$ a_{1/2} = \sqrt{a_L a_R} \f$, one of the simple
    choices of Liou (1996); it gives up the exact capture of a stationary
    normal shock that his form based on the critical speed of sound has.
    The Mach numbers normal to the face are on it, \f$ M_{L,R} =
    \mathbf{u}_{L,R} \cdot \mathbf{n}/a_{1/2} \f$. For \f$ |M| < 1 \f$
    the split Mach numbers of fourth degree and the split pressures of fifth
    degree are

    \f[
        \mathcal{M}^\pm(M) = \pm \frac{(M \pm 1)^2}{4}
          \pm \beta (M^2 - 1)^2, \qquad
        \mathcal{P}^\pm(M) = \frac{(M \pm 1)^2 (2 \mp M)}{4}
          \pm \alpha M (M^2 - 1)^2,
    \f]

    with \f$ \alpha = 3/16 \f$ and \f$ \beta = 1/8 \f$, and for
    \f$ |M| \geq 1 \f$ they are the upwind values
    \f$ \mathcal{M}^\pm = (M \pm |M|)/2 \f$,
    \f$ \mathcal{P}^\pm = (1 \pm \mathrm{sign}\,M)/2 \f$. With the interface
    Mach number \f$ m = \mathcal{M}^+(M_L) + \mathcal{M}^-(M_R) \f$ and its
    parts \f$ m^\pm = (m \pm |m|)/2 \f$,

    \f[
        \mathbf{F} = a_{1/2} \left(m^+ \Phi_L + m^- \Phi_R\right)
      + \left(0, p_{1/2} \mathbf{n}, 0\right), \qquad
        p_{1/2} = \mathcal{P}^+(M_L) p_L + \mathcal{P}^-(M_R) p_R,
    \f]

    where \f$ \Phi = (\rho, \rho \mathbf{u}, \rho H) \f$. Equal states give
    the Euler flux, a gas at rest the pressure alone, and two sides
    supersonic on \f$ a_{1/2} \f$ in the same direction the Euler flux of
    the upwind side; with one side subsonic the flux is not purely upwind.

    Reference
    \verbatim
        "A sequel to AUSM: AUSM+"
        M-S Liou
        Journal of Computational Physics
        Volume 129, Pages 364-382, 1996
    \endverbatim

SourceFiles
    AUSMPlusFlux.C

\*---------------------------------------------------------------------------*/

#ifndef AUSMPlusFlux_H
#define AUSMPlusFlux_H

#include "fluxFunction.H"
#include "volFields.H"
#include "surfaceFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace fluxFunctions
{

/*---------------------------------------------------------------------------*\
                          Class AUSMPlus Declaration
\*---------------------------------------------------------------------------*/

class AUSMPlus
:
    public fluxFunction
{
    // Private Data

        //- Coefficient of the split pressures, 3/16
        const scalar alpha_;

        //- Coefficient of the split Mach numbers, 1/8
        const scalar beta_;

public:

    //- Runtime type information
    TypeName("AUSMPlus");

    //- Construct from the mesh
    AUSMPlus(const fvMesh& mesh);


    //- Destructor
    virtual ~AUSMPlus();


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
