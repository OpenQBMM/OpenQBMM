/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2017-2026 Alberto Passalacqua
-------------------------------------------------------------------------------
2017-06-26 Jeff Heylmun:    Changed alpha to phase so that twoPhaseSystem can
                            be accessed
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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
    Foam::denseAG::kineticTheoryModels::viscosityModels::KongFox
Description
    Granular viscosity of Kong and Fox, which accounts for the relaxation of
    the particle velocity fluctuations by drag and by collisions:
    \f[
        \nu = \frac{\Theta}{2}
        \frac{1 + \frac{8}{5} \eta (3 \eta - 2) \alpha g_0}
        {\tau_p^{-1} + \eta (2 - \eta) \tau_c^{-1}},
        \quad
        \tau_p^{-1} = \frac{\alpha_c K}{\rho},
        \quad
        \tau_c^{-1} = \frac{6 \alpha g_0 \sqrt{\Theta}}{d \sqrt{\pi}}
    \f]
    where \f$ \eta = (1 + e)/2 \f$, e is the coefficient of restitution,
    \f$ \alpha \f$ and \f$ \alpha_c \f$ the volume fractions of the
    particles and of the fluid, K the phase-intensive drag coefficient,
    \f$ \rho \f$ and d the density and the diameter of the particles and
    \f$ g_0 \f$ the radial distribution function.

    Reference
    \verbatim
        "A solution algorithm for fluid-particle flows across all flow
        regimes"
        B Kong, R O Fox
        Journal of Computational Physics
        Volume 344, Pages 575-594, 2017
    \endverbatim

SourceFiles
    KongFoxViscosity.C

\*---------------------------------------------------------------------------*/

#ifndef KongFoxViscosity_H
#define KongFoxViscosity_H

#include "viscosityModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace denseAG
{
namespace kineticTheoryModels
{
namespace viscosityModels
{

/*---------------------------------------------------------------------------*\
                           Class KongFox Declaration
\*---------------------------------------------------------------------------*/

class KongFox
:
    public viscosityModel
{

public:

    //- Runtime type information
    TypeName("KongFox");


    // Constructors

        //- Construct from components
        KongFox(const dictionary& dict);


    //- Destructor
    virtual ~KongFox();


    // Member functions

        //- Return the granular kinematic viscosity [m^2/s]
        tmp<volScalarField> nu
        (
            const phaseModel& alpha1,
            const volScalarField& Theta,
            const volScalarField& g0,
            const volScalarField& rho1,
            const volScalarField& da,
            const dimensionedScalar& e
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace viscosityModels
} // End namespace kineticTheoryModels
} // End namespace denseAG
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
