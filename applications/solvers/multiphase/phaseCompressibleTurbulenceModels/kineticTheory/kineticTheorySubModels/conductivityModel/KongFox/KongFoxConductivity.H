/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | Copyright (C) 2017-2026 Alberto Passalacqua
     \\/     M anipulation  |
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
    Foam::denseAG::kineticTheoryModels::conductivityModels::KongFox

Description
    Granular conductivity of Kong and Fox, which accounts for the relaxation
    of the particle velocity fluctuations by drag and by collisions:
    \f[
        \kappa = \frac{5}{2} \rho \Theta
        \frac{1 + \frac{12}{5} \eta^2 (4 \eta - 3) \alpha g_0}
        {3 \tau_p^{-1} + 4 \eta (41 - 33 \eta) \tau_c^{-1}}
    \f]
    with \f$ \eta \f$, \f$ \tau_p \f$ and \f$ \tau_c \f$ as in the
    viscosity model of Kong and Fox.

    Reference
    \verbatim
        "A solution algorithm for fluid-particle flows across all flow
        regimes"
        B Kong, R O Fox
        Journal of Computational Physics
        Volume 344, Pages 575-594, 2017
    \endverbatim

SourceFiles
    KongFoxConductivity.C

\*---------------------------------------------------------------------------*/

#ifndef KongFoxConductivity_H
#define KongFoxConductivity_H

#include "conductivityModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace denseAG
{
namespace kineticTheoryModels
{
namespace conductivityModels
{

/*---------------------------------------------------------------------------*\
                           Class KongFox Declaration
\*---------------------------------------------------------------------------*/

class KongFox
:
    public conductivityModel
{

public:

    //- Runtime type information
    TypeName("KongFox");


    // Constructors

        //- Construct from components
        KongFox(const dictionary& dict);


    //- Destructor
    virtual ~KongFox();


    // Member Functions

        //- Return the granular conductivity [kg/m/s]
        tmp<volScalarField> kappa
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

} // End namespace conductivityModels
} // End namespace kineticTheoryModels
} // End namespace denseAG
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
