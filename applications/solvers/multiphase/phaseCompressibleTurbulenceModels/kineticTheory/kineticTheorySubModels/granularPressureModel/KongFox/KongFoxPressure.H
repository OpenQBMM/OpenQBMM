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
    Foam::denseAG::kineticTheoryModels::granularPressureModels::KongFox
Description
    Granular pressure of Kong and Fox for the anisotropic Gaussian model:
    the kinetic part is weighted by the fraction \f$ h_2 \f$ of the flux
    carried by the hydrodynamic transport,
    \f[
        p = \rho \alpha (h_2 + 4 \eta \alpha g_0) \Theta
    \f]
    with \f$ \eta = (1 + e)/2 \f$. The field h2Fn of the anisotropicGaussian
    model must be registered.

    Reference
    \verbatim
        "A solution algorithm for fluid-particle flows across all flow
        regimes"
        B Kong, R O Fox
        Journal of Computational Physics
        Volume 344, Pages 575-594, 2017
    \endverbatim

SourceFiles
    KongFoxPressure.C

\*---------------------------------------------------------------------------*/

#ifndef KongFoxPressure_H
#define KongFoxPressure_H

#include "granularPressureModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace denseAG
{
namespace kineticTheoryModels
{
namespace granularPressureModels
{

/*---------------------------------------------------------------------------*\
                           Class KongFox Declaration
\*---------------------------------------------------------------------------*/

class KongFox
:
    public granularPressureModel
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

        //- Return the granular pressure divided by Theta [kg/m^3]
        tmp<volScalarField> granularPressureCoeff
        (
            const volScalarField& alpha1,
            const volScalarField& g0,
            const volScalarField& rho1,
            const dimensionedScalar& e
        ) const;

        //- Return the derivative of granularPressureCoeff with respect to
        //  the volume fraction [kg/m^3]
        tmp<volScalarField> granularPressureCoeffPrime
        (
            const volScalarField& alpha1,
            const volScalarField& g0,
            const volScalarField& g0prime,
            const volScalarField& rho1,
            const dimensionedScalar& e
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace granularPressureModels
} // End namespace kineticTheoryModels
} // End namespace denseAG
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
