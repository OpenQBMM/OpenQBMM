/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2026 Alberto Passalacqua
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
    Foam::denseAG::kineticTheoryModels::fluxSplittingFunctions::particlePressure

Description
    Flux splitting function of the share of the collisional and frictional
    particle pressure in the total particle pressure:
    \f[
        h_2 = \left(\frac{p_s}{p_s + p_k}\right)^n,
        \quad
        p_k = \max(\alpha \rho \Theta, p_{k,min}),
        \quad
        p_s = 4 \eta \alpha g_0 p_k + p_{fr}
    \f]
    where \f$ p_k \f$ is the kinetic pressure, \f$ p_s \f$ the collisional
    and frictional pressure, \f$ \eta = (1 + e)/2 \f$, e the coefficient of
    restitution, \f$ p_{fr} \f$ the frictional pressure, \f$ p_{k,min} \f$
    the keyword minPpk (default SMALL) and n the exponent h2FluxPow.

SourceFiles
    particlePressure.C

\*---------------------------------------------------------------------------*/

#ifndef particlePressure_H
#define particlePressure_H

#include "fluxSplittingFunction.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace denseAG
{
namespace kineticTheoryModels
{
namespace fluxSplittingFunctions
{

/*---------------------------------------------------------------------------*\
                        Class particlePressure Declaration
\*---------------------------------------------------------------------------*/

class particlePressure
:
    public fluxSplittingFunction
{
    // Private data

        //- Lower bound of the kinetic pressure [Pa]
        const dimensionedScalar minPpk_;


public:

    //- Runtime type information
    TypeName("particlePressure");


    // Constructors

        //- Construct from components
        particlePressure(const dictionary& dict);


    //- Destructor
    virtual ~particlePressure();


    // Member functions

        //- Return the fraction h2 of the flux carried by the hydrodynamic
        //  transport
        tmp<volScalarField> h2
        (
            const volScalarField& alpha1,
            const volScalarField& Theta,
            const volScalarField& g0,
            const volScalarField& rho1,
            const volScalarField& da,
            const volScalarField& ppfr,
            const dimensionedScalar& e
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fluxSplittingFunctions
} // End namespace kineticTheoryModels
} // End namespace denseAG
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
