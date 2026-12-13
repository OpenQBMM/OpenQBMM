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
    Foam::denseAG::kineticTheoryModels::fluxSplittingFunctions::alphaG0

Description
    Flux splitting function of the volume fraction and the radial
    distribution function:
    \f[
        h_2 = 1 - \frac{1}{1 + \alpha^2 g_0^n}
    \f]
    where \f$ \alpha \f$ is the particle volume fraction, \f$ g_0 \f$ the
    radial distribution function and n the exponent h2FluxPow.

SourceFiles
    alphaG0.C

\*---------------------------------------------------------------------------*/

#ifndef alphaG0_H
#define alphaG0_H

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
                           Class alphaG0 Declaration
\*---------------------------------------------------------------------------*/

class alphaG0
:
    public fluxSplittingFunction
{

public:

    //- Runtime type information
    TypeName("alphaG0");


    // Constructors

        //- Construct from components
        alphaG0(const dictionary& dict);


    //- Destructor
    virtual ~alphaG0();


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
