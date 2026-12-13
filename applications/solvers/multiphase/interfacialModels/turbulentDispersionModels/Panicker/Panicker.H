/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2017 OpenFOAM Foundation
    Copyright (C) 2026 Alberto Passalacqua
-------------------------------------------------------------------------------
2017-05-18 Jeff Heylmun:    Added support of polydisperse phase models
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
    Foam::denseAG::turbulentDispersionModels::Panicker

Description
    Bubble dispersion model of Panicker et al. Used to describe the drag
    induced by one bubble on neighbour bubbles, and to achieve hyperbolicity
    of the two-phase model.

    Reference
    \verbatim
        "On the hyperbolicity of the two-fluid model for gas-liquid bubbly
        flows"
        N Panicker, A Passalacqua, R O Fox
        Applied Mathematical Modelling
        Volume 57, Pages 432-447, 2018
    \endverbatim

SourceFiles
    Panicker.C

\*---------------------------------------------------------------------------*/

#ifndef Panicker_H
#define Panicker_H

#include "turbulentDispersionModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace denseAG
{

class phasePair;

namespace turbulentDispersionModels
{

/*---------------------------------------------------------------------------*\
                             Class Panicker Declaration
\*---------------------------------------------------------------------------*/

class Panicker
:
    public turbulentDispersionModel
{
    // Private data

        //- Dispersion coefficient
        const dimensionedScalar Cdis_;

        //- Residual phase fraction
        const dimensionedScalar residualAlpha_;


public:

    //- Runtime type information
    TypeName("Panicker");


    // Constructors

        //- Construct from a dictionary and a phase pair
        Panicker
        (
            const dictionary& dict,
            const phasePair& pair
        );


    //- Destructor
    virtual ~Panicker();


    // Member Functions

        //- Turbulent diffusivity
        //  multiplying the gradient of the phase-fraction
        virtual tmp<volScalarField> D(const label, const label) const;

        //- Mean turbulent diffusivity
        //  multiplying the gradient of the phase-fraction
        virtual tmp<volScalarField> D() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace turbulentDispersionModels
} // End namespace denseAG
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
