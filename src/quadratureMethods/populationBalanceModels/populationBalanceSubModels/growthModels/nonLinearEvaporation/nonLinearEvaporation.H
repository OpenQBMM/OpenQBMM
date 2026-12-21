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
    Foam::populationBalanceSubModels::growthModels::nonLinearEvaporation

Description
    Evaporation of a drop by the d-square law,

    \f[
        \frac{d v}{d t} = -\frac{E_v}{2}
            \left( \frac{3 v}{4 \pi} \right)^{1/3} = -\frac{E_v d}{4},
        \qquad
        \frac{d d}{d t} = \frac{2}{\pi d^2} \frac{d v}{d t}
          = -\frac{E_v}{2 \pi d},
    \f]

    so that d^2 falls at the rate E_v/pi. The model gives dd/dt in this
    closed form, at a diameter bounded below by SMALL, where the rate is
    singular, and the growth model takes it to the abscissa (growthModel),
    where

    \vartable
        E_v         |  Evaporation coefficient, the entry Cg [m^2/s]
        v           |  Volume of a drop, pi d^3/6 [m^3]
        d           |  Diameter of a drop [m]
    \endvartable

SourceFiles
    nonLinearEvaporation.C

\*---------------------------------------------------------------------------*/

#ifndef nonLinearEvaporation_H
#define nonLinearEvaporation_H

#include "growthModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace growthModels
{

/*---------------------------------------------------------------------------*\
                 Class nonLinearEvaporation Declaration
\*---------------------------------------------------------------------------*/

class nonLinearEvaporation
:
    public growthModel
{
public:

        //- Runtime type information
        TypeName("nonLinearEvaporation");


    // Constructors

        //- Construct from components
        nonLinearEvaporation
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~nonLinearEvaporation();


    // Member Functions

        //- Rate of change of the diameter of a particle of diameter d,
        //  dd/dt [m/s]
        virtual scalar Kg
        (
            const scalar& d,
            const label celli,
            const label environment = 0
        ) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace growthModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
