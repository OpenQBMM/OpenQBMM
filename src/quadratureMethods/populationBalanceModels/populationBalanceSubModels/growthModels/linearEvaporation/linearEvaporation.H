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
    Foam::populationBalanceSubModels::growthModels::linearEvaporation

Description
    Evaporation of a drop at a rate proportional to its volume,

    \f[
        \frac{d v}{d t} = -E_v v,
        \qquad
        \frac{d d}{d t} = \frac{2}{\pi d^2} \frac{d v}{d t}
          = -\frac{E_v d}{3},
    \f]

    the model giving dd/dt in this closed form, which the growth model
    takes to the abscissa (growthModel), where

    \vartable
        E_v         |  Evaporation coefficient, the entry Cg [1/s]
        v           |  Volume of a drop, pi d^3/6 [m^3]
        d           |  Diameter of a drop [m]
    \endvartable

SourceFiles
    linearEvaporation.C

\*---------------------------------------------------------------------------*/

#ifndef linearEvaporation_H
#define linearEvaporation_H

#include "growthModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace growthModels
{

/*---------------------------------------------------------------------------*\
                    Class linear Declaration
\*---------------------------------------------------------------------------*/

class linearEvaporation
:
    public growthModel
{
public:

        //- Runtime type information
        TypeName("linearEvaporation");


    // Constructors

        //- Construct from components
        linearEvaporation
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~linearEvaporation();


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
