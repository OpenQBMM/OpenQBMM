/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2021-2026 Alberto Passalacqua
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
    Foam::populationBalanceSubModels::growthModels::LageCondensation

Description
    Condensation at a rate proportional to the diameter of a particle,

    \f[
        \frac{d d}{d t} = C_g d,
    \f]

    with C_g the entry Cg [1/s], 0.5 by default, the growth law of the test
    problem of Lage (2011).

    Reference
    \verbatim
        "On the representation of QMOM as a weighted-residual method -
        The dual-quadrature method of generalized moments"
        P L C Lage
        Computers & Chemical Engineering
        Volume 35, Issue 11, Pages 2186-2203, 2011
    \endverbatim

SourceFiles
    LageCondensation.C

\*---------------------------------------------------------------------------*/

#ifndef LageCondensation_H
#define LageCondensation_H

#include "growthModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace growthModels
{

/*---------------------------------------------------------------------------*\
                    Class LageCondensation Declaration
\*---------------------------------------------------------------------------*/

class LageCondensation
:
    public growthModel
{
public:

        //- Runtime type information
        TypeName("LageCondensation");


    // Constructors

        //- Construct from components
        LageCondensation
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~LageCondensation();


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
