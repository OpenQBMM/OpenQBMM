/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2015-2018 by Alberto Passalacqua
    Contributed 2018-07-31 to the OpenFOAM Foundation
    Copyright (C) 2018 OpenFOAM Foundation
    Copyright (C) 2019-2023 Alberto Passalacqua
    Copyright (C) 2026 Junjie Li
    Copyright (C) 2026 Alberto Passalacqua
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
    Foam::populationBalanceSubModels::aggregationKernels::
    thompsonAggregation

Description
    Aggregation kernel of Thompson (1968),

    \f[
        K_a = C_a \frac{(d_i^3 - d_j^3)^2}{d_i^3 + d_j^3},
    \f]

    with \f$C_a\f$ the entry Ca, 1 1/s by default. Particles of the same size
    do not aggregate.

    Reference
    \verbatim
        "A transformation of the stochastic equation for droplet coalescence"
        P D Thompson
        Proceedings of the International Conference on Cloud Physics
        Toronto, Pages 115-126, 1968
    \endverbatim

SourceFiles
    thompsonAggregation.C

\*---------------------------------------------------------------------------*/

#ifndef thompsonAggregation_H
#define thompsonAggregation_H

#include "aggregationKernel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{

/*---------------------------------------------------------------------------*\
                    Class thompsonAggregation Declaration
\*---------------------------------------------------------------------------*/

class thompsonAggregation
:
    public aggregationKernel
{


public:

    //- Runtime type information
    TypeName("thompsonAggregation");


    // Constructors

        //- Construct from components
        thompsonAggregation
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~thompsonAggregation() = default;


    // Member Functions

        //- Aggregation kernel of two particles [m3/s]
        virtual scalar Ka
        (
            const scalar& d1,
            const scalar& d2,
            const vector& Ur,
            const label celli,
            const label environment = 0
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace aggregationKernels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
