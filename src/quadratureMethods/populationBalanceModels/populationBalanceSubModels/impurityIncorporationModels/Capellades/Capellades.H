/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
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
    Foam::populationBalanceSubModels::impurityIncorporationModels::Capellades

Description
    Growth-rate-dependent partition coefficient of Capellades et al. (Cryst.
    Growth Des. 19 (2019) 4008),

        deltaC = a G_L + b,   r_inc = deltaC Ci/C.

    The slope is given in SI units here [s/m]; the published regressions use
    G in um/s, so a published slope in s/um is multiplied by 1e6. The
    correlation was fitted to product-averaged compositions; using it for the
    composition of each deposit is an additional assumption. A negative
    coefficient is taken as zero.

    \verbatim
        impurityIncorporationModel Capellades;
        a       a [0 -1 1 0 0 0 0] 2.633e7;     // 26.33 s/um
        b       -0.133;
    \endverbatim

SourceFiles
    Capellades.C

\*---------------------------------------------------------------------------*/

#ifndef Capellades_H
#define Capellades_H

#include "partitionControlled.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{

/*---------------------------------------------------------------------------*\
                    Class Capellades Declaration
\*---------------------------------------------------------------------------*/

class Capellades
:
    public partitionControlled
{
    // Private data

        //- Slope [s/m] and intercept of the correlation
        scalar a_;
        scalar b_;


protected:

    // Protected Member Functions

        //- Solid/liquid partition coefficient of the deposit
        virtual scalar partitionCoefficient
        (
            const label celli,
            const scalar growthRate
        ) const override;

public:

    //- Runtime type information
    TypeName("Capellades");


    // Constructors

        //- Construct from the dictionary of the model, the mesh, the solute
        //  and the concentration of the impurity
        Capellades
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const soluteExchange& solute,
            const volScalarField& impurity
        );


    //- Destructor
    virtual ~Capellades() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace impurityIncorporationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
