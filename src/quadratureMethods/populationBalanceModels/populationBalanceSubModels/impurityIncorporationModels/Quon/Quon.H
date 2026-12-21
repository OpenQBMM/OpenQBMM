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
    Foam::populationBalanceSubModels::impurityIncorporationModels::Quon

Description
    Concentration-dependent partition coefficient of Quon et al. (Cryst.
    Growth Des. 12 (2012) 3036), as summarized by Capellades et al.
    (CrystEngComm 24 (2022) 1989),

        deltaC = a Ci/(Ci + C) + b,   r_inc = deltaC Ci/C.

    The correlation was fitted to product-averaged compositions; using it for
    the composition of each deposit is an additional assumption.

    \verbatim
        impurityIncorporationModel Quon;
        a       2.0;
        b       0.05;
    \endverbatim

SourceFiles
    Quon.C

\*---------------------------------------------------------------------------*/

#ifndef Quon_H
#define Quon_H

#include "partitionControlled.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{

/*---------------------------------------------------------------------------*\
                    Class Quon Declaration
\*---------------------------------------------------------------------------*/

class Quon
:
    public partitionControlled
{
    // Private data

        //- Slope and intercept of the correlation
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
    TypeName("Quon");


    // Constructors

        //- Construct from the dictionary of the model, the mesh, the solute
        //  and the concentration of the impurity
        Quon
        (
            const dictionary& dict,
            const fvMesh& mesh,
            const soluteExchange& solute,
            const volScalarField& impurity
        );


    //- Destructor
    virtual ~Quon() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace impurityIncorporationModels
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
