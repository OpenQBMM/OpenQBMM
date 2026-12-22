/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2021-2023 Alberto Passalacqua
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
    Foam::populationBalanceSubModels::growthModels::coolCrysGrowthDissolution

Description
    The growth of coolCrysGrowth above saturation, and below it the
    dissolution

    \f[
        \frac{d L}{d t} = - C_d |\sigma|^{p_d}.
    \f]

    A crystal that dissolves becomes smaller, and is removed below the entry
    minD of the population balance, where it is given.

    \table
        Property     | Description                          | Required | Default
        CgDiss       | Coefficient C_d of dissolution [m/s] | yes      |
        powCoeffDiss | Exponent p_d of dissolution          | yes      |
    \endtable

    The other entries are those of coolCrysGrowth.

SourceFiles
    coolCrysGrowthDissolution.C

\*---------------------------------------------------------------------------*/

#ifndef coolCrysGrowthDissolution_H
#define coolCrysGrowthDissolution_H

#include "coolCrysGrowth.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace growthModels
{

/*---------------------------------------------------------------------------*\
                 Class coolCrysGrowthDissolution Declaration
\*---------------------------------------------------------------------------*/

class coolCrysGrowthDissolution
:
    public coolCrysGrowth
{
    // Private data

        //- Coefficient of the rate of dissolution
        const dimensionedScalar CgDiss_;

        //- Exponent of the undersaturation
        const scalar powCoeffDiss_;


public:

    //- Runtime type information
    TypeName("coolCrysGrowthDissolution");


    // Constructors

        //- Construct from the dictionary of the model and the mesh
        coolCrysGrowthDissolution
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~coolCrysGrowthDissolution() = default;


    // Member Functions

        //- Rate of change of the length of a crystal of length d in a cell,
        //  dL/dt [m/s]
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
