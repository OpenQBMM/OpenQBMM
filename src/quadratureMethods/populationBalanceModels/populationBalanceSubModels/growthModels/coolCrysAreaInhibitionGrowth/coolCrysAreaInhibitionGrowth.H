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
    Foam::populationBalanceSubModels::growthModels::coolCrysAreaInhibitionGrowth

Description
    The growth of coolCrysGrowth slowed down by the area of the crystals in
    the cell, taken as the second moment m_2 of the length,

    \f[
        \frac{d L}{d t} =
            \frac{C_g (\sigma - \sigma_c)^p}{1 + (\alpha_A m_2)^q}.
    \f]

    \table
        Property     | Description                          | Required | Default
        alphaArea    | Coefficient alpha_A [m]              | yes      |
        areaPower    | Exponent q                           | no       | 1
        m2Name       | Second moment | no | moment.2.populationBalance
    \endtable

    The other entries are those of coolCrysGrowth.

SourceFiles
    coolCrysAreaInhibitionGrowth.C

\*---------------------------------------------------------------------------*/

#ifndef coolCrysAreaInhibitionGrowth_H
#define coolCrysAreaInhibitionGrowth_H

#include "coolCrysGrowth.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace growthModels
{

/*---------------------------------------------------------------------------*\
                Class coolCrysAreaInhibitionGrowth Declaration
\*---------------------------------------------------------------------------*/

class coolCrysAreaInhibitionGrowth
:
    public coolCrysGrowth
{
    // Private data

        //- Coefficient of the area
        const dimensionedScalar alphaArea_;

        //- Exponent of the area
        const scalar areaPower_;

        //- Second moment of the length
        const volScalarField& m2_;


public:

    //- Runtime type information
    TypeName("coolCrysAreaInhibitionGrowth");


    // Constructors

        //- Construct from the dictionary of the model and the mesh
        coolCrysAreaInhibitionGrowth
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~coolCrysAreaInhibitionGrowth() = default;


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
