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
    Foam::populationBalanceSubModels::growthModels::coolCrysGrowth

Description
    Growth of a crystal from a supersaturated solution at a power of the
    relative supersaturation sigma, independent of the size,

    \f[
        \frac{d L}{d t} = C_g (\sigma - \sigma_c)^p,
    \f]

    and zero where sigma does not exceed sigma_c.

    \table
        Property             | Description                  | Required | Default
        Cg                   | Rate coefficient [m/s]       | yes      |
        powCoeff             | Exponent p                   | yes      |
        sigmaGrowthCrit      | Threshold sigma_c            | no       | 0
        supersaturationField | Name of the field sigma      | no       | sigma
    \endtable

SourceFiles
    coolCrysGrowth.C

\*---------------------------------------------------------------------------*/

#ifndef coolCrysGrowth_H
#define coolCrysGrowth_H

#include "growthModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace growthModels
{

/*---------------------------------------------------------------------------*\
                       Class coolCrysGrowth Declaration
\*---------------------------------------------------------------------------*/

class coolCrysGrowth
:
    public growthModel
{
protected:

    // Protected data

        //- Exponent of the supersaturation
        const scalar powCoeff_;

        //- Relative supersaturation at which growth starts
        const scalar sigmaGrowthCrit_;

        //- Relative supersaturation
        const volScalarField& sigma_;


public:

    //- Runtime type information
    TypeName("coolCrysGrowth");


    // Constructors

        //- Construct from the dictionary of the model and the mesh
        coolCrysGrowth
        (
            const dictionary& dict,
            const fvMesh& mesh
        );


    //- Destructor
    virtual ~coolCrysGrowth() = default;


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
