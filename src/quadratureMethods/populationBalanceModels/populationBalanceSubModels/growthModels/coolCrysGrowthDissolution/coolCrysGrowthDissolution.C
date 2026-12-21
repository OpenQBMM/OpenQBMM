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

\*---------------------------------------------------------------------------*/

#include "coolCrysGrowthDissolution.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace growthModels
{
    defineTypeNameAndDebug(coolCrysGrowthDissolution, 0);

    addToRunTimeSelectionTable
    (
        growthModel,
        coolCrysGrowthDissolution,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::growthModels::coolCrysGrowthDissolution
::coolCrysGrowthDissolution
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    coolCrysGrowth(dict, mesh),
    CgDiss_("CgDiss", dimVelocity, dict),
    powCoeffDiss_(dict.get<scalar>("powCoeffDiss"))
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::growthModels::coolCrysGrowthDissolution::Kg
(
    const scalar& d,
    const label celli,
    const label environment
) const
{
    const scalar sigma = sigma_[celli];

    return
        sigma < 0
      ? -CgDiss_.value()*pow(-sigma, powCoeffDiss_)
      : coolCrysGrowth::Kg(d, celli, environment);
}


// ************************************************************************* //
