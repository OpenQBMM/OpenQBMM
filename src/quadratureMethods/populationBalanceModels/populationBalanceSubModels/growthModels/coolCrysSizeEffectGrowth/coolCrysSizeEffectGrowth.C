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

#include "coolCrysSizeEffectGrowth.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace growthModels
{
    defineTypeNameAndDebug(coolCrysSizeEffectGrowth, 0);

    addToRunTimeSelectionTable
    (
        growthModel,
        coolCrysSizeEffectGrowth,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::growthModels::coolCrysSizeEffectGrowth
::coolCrysSizeEffectGrowth
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    coolCrysGrowth(dict, mesh),
    Lc_("Lc", dimLength, dict),
    qSize_(dict.getOrDefault<scalar>("qSize", 2))
{
    if (Lc_.value() <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "The length Lc has to be positive." << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::growthModels::coolCrysSizeEffectGrowth::Kg
(
    const scalar& d,
    const label celli,
    const label environment
) const
{
    return
        coolCrysGrowth::Kg(d, celli, environment)
       /(1 + pow(max(d, scalar(0))/Lc_.value(), qSize_));
}


// ************************************************************************* //
