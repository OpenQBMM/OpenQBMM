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

\*---------------------------------------------------------------------------*/

#include "CabreraVermilyea.H"
#include "addToRunTimeSelectionTable.H"
#include <cmath>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{
    defineTypeNameAndDebug(CabreraVermilyea, 0);

    addToRunTimeSelectionTable
    (
        impurityIncorporationModel,
        CabreraVermilyea,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::impurityIncorporationModels::
CabreraVermilyea::CabreraVermilyea
(
    const dictionary& dict,
    const fvMesh& mesh,
    const soluteExchange& solute,
    const volScalarField& impurity
)
:
    adsorptionControlled(dict, mesh, solute, impurity),
    K_(readDimensioned(dict, "K", inv(dimDensity))),
    beta_(readDimensioned(dict, "beta", dimTemperature))
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
CabreraVermilyea::calcCoverage
(
    const label celli
) const
{
    return langmuir(K_, impurityConcentration(celli));
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
CabreraVermilyea::calcGrowthFactor
(
    const label celli,
    const scalar coverage
) const
{
    if (coverage <= 0 || beta_ <= 0)
    {
        return 1.0;
    }

    const scalar sigma = sigma_[celli];

    if (sigma <= SMALL)
    {
        return 0.0;
    }

    return Foam::sqrt
    (
        max
        (
            1.0 - 2.0*beta_*coverage/(temperature(celli)*sigma),
            scalar(0)
        )
    );
}


// ************************************************************************* //
