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

#include "KubotaMullin.H"
#include "addToRunTimeSelectionTable.H"
#include "physicoChemicalConstants.H"
#include <cmath>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{
    defineTypeNameAndDebug(KubotaMullin, 0);

    addToRunTimeSelectionTable
    (
        impurityIncorporationModel,
        KubotaMullin,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::impurityIncorporationModels::
KubotaMullin::KubotaMullin
(
    const dictionary& dict,
    const fvMesh& mesh,
    const soluteExchange& solute,
    const volScalarField& impurity
)
:
    adsorptionControlled(dict, mesh, solute, impurity),
    K_(readDimensioned(dict, "K", inv(dimDensity))),
    deltaG_(dict.getOrDefault<scalar>("deltaG", 0)),
    beta_(readDimensioned(dict, "beta", dimTemperature))
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
KubotaMullin::calcCoverage
(
    const label celli
) const
{
    const scalar K =
        K_
       *exp
        (
            deltaG_/(constant::physicoChemical::R.value()*temperature(celli))
        );

    return langmuir(K, impurityConcentration(celli));
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
KubotaMullin::calcGrowthFactor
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

    // The effectiveness factor diverges as sigma -> 0: no growth
    if (sigma <= SMALL)
    {
        return 0.0;
    }

    return max(1.0 - beta_*coverage/(temperature(celli)*sigma), scalar(0));
}


// ************************************************************************* //
