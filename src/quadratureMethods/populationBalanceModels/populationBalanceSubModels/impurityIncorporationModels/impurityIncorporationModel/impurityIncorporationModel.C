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

#include "impurityIncorporationModel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
    defineTypeNameAndDebug(impurityIncorporationModel, 0);
    defineRunTimeSelectionTable(impurityIncorporationModel, dictionary);
}
}


// * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModel::readNonNegative
(
    const dictionary& dict,
    const word& key
)
{
    const scalar value = dict.get<scalar>(key);

    if (value < 0)
    {
        FatalIOErrorInFunction(dict)
            << "The entry " << key << " cannot be negative." << nl
            << exit(FatalIOError);
    }

    return value;
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModel::readPositive
(
    const dictionary& dict,
    const word& key
)
{
    const scalar value = dict.get<scalar>(key);

    if (value <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "The entry " << key << " has to be positive." << nl
            << exit(FatalIOError);
    }

    return value;
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModel::readDimensioned
(
    const dictionary& dict,
    const word& key,
    const dimensionSet& dims,
    const bool strictlyPositive,
    const bool signFree
)
{
    const scalar value = dimensionedScalar(key, dims, dict).value();

    if (!signFree && (value < 0 || (strictlyPositive && value == 0)))
    {
        FatalIOErrorInFunction(dict)
            << "The entry " << key
            << (
                   strictlyPositive
                 ? " has to be positive."
                 : " cannot be negative."
               )
            << nl << exit(FatalIOError);
    }

    return value;
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModel::calcCoverage
(
    const label
) const
{
    return 0;
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModel::calcGrowthFactor
(
    const label,
    const scalar
) const
{
    return 1;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::impurityIncorporationModel::impurityIncorporationModel
(
    const dictionary& dict,
    const fvMesh& mesh,
    const soluteExchange& solute,
    const volScalarField& impurity
)
:
    mesh_(mesh),
    solute_(solute.C()),
    impurity_(impurity),
    T_(solute.T()),
    sigma_(solute.sigma()),
    rhoCrystal_(solute.rhoCrystal()),
    epsOcc_
    (
        dict.found("inclusion")
      ? readNonNegative(dict.subDict("inclusion"), "epsOcc")
      : 0
    )
{}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::populationBalanceSubModels::impurityIncorporationModel>
Foam::populationBalanceSubModels::impurityIncorporationModel::New
(
    const dictionary& dict,
    const fvMesh& mesh,
    const soluteExchange& solute,
    const volScalarField& impurity
)
{
    const word modelType(dict.get<word>("impurityIncorporationModel"));

    Info<< "Selecting impurityIncorporationModel " << modelType << endl;

    auto* ctorPtr = dictionaryConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            dict,
            "impurityIncorporationModel",
            modelType,
            *dictionaryConstructorTablePtr_
        ) << abort(FatalIOError);
    }

    return ctorPtr(dict, mesh, solute, impurity);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModel::depositRatio
(
    const label celli,
    const scalar growthRate
) const
{
    return
        latticeDepositRatio(celli, growthRate)
      + epsOcc_*impurityConcentration(celli)/rhoCrystal_;
}


// ************************************************************************* //
