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

#include "partitionControlled.H"
#include "addToRunTimeSelectionTable.H"
#include <cmath>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{
    defineTypeNameAndDebug(partitionControlled, 0);

}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::impurityIncorporationModels::
partitionControlled::partitionControlled
(
    const dictionary& dict,
    const fvMesh& mesh,
    const soluteExchange& solute,
    const volScalarField& impurity
)
:
    impurityIncorporationModel(dict, mesh, solute, impurity),
    inhibition_()
{
    if (dict.found("inhibitionModel"))
    {
        // The law gives the growth factor alone, and what it would
        // incorporate is not read
        dictionary inhibitionDict(dict.subDict("inhibitionModel"));
        inhibitionDict.add("eta", scalar(0));
        inhibitionDict.add("rhoi", scalar(0));

        inhibition_ = impurityIncorporationModel::New
        (
            inhibitionDict,
            mesh,
            solute,
            impurity
        );
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
partitionControlled::concentrationRatio
(
    const label celli
) const
{
    return
        impurityConcentration(celli)
       /max(soluteConcentration(celli), scalar(SMALL));
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
partitionControlled::calcCoverage
(
    const label celli
) const
{
    return inhibition_ ? inhibition_->coverage(celli) : scalar(0);
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
partitionControlled::calcGrowthFactor
(
    const label celli,
    const scalar
) const
{
    return inhibition_ ? inhibition_->growthFactor(celli) : scalar(1);
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
partitionControlled::latticeDepositRatio
(
    const label celli,
    const scalar growthRate
) const
{
    // Empirical correlations can extrapolate to negative coefficients
    return
        max(partitionCoefficient(celli, growthRate), scalar(0))
       *concentrationRatio(celli);
}


// ************************************************************************* //
