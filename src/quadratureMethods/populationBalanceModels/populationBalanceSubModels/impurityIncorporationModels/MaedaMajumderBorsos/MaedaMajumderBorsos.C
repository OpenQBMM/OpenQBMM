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

#include "MaedaMajumderBorsos.H"
#include "addToRunTimeSelectionTable.H"
#include <cmath>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{
    defineTypeNameAndDebug(MaedaMajumderBorsos, 0);

    addToRunTimeSelectionTable
    (
        impurityIncorporationModel,
        MaedaMajumderBorsos,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::impurityIncorporationModels::
MaedaMajumderBorsos::MaedaMajumderBorsos
(
    const dictionary& dict,
    const fvMesh& mesh,
    const soluteExchange& solute,
    const volScalarField& impurity
)
:
    partitionControlled(dict, mesh, solute, impurity),
    Ke_(readNonNegative(dict, "Ke")),
    Gmin_(readDimensioned(dict, "Gmin", dimLength/dimTime, true)),
    km0_(readDimensioned(dict, "km0", dimLength/dimTime, true)),
    Mi_(readPositive(dict, "Mi")),
    Mh_(readPositive(dict, "Mh")),
    partitionScale_(dict.lookupOrDefault<scalar>("partitionScale", 1.0))
{
    if (Ke_ > 1)
    {
        FatalIOErrorInFunction(dict)
            << "Ke must lie in [0, 1], but is " << Ke_ << exit(FatalIOError);
    }

    if (!std::isfinite(partitionScale_) || partitionScale_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "partitionScale must be finite and non-negative, but is "
            << partitionScale_ << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
MaedaMajumderBorsos::massTransferCoefficient
(
    const scalar growthRate
) const
{
    if (growthRate <= ROOTSMALL*km0_)
    {
        return km0_;
    }

    return growthRate/(-std::expm1(-growthRate/km0_));
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
MaedaMajumderBorsos::distributionCoefficient
(
    const scalar growthRate
) const
{
    if (growthRate <= 0)
    {
        return 0.0;
    }

    const scalar e =
        Gmin_*massTransferCoefficient(growthRate)
       /(growthRate*massTransferCoefficient(Gmin_));

    return max(1.0 - (1.0 - Ke_)*Foam::sqrt(e), scalar(0));
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
MaedaMajumderBorsos::partitionCoefficient
(
    const label,
    const scalar growthRate
) const
{
    return distributionCoefficient(growthRate);
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
MaedaMajumderBorsos::latticeDepositRatio
(
    const label celli,
    const scalar growthRate
) const
{
    const scalar ni = impurityConcentration(celli)/Mi_;
    const scalar nh = soluteConcentration(celli)/Mh_;

    if (ni <= 0)
    {
        return 0.0;
    }

    const scalar chiSol = ni/(ni + nh);
    const scalar chiC =
        partitionScale_*distributionCoefficient(growthRate)*chiSol;

    if (chiC >= 1.0)
    {
        FatalErrorInFunction
            << "The solid impurity mole fraction reached " << chiC
            << " in cell " << celli << ". Reduce partitionScale."
            << exit(FatalError);
    }

    return chiC/(1.0 - chiC)*Mi_/Mh_;
}


// ************************************************************************* //
