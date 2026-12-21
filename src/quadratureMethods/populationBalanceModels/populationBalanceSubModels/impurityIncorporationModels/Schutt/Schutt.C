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

#include "Schutt.H"
#include "addToRunTimeSelectionTable.H"
#include "physicoChemicalConstants.H"
#include <cmath>
#include "BPS.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{
    defineTypeNameAndDebug(Schutt, 0);

    addToRunTimeSelectionTable
    (
        impurityIncorporationModel,
        Schutt,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::impurityIncorporationModels::Schutt::Schutt
(
    const dictionary& dict,
    const fvMesh& mesh,
    const soluteExchange& solute,
    const volScalarField& impurity
)
:
    partitionControlled(dict, mesh, solute, impurity),
    xHsat_(readPositive(dict, "xHsat")),
    xIsat_(readPositive(dict, "xIsat")),
    deltaH_(readScalar(dict.lookup("deltaH"))),
    deltaB_(readDimensioned(dict, "deltaB", dimLength)),
    D_(readDimensioned(dict, "D", sqr(dimLength)/dimTime, true))
{
    if (!std::isfinite(deltaH_))
    {
        FatalIOErrorInFunction(dict)
            << "deltaH must be finite, but is " << deltaH_
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
Schutt::equilibriumCoefficient
(
    const label celli
) const
{
    const scalar Rgas = constant::physicoChemical::R.value();

    return
        xHsat_/xIsat_
       *Foam::exp(-deltaH_/(Rgas*temperature(celli)));
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
Schutt::partitionCoefficient
(
    const label celli,
    const scalar growthRate
) const
{
    return BPS::effectiveCoefficient
    (
        equilibriumCoefficient(celli),
        growthRate,
        deltaB_,
        D_
    );
}


// ************************************************************************* //
