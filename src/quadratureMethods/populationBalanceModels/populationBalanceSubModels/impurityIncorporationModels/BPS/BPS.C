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

#include "BPS.H"
#include "addToRunTimeSelectionTable.H"
#include <cmath>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{
    defineTypeNameAndDebug(BPS, 0);

    addToRunTimeSelectionTable
    (
        impurityIncorporationModel,
        BPS,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::impurityIncorporationModels::BPS::BPS
(
    const dictionary& dict,
    const fvMesh& mesh,
    const soluteExchange& solute,
    const volScalarField& impurity
)
:
    partitionControlled(dict, mesh, solute, impurity),
    keq_(readNonNegative(dict, "keq")),
    deltaB_(readDimensioned(dict, "deltaB", dimLength)),
    D_(readDimensioned(dict, "D", sqr(dimLength)/dimTime, true))
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
BPS::effectiveCoefficient
(
    const scalar keq,
    const scalar growthRate,
    const scalar deltaB,
    const scalar D
)
{
    if (keq <= 0)
    {
        return 0.0;
    }

    return keq/(keq + (1.0 - keq)*Foam::exp(-growthRate*deltaB/D));
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
BPS::partitionCoefficient
(
    const label,
    const scalar growthRate
) const
{
    return effectiveCoefficient(keq_, growthRate, deltaB_, D_);
}


// ************************************************************************* //
