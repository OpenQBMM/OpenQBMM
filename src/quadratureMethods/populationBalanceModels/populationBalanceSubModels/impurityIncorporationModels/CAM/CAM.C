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

#include "CAM.H"
#include "addToRunTimeSelectionTable.H"
#include <cmath>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{
    defineTypeNameAndDebug(CAM, 0);

    addToRunTimeSelectionTable
    (
        impurityIncorporationModel,
        CAM,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::impurityIncorporationModels::CAM::CAM
(
    const dictionary& dict,
    const fvMesh& mesh,
    const soluteExchange& solute,
    const volScalarField& impurity
)
:
    adsorptionControlled(dict, mesh, solute, impurity),
    Ki_(readDimensioned(dict, "Ki", inv(dimDensity))),
    Ks_(readDimensioned(dict, "Ks", inv(dimDensity)))
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::CAM::calcCoverage
(
    const label celli
) const
{
    const scalar numerator = Ki_*impurityConcentration(celli);

    return numerator/(1.0 + numerator + Ks_*soluteConcentration(celli));
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
CAM::calcGrowthFactor
(
    const label,
    const scalar coverage
) const
{
    return 1.0 - coverage;
}


// ************************************************************************* //
