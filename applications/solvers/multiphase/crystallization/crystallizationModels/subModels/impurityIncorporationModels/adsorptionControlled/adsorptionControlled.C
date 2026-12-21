/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Junjie Li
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

#include "adsorptionControlled.H"
#include "addToRunTimeSelectionTable.H"
#include <cmath>
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{
    defineTypeNameAndDebug(adsorptionControlled, 0);

}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::impurityIncorporationModels::adsorptionControlled::adsorptionControlled
(
    const dictionary& dict,
    const fvMesh& mesh,
    const scalar rhoHost,
    const scalar volumeShapeFactor
)
:
    impurityIncorporationModel(dict, mesh, rhoHost, volumeShapeFactor),
    eta_(readNonNegative(dict, "eta")),
    rhoi_(readNonNegative(dict, "rhoi")),
    surfaceFactor_
    (
        dict.lookupOrDefault<scalar>
        (
            "surfaceFactor",
            constant::mathematical::pi
        )
    ),
    C_(eta_*rhoi_*surfaceFactor_/(3.0*rhoHost*volumeShapeFactor)),
    rMax_(dict.lookupOrDefault<scalar>("rMax", C_))
{
    if (!std::isfinite(surfaceFactor_) || surfaceFactor_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "surfaceFactor must be finite and non-negative, but is "
            << surfaceFactor_ << exit(FatalIOError);
    }

    if (!(C_ > 0))
    {
        FatalIOErrorInFunction(dict)
            << "The deposit ratio at full coverage, eta*rhoi*surfaceFactor"
            << "/(3 rhoHost kv) = " << C_ << ", must be positive."
            << exit(FatalIOError);
    }

    if (!std::isfinite(rMax_) || rMax_ < C_*(1.0 - ROOTSMALL))
    {
        FatalIOErrorInFunction(dict)
            << "rMax = " << rMax_ << " must not be smaller than the deposit "
            << "ratio at full coverage, " << C_ << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::adsorptionControlled::latticeDepositRatio
(
    const label celli,
    const scalar
) const
{
    return C_*coverage_[celli];
}


// ************************************************************************* //
