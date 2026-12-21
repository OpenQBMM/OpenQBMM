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

Foam::populationBalanceSubModels::impurityIncorporationModels::
adsorptionControlled::adsorptionControlled
(
    const dictionary& dict,
    const fvMesh& mesh,
    const soluteExchange& solute,
    const volScalarField& impurity
)
:
    impurityIncorporationModel(dict, mesh, solute, impurity),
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
    C_
    (
        eta_*rhoi_*surfaceFactor_
       /(3*solute.rhoCrystal()*solute.shapeFactor())
    )
{
    if (surfaceFactor_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "The entry surfaceFactor cannot be negative." << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
adsorptionControlled::latticeDepositRatio
(
    const label celli,
    const scalar
) const
{
    return C_*coverage(celli);
}


// ************************************************************************* //
