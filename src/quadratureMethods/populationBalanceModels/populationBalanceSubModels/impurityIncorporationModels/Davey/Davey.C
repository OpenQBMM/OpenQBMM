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

#include "Davey.H"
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
    defineTypeNameAndDebug(Davey, 0);

    addToRunTimeSelectionTable
    (
        impurityIncorporationModel,
        Davey,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::impurityIncorporationModels::Davey::Davey
(
    const dictionary& dict,
    const fvMesh& mesh,
    const soluteExchange& solute,
    const volScalarField& impurity
)
:
    adsorptionControlled(dict, mesh, solute, impurity),
    deltaG_(readScalar(dict.lookup("deltaG"))),
    Mi_(readPositive(dict, "Mi")),
    Mh_(readPositive(dict, "Mh")),
    Msolvent_(readPositive(dict, "Msolvent")),
    rhoSolvent_(readPositive(dict, "rhoSolvent"))
{
    if (!std::isfinite(deltaG_))
    {
        FatalIOErrorInFunction(dict)
            << "deltaG must be finite, but is " << deltaG_
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
Davey::calcCoverage
(
    const label celli
) const
{
    const scalar Rgas = constant::physicoChemical::R.value();

    const scalar ni = impurityConcentration(celli)/Mi_;
    const scalar X =
        ni/(ni + soluteConcentration(celli)/Mh_ + rhoSolvent_/Msolvent_);
    const scalar KX = Foam::exp(-deltaG_/(Rgas*temperature(celli)))*X;

    if (!std::isfinite(KX))
    {
        FatalErrorInFunction
            << "The adsorption constant overflowed in cell " << celli
            << " for deltaG = " << deltaG_ << " and T = " << T_[celli]
            << exit(FatalError);
    }

    return KX/(1.0 + KX);
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
Davey::calcGrowthFactor
(
    const label,
    const scalar coverage
) const
{
    return 1.0 - coverage;
}


// ************************************************************************* //
