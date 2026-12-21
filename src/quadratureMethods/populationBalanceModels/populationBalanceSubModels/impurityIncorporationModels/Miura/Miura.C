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

#include "Miura.H"
#include "addToRunTimeSelectionTable.H"
#include <cmath>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{
    defineTypeNameAndDebug(Miura, 0);

    addToRunTimeSelectionTable
    (
        impurityIncorporationModel,
        Miura,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::impurityIncorporationModels::Miura::Miura
(
    const dictionary& dict,
    const fvMesh& mesh,
    const soluteExchange& solute,
    const volScalarField& impurity
)
:
    partitionControlled(dict, mesh, solute, impurity),
    kappa1_(readPositive(dict, "kappa1")),
    kappa2_(readPositive(dict, "kappa2")),
    kappa3_(readPositive(dict, "kappa3")),
    Ke_(readPositive(dict, "Ke")),
    betaH_(readPositive(dict, "betaH")),
    betaI_(readPositive(dict, "betaI")),
    lambda0_(readPositive(dict, "lambda0"))
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
Miura::partitionCoefficient
(
    const label celli,
    const scalar
) const
{
    const scalar S = 1.0 + sigma_[celli];
    const scalar logS = Foam::log(max(S, scalar(1)));

    // Equilibrium limit; the step spacing diverges as S -> 1
    if (logS <= SMALL)
    {
        return Ke_;
    }

    const scalar lambda = lambda0_/logS;
    const scalar tanhHost = Foam::tanh(lambda);
    const scalar tanhImpurity = Foam::tanh(lambda/kappa1_);
    const scalar k1k3 = kappa1_*kappa3_;

    return
        k1k3*S
       /(
            k1k3/Ke_
          + tanhHost/tanhImpurity
           *(1.0 + kappa2_*tanhImpurity/betaI_)
           /(1.0 + tanhHost/betaH_)
           *(S - 1.0)
        );
}


// ************************************************************************* //
