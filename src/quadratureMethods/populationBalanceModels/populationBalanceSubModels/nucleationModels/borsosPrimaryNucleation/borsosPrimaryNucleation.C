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

#include "borsosPrimaryNucleation.H"
#include "addToRunTimeSelectionTable.H"
#include "physicoChemicalConstants.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace nucleationModels
{
    defineTypeNameAndDebug(borsosPrimaryNucleation, 0);

    addToRunTimeSelectionTable
    (
        nucleationModel,
        borsosPrimaryNucleation,
        dictionary
    );
}
}
}


// * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::nucleationModels::borsosPrimaryNucleation
::rate(const label celli) const
{
    const scalar sigma = sigma_[celli];

    if (sigma <= 0)
    {
        return 0;
    }

    return
        kp0_.value()
       *exp(-Ep_.value()/(constant::physicoChemical::R.value()*T_[celli]))
       *exp(-ke_/sqr(log1p(sigma)));
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::nucleationModels::borsosPrimaryNucleation
::borsosPrimaryNucleation
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    nucleationModel(dict, mesh),
    kp0_("kp0", inv(dimVolume*dimTime), dict),
    Ep_("Ep", dimEnergy/dimMoles, dict),
    ke_(dict.get<scalar>("ke")),
    nucleationSize_("nucleationSize", dimLength, dict),
    sigma_
    (
        mesh.lookupObject<volScalarField>
        (
            dict.getOrDefault<word>("supersaturationField", "sigma")
        )
    ),
    T_
    (
        mesh.lookupObject<volScalarField>
        (
            dict.getOrDefault<word>("TField", "T")
        )
    )
{
    if (nucleationSize_.value() <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "The crystals that form have to have a size." << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::nucleationModels::borsosPrimaryNucleation
::nucleationSource
(
    const label& momentOrder,
    const label celli,
    const label environment
) const
{
    return rate(celli)*pow(nucleationSize_.value(), momentOrder);
}


// ************************************************************************* //
