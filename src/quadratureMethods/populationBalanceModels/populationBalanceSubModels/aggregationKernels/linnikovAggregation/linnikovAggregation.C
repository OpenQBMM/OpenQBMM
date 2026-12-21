/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2024 Junjie Li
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

#include "linnikovAggregation.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{
    defineTypeNameAndDebug(linnikovAggregation, 0);

    addToRunTimeSelectionTable
    (
        aggregationKernel,
        linnikovAggregation,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
linnikovAggregation::linnikovAggregation
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    aggregationKernel(dict, mesh),
    firstOrder_(dict.found("K1D3")),
    D1_(dict.get<scalar>("D1")),
    D2_(dict.get<scalar>("D2")),
    K1_(firstOrder_ ? "K1D3" : "K1", dimVolume/dimTime, dict),
    D3_(firstOrder_ ? 1 : dict.get<scalar>("D3")),
    sigma_
    (
        mesh.lookupObject<volScalarField>
        (
            dict.getOrDefault<word>("supersaturationField", "sigma")
        )
    )
{
    if (D1_ < 0 || D2_ < 0 || K1_.value() < 0 || D3_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "The parameters of the kernel cannot be negative." << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::populationBalanceSubModels::aggregationKernels::
linnikovAggregation::Ka
(
    const scalar& d1,
    const scalar& d2,
    const vector& Ur,
    const label celli,
    const label environment
) const
{
    const scalar sigma = sigma_[celli];

    if (sigma <= 0)
    {
        return 0;
    }

    const scalar bridges = D3_*exp(-D1_/(log1p(sigma) + D2_));

    return Ca_.value()*K1_.value()*(firstOrder_ ? bridges : -expm1(-bridges));
}


// ************************************************************************* //
