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

#include "coolCrysBCFGrowth.H"
#include "addToRunTimeSelectionTable.H"
#include <cmath>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace growthModels
{
    defineTypeNameAndDebug(coolCrysBCFGrowth, 0);

    addToRunTimeSelectionTable
    (
        growthModel,
        coolCrysBCFGrowth,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::growthModels::coolCrysBCFGrowth
::coolCrysBCFGrowth
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    growthModel(dict, mesh, dimensionedScalar("Cg", dimVelocity, 1.0)),
    A_(dimensionedScalar("A", dimLength/dimTime, dict).value()),
    B_(readScalar(dict.lookup("B"))),
    sigma_
    (
        mesh.lookupObject<volScalarField>
        (
            dict.lookupOrDefault<word>("supersaturationField", "sigma")
        )
    ),
    activeCelli_(0)
{
    if (!std::isfinite(A_) || A_ < 0 || !std::isfinite(B_) || B_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "A and B must be finite and non-negative, but are " << A_
            << " and " << B_ << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::growthModels::coolCrysBCFGrowth::growthLaw
(
    const scalar sigma
) const
{
    return A_*sqr(sigma)*Foam::tanh(B_/sigma);
}


Foam::scalar
Foam::populationBalanceSubModels::growthModels::coolCrysBCFGrowth::Kg
(
    const scalar&,
    const label
) const
{
    const scalar sigma = sigma_[activeCelli_];

    if (!(sigma > SMALL))
    {
        return 0.0;
    }

    return growthLaw(sigma);
}


Foam::scalar
Foam::populationBalanceSubModels::growthModels::coolCrysBCFGrowth
::phaseSpaceConvection
(
    const labelList& momentOrder,
    const label celli,
    const scalarQuadratureApproximation& quadrature
)
{
    activeCelli_ = celli;
    return growthModel::phaseSpaceConvection(momentOrder, celli, quadrature);
}


Foam::scalar
Foam::populationBalanceSubModels::growthModels::coolCrysBCFGrowth
::phaseSpaceConvection
(
    const labelList& momentOrder,
    const label celli,
    const velocityQuadratureApproximation& quadrature
)
{
    activeCelli_ = celli;
    return growthModel::phaseSpaceConvection(momentOrder, celli, quadrature);
}


// ************************************************************************* //
