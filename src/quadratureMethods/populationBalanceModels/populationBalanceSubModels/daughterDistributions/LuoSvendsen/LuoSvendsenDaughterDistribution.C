/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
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

#include "LuoSvendsenDaughterDistribution.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace daughterDistributions
{
    defineTypeNameAndDebug(LuoSvendsenDaughterDistribution, 0);

    addToRunTimeSelectionTable
    (
        daughterDistribution,
        LuoSvendsenDaughterDistribution,
        mesh
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::daughterDistributions::
LuoSvendsenDaughterDistribution::LuoSvendsenDaughterDistribution
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    daughterDistribution(dict),
    breakup_(dict, mesh)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::daughterDistributions::
LuoSvendsenDaughterDistribution::~LuoSvendsenDaughterDistribution()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::daughterDistributions::
LuoSvendsenDaughterDistribution::preUpdate()
{
    breakup_.update();
}


Foam::scalar Foam::populationBalanceSubModels::daughterDistributions::
LuoSvendsenDaughterDistribution::mD
(
    const label& order,
    const scalar& abscissa
) const
{
    FatalErrorInFunction
        << "The daughter distribution " << typeName << " depends on the "
        << "diameter of the parent and on the continuous phase of its cell, "
        << "which cellMD takes"
        << abort(FatalError);

    return 0;
}


Foam::scalar Foam::populationBalanceSubModels::daughterDistributions::
LuoSvendsenDaughterDistribution::mDMass
(
    const label& order,
    const scalar& abscissa
) const
{
    FatalErrorInFunction
        << "The daughter distribution " << typeName << " depends on the "
        << "diameter of the parent and on the continuous phase of its cell, "
        << "which cellMDMass takes"
        << abort(FatalError);

    return 0;
}


Foam::scalar Foam::populationBalanceSubModels::daughterDistributions::
LuoSvendsenDaughterDistribution::cellMD
(
    const label& order,
    const scalar& abscissa,
    const scalar& d,
    const label celli
) const
{
    return
        Foam::pow(abscissa, order)
       *breakup_.daughterMoment(order/3.0, d, celli);
}


Foam::scalar Foam::populationBalanceSubModels::daughterDistributions::
LuoSvendsenDaughterDistribution::cellMDMass
(
    const label& order,
    const scalar& abscissa,
    const scalar& d,
    const label celli
) const
{
    return
        Foam::pow(abscissa, order)
       *breakup_.daughterMoment(order, d, celli);
}


// ************************************************************************* //
