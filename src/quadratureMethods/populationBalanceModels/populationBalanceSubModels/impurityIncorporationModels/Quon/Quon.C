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

#include "Quon.H"
#include "addToRunTimeSelectionTable.H"
#include <cmath>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{
    defineTypeNameAndDebug(Quon, 0);

    addToRunTimeSelectionTable
    (
        impurityIncorporationModel,
        Quon,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::impurityIncorporationModels::Quon::Quon
(
    const dictionary& dict,
    const fvMesh& mesh,
    const soluteExchange& solute,
    const volScalarField& impurity
)
:
    partitionControlled(dict, mesh, solute, impurity),
    a_(readScalar(dict.lookup("a"))),
    b_(readScalar(dict.lookup("b")))
{
    if (!std::isfinite(a_) || !std::isfinite(b_))
    {
        FatalIOErrorInFunction(dict)
            << "a and b must be finite, but are " << a_ << " and " << b_
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
Quon::partitionCoefficient
(
    const label celli,
    const scalar
) const
{
    const scalar ci = impurityConcentration(celli);

    return a_*ci/max(ci + soluteConcentration(celli), scalar(SMALL)) + b_;
}


// ************************************************************************* //
