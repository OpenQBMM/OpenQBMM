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

#include "twoResistance.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace heatTransferModels
{
    defineTypeNameAndDebug(twoResistance, 0);
    addToRunTimeSelectionTable(heatTransferModel, twoResistance, dictionary);
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::heatTransferModels::twoResistance::twoResistance
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    heatTransferModel(dict, pair),
    outer_(heatTransferModel::New(sideDict(dict, "outer", "continuous"), pair)),
    inner_(heatTransferModel::New(sideDict(dict, "inner", "dispersed"), pair))
{
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::heatTransferModels::twoResistance::~twoResistance()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::dictionary
Foam::interfacialTransfer::heatTransferModels::twoResistance::sideDict
(
    const dictionary& dict,
    const word& name,
    const word& side
)
{
    dictionary sub(dict.subDict(name));
    sub.set("side", side);

    return sub;
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::heatTransferModels::twoResistance::H
(
    const orderedPair& pair
) const
{
    const volScalarField Houter(outer_->H(pair));
    const volScalarField Hinner(inner_->H(pair));

    // The resistances in series; zero where either side conducts nothing
    const dimensionedScalar small(Houter.dimensions(), VSMALL);

    return Houter*Hinner/max(Houter + Hinner, small);
}


// ************************************************************************* //
