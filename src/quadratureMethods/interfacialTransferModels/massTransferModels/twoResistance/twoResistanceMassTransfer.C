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

#include "twoResistanceMassTransfer.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace massTransferModels
{
    defineTypeNameAndDebug(twoResistance, 0);
    addToRunTimeSelectionTable(massTransferModel, twoResistance, dictionary);
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::massTransferModels::twoResistance::twoResistance
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    massTransferModel(dict, pair),
    outer_(massTransferModel::New(sideDict(dict, "outer", "continuous"), pair)),
    inner_(massTransferModel::New(sideDict(dict, "inner", "dispersed"), pair))
{
    if (outer_->gasSide() || inner_->gasSide())
    {
        FatalIOErrorInFunction(dict)
            << "The sides of a model of two resistances are models of one "
            << "side each." << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::dictionary
Foam::interfacialTransfer::massTransferModels::twoResistance::sideDict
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


const Foam::interfacialTransfer::massTransferModel&
Foam::interfacialTransfer::massTransferModels::twoResistance::liquid() const
{
    return side() == interfaceSide::continuous ? outer_() : inner_();
}


const Foam::interfacialTransfer::massTransferModel&
Foam::interfacialTransfer::massTransferModels::twoResistance::gas() const
{
    return side() == interfaceSide::continuous ? inner_() : outer_();
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::massTransferModels::twoResistance::kL
(
    const orderedPair& pair
) const
{
    return liquid().kL(pair);
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::massTransferModels::twoResistance::K
(
    const orderedPair& pair,
    const volScalarField& k,
    const volScalarField& E
) const
{
    // The two coefficients on the same area, that of the node
    const volScalarField KL(E*liquid().K(pair));
    const volScalarField KG(gas().K(pair));

    // The resistances in series; zero where either side carries nothing
    const dimensionedScalar small(KL.dimensions(), VSMALL);

    return KL*KG/max(KG + k*KL, small);
}


// ************************************************************************* //
