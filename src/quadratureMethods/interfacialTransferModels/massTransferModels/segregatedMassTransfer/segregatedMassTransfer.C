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

#include "segregatedMassTransfer.H"
#include "addToRunTimeSelectionTable.H"
#include "fvcGrad.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace massTransferModels
{
    defineTypeNameAndDebug(segregated, 0);
    addToRunTimeSelectionTable(massTransferModel, segregated, dictionary);
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::massTransferModels::segregated::segregated
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    massTransferModel(dict, pair),
    coeff_("kL", dimVelocity, dict)
{
    if (coeff_.value() < 0)
    {
        FatalIOErrorInFunction(dict)
            << "The coefficient kL of the interface cannot be "
            << "negative, not " << coeff_.value() << "." << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::massTransferModels::segregated::~segregated()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::massTransferModels::segregated::kL
(
    const orderedPair& pair
) const
{
    return volScalarField::New("kL", pair.mesh(), coeff_);
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::massTransferModels::segregated::K
(
    const orderedPair& pair
) const
{
    const phaseState& d = pair.dispersed();
    const phaseState& c = pair.continuous();

    // Interfacial area per unit volume, |grad(alpha_c)|, shared among the
    // nodes of the dispersed side by their share of their phase
    return
        d.alpha()/max(d.phaseAlpha(), d.residualAlpha())
       *kL(pair)*mag(fvc::grad(c.phaseAlpha()));
}


// ************************************************************************* //
