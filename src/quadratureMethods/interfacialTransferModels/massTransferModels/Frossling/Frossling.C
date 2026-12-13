/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2018 OpenFOAM Foundation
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

#include "Frossling.H"
#include "addToRunTimeSelectionTable.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace massTransferModels
{
    defineTypeNameAndDebug(Frossling, 0);
    addToRunTimeSelectionTable(massTransferModel, Frossling, dictionary);
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::massTransferModels::Frossling::Frossling
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    massTransferModel(dict, pair)
{
    if (side() != interfaceSide::continuous)
    {
        FatalIOErrorInFunction(dict)
            << "The correlation of Frossling is that of the phase around a sphere, "
            << "the continuous side of the interface." << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::massTransferModels::Frossling::~Frossling()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::massTransferModels::Frossling::kL
(
    const orderedPair& pair
) const
{
    const phaseState& d = pair.dispersed();
    const phaseState& c = pair.continuous();

    const volScalarField Re(mag(d.U() - c.U())*d.d()/c.nu());
    const volScalarField Sc(c.nu()/c.D());

    const volScalarField Sh(2 + 0.552*sqrt(Re)*cbrt(Sc));

    return Sh*c.D()/d.d();
}


// ************************************************************************* //
