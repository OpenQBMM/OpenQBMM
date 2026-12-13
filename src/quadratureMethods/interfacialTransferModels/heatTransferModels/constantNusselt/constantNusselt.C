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

#include "constantNusselt.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace heatTransferModels
{
    defineTypeNameAndDebug(constantNusselt, 0);
    addToRunTimeSelectionTable(heatTransferModel, constantNusselt, dictionary);
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::heatTransferModels::constantNusselt::constantNusselt
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    heatTransferModel(dict, pair),
    Nu_("Nu", dimless, dict)
{
    if (Nu_.value() <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "The Nusselt number has to be positive, not " << Nu_.value()
            << "." << nl << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::heatTransferModels::constantNusselt::~constantNusselt()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::heatTransferModels::constantNusselt::H
(
    const orderedPair& pair
) const
{
    return Nu_*sideState(pair).kappa()/pair.dispersed().d();
}


// ************************************************************************* //
