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

#include "supersaturation.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace bubbleNucleationModels
{
    defineTypeNameAndDebug(supersaturation, 0);

    addToRunTimeSelectionTable
    (
        bubbleNucleationModel,
        supersaturation,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::bubbleNucleationModels::supersaturation::supersaturation
(
    const dictionary& dict
)
:
    bubbleNucleationModel(dict),
    C_(dict.get<scalar>("C")),
    Sc_(dict.get<scalar>("Sc")),
    n_(dict.get<scalar>("n"))
{
    if (Sc_ < 1)
    {
        FatalIOErrorInFunction(dict)
            << "The threshold supersaturation has to be at least one, not "
            << Sc_ << ": a liquid below saturation dissolves gas."
            << exit(FatalIOError);
    }

    if (C_ < 0 || n_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "The coefficient and the exponent of the rate cannot be "
            << "negative." << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar
Foam::interfacialTransfer::bubbleNucleationModels::supersaturation::J
(
    const scalar S,
    const scalar,
    const scalar,
    const scalar,
    const scalar
) const
{
    if (S <= Sc_)
    {
        return 0;
    }

    return C_*pow(S - Sc_, n_);
}


// ************************************************************************* //
