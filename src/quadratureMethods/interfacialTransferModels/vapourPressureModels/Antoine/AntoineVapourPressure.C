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

#include "AntoineVapourPressure.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace vapourPressureModels
{
    defineTypeNameAndDebug(Antoine, 0);

    addToRunTimeSelectionTable
    (
        vapourPressureModel,
        Antoine,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::vapourPressureModels::Antoine::Antoine
(
    const dictionary& dict
)
:
    vapourPressureModel(dict),
    A_(dict.get<scalar>("A")),
    B_(dict.get<scalar>("B")),
    C_(dict.get<scalar>("C"))
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar
Foam::interfacialTransfer::vapourPressureModels::Antoine::pSat
(
    const scalar T
) const
{
    return Foam::pow(10.0, A_ - B_/(C_ + T));
}


Foam::scalar
Foam::interfacialTransfer::vapourPressureModels::Antoine::TSat
(
    const scalar p
) const
{
    return B_/(A_ - Foam::log10(p)) - C_;
}


// ************************************************************************* //
