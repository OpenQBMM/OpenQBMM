/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2016-2018 OpenFOAM Foundation
    Copyright (C) 2020-2021 OpenCFD Ltd.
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

#include "LemmertChawla.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace nucleationSiteDensityModels
{
    defineTypeNameAndDebug(LemmertChawla, 0);
    addToRunTimeSelectionTable
    (
        nucleationSiteDensityModel,
        LemmertChawla,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::nucleationSiteDensityModels::LemmertChawla::
LemmertChawla
(
    const dictionary& dict
)
:
    nucleationSiteDensityModel(dict),
    Cn_(dict.getOrDefault<scalar>("Cn", 1)),
    NRef_(dict.getOrDefault<scalar>("NRef", 9.922e5)),
    deltaTRef_(dict.getOrDefault<scalar>("deltaTRef", 10)),
    exponent_(dict.getOrDefault<scalar>("exponent", 1.805))
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar
Foam::interfacialTransfer::nucleationSiteDensityModels::LemmertChawla::N
(
    const scalar Tw,
    const scalar Tsat,
    const scalar,
    const scalar,
    const scalar,
    const scalar
) const
{
    return
        Cn_*NRef_
       *Foam::pow(Foam::max(Tw - Tsat, scalar(0))/deltaTRef_, exponent_);
}


// ************************************************************************* //
