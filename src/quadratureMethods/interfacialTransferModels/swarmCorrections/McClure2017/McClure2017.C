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

#include "McClure2017.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace swarmCorrections
{
    defineTypeNameAndDebug(McClure2017, 0);
    addToRunTimeSelectionTable(swarmCorrection, McClure2017, dictionary);
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::swarmCorrections::McClure2017::McClure2017
(
    const dictionary& dict
)
:
    swarmCorrection(dict),
    b_(dict.get<scalar>("b")),
    n_(dict.getOrDefault<scalar>("n", 50))
{
    if (b_ <= 0 || b_ > 1)
    {
        FatalIOErrorInFunction(dict)
            << "b = " << b_ << " is not in (0, 1]" << nl
            << exit(FatalIOError);
    }

    if (n_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "n = " << n_ << " is not positive" << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::swarmCorrections::McClure2017::Cs
(
    const orderedPair& pair
) const
{
    // The holdup of the swarm, bounded to [0, 1]
    const volScalarField alpha
    (
        min(max(pair.dispersed().phaseAlpha(), scalar(0)), scalar(1))
    );

    return min(pow(1 - alpha, n_) + b_, scalar(1));
}


// ************************************************************************* //
