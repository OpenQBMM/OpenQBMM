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

#include "McClure2021.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace swarmCorrections
{
    defineTypeNameAndDebug(McClure2021, 0);
    addToRunTimeSelectionTable(swarmCorrection, McClure2021, dictionary);
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::swarmCorrections::McClure2021::McClure2021
(
    const dictionary& dict
)
:
    swarmCorrection(dict),
    kSurfactant_(dict.getOrDefault<scalar>("kSurfactant", 1)),
    alphaMax_(dict.getOrDefault<scalar>("alphaMax", 0.99))
{
    if (kSurfactant_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "kSurfactant = " << kSurfactant_ << " is not positive" << nl
            << exit(FatalIOError);
    }

    if (alphaMax_ <= 0 || alphaMax_ >= 1)
    {
        FatalIOErrorInFunction(dict)
            << "alphaMax = " << alphaMax_ << " is not in (0, 1)" << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::swarmCorrections::McClure2021::Cs
(
    const orderedPair& pair
) const
{
    // The holdup of the swarm, bounded to [0, alphaMax]
    const volScalarField alpha
    (
        min(max(pair.dispersed().phaseAlpha(), scalar(0)), alphaMax_)
    );

    // The factor of Simonnet et al.
    const volScalarField fPrime
    (
        (1 - alpha)
       *pow
        (
            pow(1 - alpha, 25) + pow(4.8*alpha/(1 - alpha), 25),
            -2.0/25.0
        )
    );

    return kSurfactant_*(pos0(fPrime - 1) + neg(fPrime - 1)*0.8*fPrime);
}


// ************************************************************************* //
