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

#include "McClure2021SlipPlateau.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace swarmCorrections
{
    defineTypeNameAndDebug(McClure2021SlipPlateau, 0);
    addToRunTimeSelectionTable
    (
        swarmCorrection,
        McClure2021SlipPlateau,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::swarmCorrections::McClure2021SlipPlateau::
McClure2021SlipPlateau
(
    const dictionary& dict
)
:
    swarmCorrection(dict),
    kSurfactant_(dict.getOrDefault<scalar>("kSurfactant", 1)),
    beta_(dict.getOrDefault<scalar>("beta", 2.4)),
    n_(dict.getOrDefault<scalar>("n", 25))
{
    if (kSurfactant_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "kSurfactant = " << kSurfactant_ << " is not positive" << nl
            << exit(FatalIOError);
    }

    if (beta_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "beta = " << beta_ << " is not positive" << nl
            << exit(FatalIOError);
    }

    if (n_ < 2)
    {
        FatalIOErrorInFunction(dict)
            << "n = " << n_ << " is below 2" << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::swarmCorrections::McClure2021SlipPlateau::Cs
(
    const orderedPair& pair
) const
{
    // The holdup of the swarm, in [0, 1]
    const volScalarField alpha
    (
        min(max(pair.dispersed().phaseAlpha(), scalar(0)), scalar(1))
    );

    // The factor of Simonnet et al., (1 - alpha)[(1 - alpha)^25
    // + (4.8 alpha/(1 - alpha))^25]^(-2/25), in the form that is finite
    // where the liquid vanishes
    const volScalarField fPrime
    (
        pow3(1 - alpha)
       *pow
        (
            max(pow(1 - alpha, 50) + pow(4.8*alpha, 25), VSMALL),
            -2.0/25.0
        )
    );

    // The factor of Ertekin et al.
    const volScalarField f(pos0(fPrime - 1) + neg(fPrime - 1)*0.8*fPrime);

    // The two regimes joined: the factor of Ertekin et al., and the factor
    // of a slip of beta times the terminal velocity of a bubble
    return
        kSurfactant_
       *pow
        (
            pow(f, 0.5*n_) + pow((1 - alpha)/sqr(beta_), 0.5*n_),
            2.0/n_
        );
}


// ************************************************************************* //
