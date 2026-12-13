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

#include "classicalNucleation.H"
#include "addToRunTimeSelectionTable.H"
#include "fundamentalConstants.H"
#include "unitConversion.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace bubbleNucleationModels
{
    defineTypeNameAndDebug(classical, 0);

    addToRunTimeSelectionTable
    (
        bubbleNucleationModel,
        classical,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::bubbleNucleationModels::classical::classical
(
    const dictionary& dict
)
:
    bubbleNucleationModel(dict),
    phi_(1),
    f0_(dict.getOrDefault<scalar>("f0", -1))
{
    sigma_ = dict.get<scalar>("sigma");

    if (sigma_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "The surface tension has to be positive, not " << sigma_
            << "." << exit(FatalIOError);
    }

    if (dict.found("contactAngle") && dict.found("phi"))
    {
        FatalIOErrorInFunction(dict)
            << "The barrier is lowered by a contact angle or by a factor phi, "
            << "not both." << exit(FatalIOError);
    }

    if (dict.found("contactAngle"))
    {
        const scalar theta = dict.get<scalar>("contactAngle");

        if (theta < 0 || theta >= 180)
        {
            FatalIOErrorInFunction(dict)
                << "The contact angle is in [0, 180) degrees, not " << theta
                << ": at 180 the gas wets the surface and there is no "
                << "barrier." << exit(FatalIOError);
        }

        phi_ = phi(theta);
    }
    else if (dict.found("phi"))
    {
        phi_ = dict.get<scalar>("phi");

        if (phi_ <= 0 || phi_ > 1)
        {
            FatalIOErrorInFunction(dict)
                << "The factor of the barrier is in (0, 1], not " << phi_
                << "." << exit(FatalIOError);
        }
    }

    if (dict.found("f0") && f0_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "The frequency factor has to be positive, not " << f0_ << "."
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::interfacialTransfer::bubbleNucleationModels::classical::phi
(
    const scalar theta
)
{
    const scalar c = Foam::cos(degToRad(theta));

    return (2 - c)*sqr(1 + c)/4;
}


Foam::scalar Foam::interfacialTransfer::bubbleNucleationModels::classical::f0
(
    const scalar W
) const
{
    if (f0_ > 0)
    {
        return f0_;
    }

    // Mass of a molecule [kg], W [kg/kmol] over the molecules in a kmol
    const scalar m = W/(1e3*constant::physicoChemical::NA.value());

    return Foam::sqrt(2*sigma_/(constant::mathematical::pi*m));
}


Foam::scalar Foam::interfacialTransfer::bubbleNucleationModels::classical::J
(
    const scalar S,
    const scalar p,
    const scalar T,
    const scalar c,
    const scalar W
) const
{
    const scalar deltaP = (S - 1)*p;

    if (deltaP <= 0 || c <= 0)
    {
        return 0;
    }

    const scalar m = W/(1e3*constant::physicoChemical::NA.value());
    const scalar NL = c/m;

    const scalar barrier =
        16*constant::mathematical::pi*pow3(sigma_)*phi_
       /(3*sqr(deltaP)*constant::physicoChemical::k.value()*T);

    return NL*f0(W)*Foam::exp(-barrier);
}


// ************************************************************************* //
