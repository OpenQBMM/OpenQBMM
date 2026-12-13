/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014 OpenFOAM Foundation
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

#include "hyperbolic.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace blendingMethods
{
    defineTypeNameAndDebug(hyperbolic, 0);
    addToRunTimeSelectionTable(blendingMethod, hyperbolic, dictionary);
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::blendingMethods::hyperbolic::hyperbolic
(
    const dictionary& dict,
    const wordList& phaseNames
)
:
    blendingMethod(dict),
    transitionAlphaScale_
    (
        "transitionAlphaScale",
        dimless,
        dict.get<scalar>("transitionAlphaScale")
    )
{
    if (transitionAlphaScale_.value() <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "transitionAlphaScale = " << transitionAlphaScale_.value()
            << " is not positive" << nl << exit(FatalIOError);
    }

    for (const word& phaseName : phaseNames)
    {
        const word name
        (
            IOobject::groupName("maxDispersedAlpha", phaseName)
        );

        maxDispersedAlpha_.insert
        (
            phaseName,
            dimensionedScalar(name, dimless, dict.get<scalar>(name))
        );
    }

    // For two phases, the weight of the models where neither phase is
    // dispersed, f1 - f2 = (tanh((4/s)(alpha_1 - m_1))
    // - tanh((4/s)(m_2 - alpha_2)))/2 with alpha_2 = 1 - alpha_1, is
    // non-negative where m_1 + m_2 <= 1. A negative weight turns the drag
    // of those models into a force that accelerates the slip
    if (phaseNames.size() == 2)
    {
        const scalar sum =
            maxDispersedAlpha_[phaseNames[0]].value()
          + maxDispersedAlpha_[phaseNames[1]].value();

        if (sum > 1 + 1e-12)
        {
            FatalIOErrorInFunction(dict)
                << "The blending of " << phaseNames[0] << " and "
                << phaseNames[1] << " gives a negative weight to the models "
                << "where neither is dispersed: it takes" << nl
                << "    maxDispersedAlpha." << phaseNames[0]
                << " + maxDispersedAlpha." << phaseNames[1] << " <= 1" << nl
                << "and they sum to " << sum << "." << nl
                << exit(FatalIOError);
        }
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::blendingMethods::hyperbolic::f1
(
    const phaseState& phase1,
    const phaseState& phase2
) const
{
    return
        (
            1
          + tanh
            (
                (4/transitionAlphaScale_)
               *(phase1.phaseAlpha() - maxDispersedAlpha_[phase1.name()])
            )
        )/2;
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::blendingMethods::hyperbolic::f2
(
    const phaseState& phase1,
    const phaseState& phase2
) const
{
    return
        (
            1
          + tanh
            (
                (4/transitionAlphaScale_)
               *(maxDispersedAlpha_[phase2.name()] - phase2.phaseAlpha())
            )
        )/2;
}


// ************************************************************************* //
