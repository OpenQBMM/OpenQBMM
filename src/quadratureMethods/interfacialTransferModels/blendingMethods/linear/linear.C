/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2015 OpenFOAM Foundation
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

#include "linear.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace blendingMethods
{
    defineTypeNameAndDebug(linear, 0);
    addToRunTimeSelectionTable(blendingMethod, linear, dictionary);
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::blendingMethods::linear::linear
(
    const dictionary& dict,
    const wordList& phaseNames
)
:
    blendingMethod(dict)
{
    for (const word& phaseName : phaseNames)
    {
        const word fullName
        (
            IOobject::groupName("maxFullyDispersedAlpha", phaseName)
        );
        const word partName
        (
            IOobject::groupName("maxPartlyDispersedAlpha", phaseName)
        );

        maxFullyDispersedAlpha_.insert
        (
            phaseName,
            dimensionedScalar(fullName, dimless, dict.get<scalar>(fullName))
        );

        maxPartlyDispersedAlpha_.insert
        (
            phaseName,
            dimensionedScalar(partName, dimless, dict.get<scalar>(partName))
        );

        if
        (
            maxFullyDispersedAlpha_[phaseName]
          > maxPartlyDispersedAlpha_[phaseName]
        )
        {
            FatalIOErrorInFunction(dict)
                << "The fully dispersed volume fraction of phase "
                << phaseName << " is above the partly dispersed one." << nl
                << exit(FatalIOError);
        }
    }

    // For two phases, the weight f1 - f2 of the models where neither phase
    // is dispersed is non-negative only where maxFull_a <= 1 - maxPart_b
    // and maxPart_a <= 1 - maxFull_b. A negative weight turns the drag of
    // those models into a force that accelerates the slip
    if (phaseNames.size() == 2)
    {
        forAll(phaseNames, i)
        {
            const word& a = phaseNames[i];
            const word& b = phaseNames[1 - i];

            const scalar tolerance = 1e-12;

            if
            (
                maxFullyDispersedAlpha_[a].value()
              > 1 - maxPartlyDispersedAlpha_[b].value() + tolerance
             || maxPartlyDispersedAlpha_[a].value()
              > 1 - maxFullyDispersedAlpha_[b].value() + tolerance
            )
            {
                FatalIOErrorInFunction(dict)
                    << "The blending of " << a << " and " << b
                    << " gives a negative weight to the models where "
                    << "neither is dispersed: " << b
                    << " is taken as dispersed in " << a
                    << " while " << a << " is still dispersed in " << b
                    << ". It takes" << nl
                    << "    maxFullyDispersedAlpha." << a
                    << " <= 1 - maxPartlyDispersedAlpha." << b << nl
                    << "    maxPartlyDispersedAlpha." << a
                    << " <= 1 - maxFullyDispersedAlpha." << b << nl
                    << "and they are " << maxFullyDispersedAlpha_[a].value()
                    << ", " << maxPartlyDispersedAlpha_[b].value() << ", "
                    << maxPartlyDispersedAlpha_[a].value() << " and "
                    << maxFullyDispersedAlpha_[b].value() << "." << nl
                    << exit(FatalIOError);
            }
        }
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::blendingMethods::linear::~linear()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::blendingMethods::linear::f1
(
    const phaseState& phase1,
    const phaseState& phase2
) const
{
    const dimensionedScalar& maxFull = maxFullyDispersedAlpha_[phase1.name()];
    const dimensionedScalar& maxPart = maxPartlyDispersedAlpha_[phase1.name()];

    return
        min
        (
            max
            (
                (phase1.phaseAlpha() - maxFull)/(maxPart - maxFull + SMALL),
                scalar(0)
            ),
            scalar(1)
        );
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::blendingMethods::linear::f2
(
    const phaseState& phase1,
    const phaseState& phase2
) const
{
    const dimensionedScalar& maxFull = maxFullyDispersedAlpha_[phase2.name()];
    const dimensionedScalar& maxPart = maxPartlyDispersedAlpha_[phase2.name()];

    return
        min
        (
            max
            (
                (maxPart - phase2.phaseAlpha())/(maxPart - maxFull + SMALL),
                scalar(0)
            ),
            scalar(1)
        );
}


// ************************************************************************* //
