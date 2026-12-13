/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2018 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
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

#include "noBlending.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace blendingMethods
{
    defineTypeNameAndDebug(noBlending, 0);
    addToRunTimeSelectionTable(blendingMethod, noBlending, dictionary);
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::blendingMethods::noBlending::noBlending
(
    const dictionary& dict,
    const wordList& phaseNames
)
:
    blendingMethod(dict),
    continuousPhase_(dict.get<word>("continuousPhase"))
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::blendingMethods::noBlending::~noBlending()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::blendingMethods::noBlending::f1
(
    const phaseState& phase1,
    const phaseState& phase2
) const
{
    return volScalarField::New
    (
        "f",
        phase1.mesh(),
        dimensionedScalar(dimless, phase2.name() != continuousPhase_)
    );
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::blendingMethods::noBlending::f2
(
    const phaseState& phase1,
    const phaseState& phase2
) const
{
    return volScalarField::New
    (
        "f",
        phase1.mesh(),
        dimensionedScalar(dimless, phase1.name() == continuousPhase_)
    );
}


// ************************************************************************* //
