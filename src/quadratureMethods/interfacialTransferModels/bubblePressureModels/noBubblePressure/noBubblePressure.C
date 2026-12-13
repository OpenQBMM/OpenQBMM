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

#include "noBubblePressure.H"
#include "dragModel.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace bubblePressureModels
{
    defineTypeNameAndDebug(noBubblePressure, 0);
    addToRunTimeSelectionTable
    (
        bubblePressureModel,
        noBubblePressure,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::bubblePressureModels::noBubblePressure::
noBubblePressure
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    bubblePressureModel(dict, pair)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::bubblePressureModels::noBubblePressure::P
(
    const orderedPair& pair,
    const dragModel& drag
) const
{
    return
        volScalarField::New
        (
            "P",
            pair.mesh(),
            dimensionedScalar(dimP, Zero)
        );
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::bubblePressureModels::noBubblePressure::G
(
    const volScalarField& alpha
) const
{
    return
        volScalarField::New
        (
            "G",
            alpha.mesh(),
            dimensionedScalar(dimless, Zero)
        );
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::bubblePressureModels::noBubblePressure::dGdAlpha
(
    const volScalarField& alpha
) const
{
    return
        volScalarField::New
        (
            "dGdAlpha",
            alpha.mesh(),
            dimensionedScalar(dimless, Zero)
        );
}


// ************************************************************************* //
