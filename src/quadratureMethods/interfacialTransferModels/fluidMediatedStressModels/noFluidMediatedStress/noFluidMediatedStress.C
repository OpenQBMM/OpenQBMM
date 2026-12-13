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

#include "noFluidMediatedStress.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace fluidMediatedStressModels
{
    defineTypeNameAndDebug(noFluidMediatedStress, 0);
    addToRunTimeSelectionTable
    (
        fluidMediatedStressModel,
        noFluidMediatedStress,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::fluidMediatedStressModels::noFluidMediatedStress::
noFluidMediatedStress
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    fluidMediatedStressModel(dict, pair)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::fluidMediatedStressModels::noFluidMediatedStress::
~noFluidMediatedStress()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::fluidMediatedStressModels::noFluidMediatedStress::K
(
    const orderedPair& pair
) const
{
    return volScalarField::New
    (
        typeName + ":K",
        pair.mesh(),
        dimensionedScalar(dimK, 0)
    );
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::fluidMediatedStressModels::noFluidMediatedStress::G
(
    const volScalarField& alpha
) const
{
    return tmp<volScalarField>::New
    (
        IOobject("G", alpha.time().timeName(), alpha.mesh()),
        alpha.mesh(),
        dimensionedScalar(dimless, 0)
    );
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::fluidMediatedStressModels::noFluidMediatedStress::
dGdAlpha
(
    const volScalarField& alpha
) const
{
    return tmp<volScalarField>::New
    (
        IOobject("dGdAlpha", alpha.time().timeName(), alpha.mesh()),
        alpha.mesh(),
        dimensionedScalar(dimless, 0)
    );
}


// ************************************************************************* //
