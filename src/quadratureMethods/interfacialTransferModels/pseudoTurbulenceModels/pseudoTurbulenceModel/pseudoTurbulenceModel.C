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

#include "pseudoTurbulenceModel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
    defineTypeNameAndDebug(pseudoTurbulenceModel, 0);
    defineRunTimeSelectionTable(pseudoTurbulenceModel, dictionary);
}
}

const Foam::dimensionSet
Foam::interfacialTransfer::pseudoTurbulenceModel::dimK
(
    sqr(dimVelocity)
);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::pseudoTurbulenceModel::pseudoTurbulenceModel
(
    const dictionary& dict,
    const pairInfo& pair
)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::pseudoTurbulenceModel::~pseudoTurbulenceModel()
{}


// * * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::interfacialTransfer::pseudoTurbulenceModel>
Foam::interfacialTransfer::pseudoTurbulenceModel::New
(
    const dictionary& dict,
    const pairInfo& pair
)
{
    const word modelType(dict.get<word>("type"));

    Info<< "Selecting pseudoTurbulenceModel: " << modelType << endl;

    if (!dictionaryConstructorTablePtr_)
    {
        FatalIOErrorInFunction(dict)
            << "No model of the pseudo-turbulence is available, and "
            << modelType << " is asked for." << nl
            << exit(FatalIOError);
    }

    auto* ctorPtr = dictionaryConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            dict,
            "pseudoTurbulenceModel",
            modelType,
            *dictionaryConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return ctorPtr(dict, pair);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volSymmTensorField>
Foam::interfacialTransfer::pseudoTurbulenceModel::axisymmetric
(
    const volScalarField& parallel,
    const volScalarField& perpendicular,
    const volVectorField& direction
)
{
    // Unit vector of the direction, zero where the direction vanishes:
    // the tensor is there the isotropic perpendicular*I, which the models
    // make zero with the slip
    const volVectorField w
    (
        direction
       /max(mag(direction), dimensionedScalar(direction.dimensions(), VSMALL))
    );

    return
        perpendicular*symmTensor::I + (parallel - perpendicular)*sqr(w);
}


// ************************************************************************* //
