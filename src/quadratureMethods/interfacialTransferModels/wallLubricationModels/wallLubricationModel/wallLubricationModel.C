/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2018 OpenFOAM Foundation
    Copyright (C) 2019-2021 OpenCFD Ltd.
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

#include "wallLubricationModel.H"
#include "wallDist.H"
#include "wallFvPatch.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
    defineTypeNameAndDebug(wallLubricationModel, 0);
    defineRunTimeSelectionTable(wallLubricationModel, dictionary);
}
}

const Foam::dimensionSet Foam::interfacialTransfer::wallLubricationModel::dimK
(
    dimDensity*dimAcceleration
);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::wallLubricationModel::wallLubricationModel
(
    const dictionary& dict,
    const pairInfo& pair
)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::wallLubricationModel::~wallLubricationModel()
{}


// * * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::interfacialTransfer::wallLubricationModel>
Foam::interfacialTransfer::wallLubricationModel::New
(
    const dictionary& dict,
    const pairInfo& pair
)
{
    const word modelType(dict.get<word>("type"));

    Info<< "Selecting wallLubricationModel: " << modelType << endl;

    auto* ctorPtr = dictionaryConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            dict,
            "wallLubricationModel",
            modelType,
            *dictionaryConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return ctorPtr(dict, pair);
}


// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

const Foam::volScalarField&
Foam::interfacialTransfer::wallLubricationModel::yWall(const fvMesh& mesh) const
{
    return wallDist::New(mesh).y();
}


const Foam::volVectorField&
Foam::interfacialTransfer::wallLubricationModel::nWall(const fvMesh& mesh) const
{
    return wallDist::New(mesh).n();
}


Foam::tmp<Foam::volVectorField>
Foam::interfacialTransfer::wallLubricationModel::zeroGradWalls
(
    tmp<volVectorField> tFi
) const
{
    volVectorField& Fi = tFi.ref();
    volVectorField::Boundary& FiBf = Fi.boundaryFieldRef();

    forAll(Fi.mesh().boundary(), patchi)
    {
        if (isA<wallFvPatch>(Fi.mesh().boundary()[patchi]))
        {
            FiBf[patchi] = FiBf[patchi].patchInternalField();
        }
    }

    return tFi;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volVectorField>
Foam::interfacialTransfer::wallLubricationModel::K
(
    const orderedPair& pair
) const
{
    return -pair.alpha()*Fi(pair);
}


// ************************************************************************* //
