/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2018 OpenFOAM Foundation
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

#include "massTransferModel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
    defineTypeNameAndDebug(massTransferModel, 0);
    defineRunTimeSelectionTable(massTransferModel, dictionary);
}
}

const Foam::dimensionSet Foam::interfacialTransfer::massTransferModel::dimK
(
    inv(dimTime)
);


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

namespace
{
    Foam::interfacialTransfer::massTransferModel::interfaceSide readSide
    (
        const Foam::dictionary& dict
    )
    {
        typedef Foam::interfacialTransfer::massTransferModel::interfaceSide
            sideType;

        const Foam::word side
        (
            dict.getOrDefault<Foam::word>("side", "continuous")
        );

        if (side == "continuous")
        {
            return sideType::continuous;
        }

        if (side != "dispersed")
        {
            FatalIOErrorInFunction(dict)
                << "The side of the interface of a model of mass transfer is "
                << "continuous or dispersed, not " << side << "."
                << Foam::nl << Foam::exit(Foam::FatalIOError);
        }

        return sideType::dispersed;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::massTransferModel::massTransferModel
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    side_(readSide(dict))
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::massTransferModel::~massTransferModel()
{}


// * * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::interfacialTransfer::massTransferModel>
Foam::interfacialTransfer::massTransferModel::New
(
    const dictionary& dict,
    const pairInfo& pair
)
{
    const word modelType(dict.get<word>("type"));

    Info<< "Selecting massTransferModel: " << modelType << endl;

    auto* ctorPtr = dictionaryConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            dict,
            "massTransferModel",
            modelType,
            *dictionaryConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return ctorPtr(dict, pair);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

const Foam::interfacialTransfer::phaseState&
Foam::interfacialTransfer::massTransferModel::sideState
(
    const orderedPair& pair
) const
{
    return
        side_ == interfaceSide::continuous
      ? pair.continuous()
      : pair.dispersed();
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::massTransferModel::Ki(const orderedPair& pair) const
{
    return 6.0*kL(pair)/pair.dispersed().d();
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::massTransferModel::K(const orderedPair& pair) const
{
    // The fraction of the node shared among the nodes of the phase around
    // it, so that the phase around it is not counted once per node
    return pair.alpha()*Ki(pair);
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::massTransferModel::K
(
    const orderedPair& pair,
    const volScalarField& k,
    const volScalarField& E
) const
{
    return E*K(pair);
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::massTransferModel::K
(
    const orderedPair& pair,
    const volScalarField& k,
    const enhancementModel& enhancement,
    const volScalarField& vReaction
) const
{
    const volScalarField kLm(kL(pair));

    if (vReaction.dimensions() != kLm.dimensions())
    {
        FatalErrorInFunction
            << "The velocity of the reaction has the dimensions "
            << vReaction.dimensions() << ", not those of k_L, "
            << kLm.dimensions() << "." << nl
            << abort(FatalError);
    }

    volScalarField E
    (
        volScalarField::New("E", pair.mesh(), dimensionedScalar(dimless, 1))
    );

    // Zero at k_L = 0, as enhancementModel::Hatta
    forAll(E, celli)
    {
        const scalar Ha =
            kLm[celli] > VSMALL ? vReaction[celli]/kLm[celli] : 0;

        E[celli] = enhancement.E(Ha);
    }

    return K(pair, k, E);
}


// ************************************************************************* //
