/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2018 OpenFOAM Foundation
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

#include "heatTransferModel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
    defineTypeNameAndDebug(heatTransferModel, 0);
    defineRunTimeSelectionTable(heatTransferModel, dictionary);
}
}

const Foam::dimensionSet Foam::interfacialTransfer::heatTransferModel::dimK
(
    dimPower/dimVolume/dimTemperature
);

const Foam::dimensionSet Foam::interfacialTransfer::heatTransferModel::dimH
(
    dimPower/dimArea/dimTemperature
);


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

namespace
{
    Foam::interfacialTransfer::heatTransferModel::interfaceSide readSide
    (
        const Foam::dictionary& dict
    )
    {
        typedef Foam::interfacialTransfer::heatTransferModel::interfaceSide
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
                << "The side of the interface of a model of heat transfer is "
                << "continuous or dispersed, not " << side << "."
                << Foam::nl << Foam::exit(Foam::FatalIOError);
        }

        return sideType::dispersed;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::heatTransferModel::heatTransferModel
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    side_(readSide(dict))
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::heatTransferModel::~heatTransferModel()
{}


// * * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::interfacialTransfer::heatTransferModel>
Foam::interfacialTransfer::heatTransferModel::New
(
    const dictionary& dict,
    const pairInfo& pair
)
{
    const word modelType(dict.get<word>("type"));

    Info<< "Selecting heatTransferModel: " << modelType << endl;

    auto* ctorPtr = dictionaryConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            dict,
            "heatTransferModel",
            modelType,
            *dictionaryConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return ctorPtr(dict, pair);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

const Foam::interfacialTransfer::phaseState&
Foam::interfacialTransfer::heatTransferModel::sideState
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
Foam::interfacialTransfer::heatTransferModel::Ki(const orderedPair& pair) const
{
    return 6.0*H(pair)/pair.dispersed().d();
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::heatTransferModel::K(const orderedPair& pair) const
{
    // The fraction of the node shared among the nodes of the phase around
    // it, so that the phase around it is not counted once per node
    return pair.alpha()*Ki(pair);
}


// ************************************************************************* //
