/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2015 OpenFOAM Foundation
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

#include "dragModel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
    defineTypeNameAndDebug(dragModel, 0);
    defineRunTimeSelectionTable(dragModel, dictionary);
}
}

const Foam::dimensionSet Foam::interfacialTransfer::dragModel::dimK
(
    dimDensity/dimTime
);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::dragModel::dragModel
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    swarmCorrection_(swarmCorrection::New(dict.subDict("swarmCorrection")))
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::dragModel::~dragModel()
{}


// * * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::interfacialTransfer::dragModel>
Foam::interfacialTransfer::dragModel::New
(
    const dictionary& dict,
    const pairInfo& pair
)
{
    const word modelType(dict.get<word>("type"));

    Info<< "Selecting dragModel: " << modelType << endl;

    auto* ctorPtr = dictionaryConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            dict,
            "dragModel",
            modelType,
            *dictionaryConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return ctorPtr(dict, pair);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::dragModel::Ki(const orderedPair& pair) const
{
    const phaseState& c = pair.continuous();

    return
        0.75
       *CdRe(pair)
       *swarmCorrection_->Cs(pair)
       *c.rho()
       *c.nu()
       /sqr(pair.dispersed().d());
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::dragModel::K(const orderedPair& pair) const
{
    const phaseState& d = pair.dispersed();
    const phaseState& c = pair.continuous();

    if (c.nNodes() > 1)
    {
        // The fraction of the node shared among the nodes of the phase
        // around it, so that the phase around it is not counted once per
        // node
        return
            max(pair.alpha(), d.residualAlpha()/scalar(d.nNodes()))*Ki(pair);
    }

    return
        max
        (
            d.alpha(),
            d.residualAlpha()/scalar(max(d.nNodes(), c.nNodes()))
        )*Ki(pair);
}


// ************************************************************************* //
