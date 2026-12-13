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

#include "bubbleNucleationModel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
    defineTypeNameAndDebug(bubbleNucleationModel, 0);
    defineRunTimeSelectionTable(bubbleNucleationModel, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::bubbleNucleationModel::bubbleNucleationModel
(
    const dictionary& dict
)
:
    species_(dict.get<word>("species")),
    critical_(false),
    d_(0),
    sigma_(0)
{
    const word diameter(dict.get<word>("diameter"));

    if (diameter == "critical")
    {
        critical_ = true;
        sigma_ = dict.get<scalar>("sigma");
    }
    else if (diameter == "fixed")
    {
        d_ = dict.get<scalar>("d");

        if (d_ <= 0)
        {
            FatalIOErrorInFunction(dict)
                << "The diameter of the nuclei has to be positive, not "
                << d_ << "." << exit(FatalIOError);
        }
    }
    else
    {
        FatalIOErrorInFunction(dict)
            << "The diameter of the nuclei is fixed or critical, not "
            << diameter << "." << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::bubbleNucleationModel::~bubbleNucleationModel()
{}


// * * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::interfacialTransfer::bubbleNucleationModel>
Foam::interfacialTransfer::bubbleNucleationModel::New
(
    const dictionary& dict
)
{
    const word modelType(dict.get<word>("type"));

    Info<< "Selecting bubbleNucleationModel: " << modelType << endl;

    auto* ctorPtr = dictionaryConstructorTable(modelType);

    if (!ctorPtr)
    {
        FatalIOErrorInLookup
        (
            dict,
            "bubbleNucleationModel",
            modelType,
            *dictionaryConstructorTablePtr_
        ) << exit(FatalIOError);
    }

    return ctorPtr(dict);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::interfacialTransfer::bubbleNucleationModel::diameter
(
    const scalar S,
    const scalar p,
    const scalar dMin,
    const scalar dMax,
    bool& clamped
) const
{
    clamped = false;

    if (!critical_)
    {
        return d_;
    }

    // Excess of the pressure of the gas in equilibrium with the liquid over
    // the pressure of the liquid; at or below saturation the critical
    // diameter is infinite, and the nuclei take dMax
    const scalar deltaP = (S - 1)*p;

    if (deltaP <= 4*sigma_/dMax)
    {
        clamped = true;
        return dMax;
    }

    const scalar d = 4*sigma_/deltaP;

    if (d < dMin)
    {
        clamped = true;
        return dMin;
    }

    return d;
}


// ************************************************************************* //
