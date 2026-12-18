/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 OpenQBMM contributors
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

#include "crystallizationPopulationBalanceModel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(crystallizationPopulationBalanceModel, 0);
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::crystallizationPopulationBalanceModel::
crystallizationPopulationBalanceModel
(
    const word& name,
    const dictionary& dict,
    const surfaceScalarField& phi
)
:
    populationBalanceModel(name, dict, phi)
{}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

Foam::autoPtr<Foam::crystallizationPopulationBalanceModel>
Foam::crystallizationPopulationBalanceModel::New
(
    const word& name,
    const dictionary& dict,
    const surfaceScalarField& phi
)
{
    autoPtr<populationBalanceModel> baseModel
    (
        populationBalanceModel::New(name, dict, phi)
    );

    crystallizationPopulationBalanceModel* crysPtr =
        dynamic_cast<crystallizationPopulationBalanceModel*>(baseModel.get());

    if (!crysPtr)
    {
        FatalIOErrorInFunction(dict)
            << "Selected populationBalanceModel '"
            << word(dict.lookup("populationBalanceModel"))
            << "' is not a crystallizationPopulationBalanceModel."
            << exit(FatalIOError);
    }

    baseModel.release();

    return autoPtr<crystallizationPopulationBalanceModel>(crysPtr);
}


Foam::wordList
Foam::crystallizationPopulationBalanceModel::requiredImpurityFields
(
    const word& modelName,
    const dictionary& coeffs
)
{
    if (coeffs.found("impurityFields"))
    {
        return wordList(coeffs.lookup("impurityFields"));
    }

    if
    (
        modelName == "crysImpurityPopulationBalance"
     || modelName == "crysImpurityPopulationBalanceX"
    )
    {
        return wordList(1, "Ci");
    }

    if (modelName == "crysDualImpurityPopulationBalance")
    {
        return wordList({"Ci1", "Ci2"});
    }

    return wordList();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::crystallizationPopulationBalanceModel::
~crystallizationPopulationBalanceModel()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

const Foam::volScalarField::Internal&
Foam::crystallizationPopulationBalanceModel::SIact(const label i) const
{
    FatalErrorInFunction
        << "Impurity transfer source index " << i
        << " requested on model " << type()
        << " which defines " << impurityFieldNames().size()
        << " impurity field(s)."
        << abort(FatalError);

    return SYact();
}


// ************************************************************************* //
