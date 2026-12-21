/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Junjie Li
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

#include "impurityIncorporationModel.H"
#include <cmath>

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
    defineTypeNameAndDebug(impurityIncorporationModel, 0);
    defineRunTimeSelectionTable(impurityIncorporationModel, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::impurityIncorporationModel
::impurityIncorporationModel
(
    const dictionary& dict,
    const fvMesh& mesh,
    const scalar rhoHost,
    const scalar volumeShapeFactor
)
:
    dict_(dict),
    mesh_(mesh),
    rhoHost_(rhoHost),
    volumeShapeFactor_(volumeShapeFactor),
    solute_
    (
        mesh.lookupObject<volScalarField>
        (
            dict.lookupOrDefault<word>("soluteField", "C")
        )
    ),
    impurity_
    (
        mesh.lookupObject<volScalarField>
        (
            dict.lookupOrDefault<word>("impurityField", "Ci")
        )
    ),
    T_
    (
        mesh.lookupObject<volScalarField>
        (
            dict.lookupOrDefault<word>("temperatureField", "T")
        )
    ),
    sigma_
    (
        mesh.lookupObject<volScalarField>
        (
            dict.lookupOrDefault<word>("supersaturationField", "sigma")
        )
    ),
    epsOcc_(0.0),
    coverage_
    (
        IOobject
        (
            IOobject::groupName("impurityCoverage", dict.dictName()),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        fvPatchFieldBase::zeroGradientType()
    ),
    growthFactor_
    (
        IOobject
        (
            IOobject::groupName("impurityGrowthFactor", dict.dictName()),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("one", dimless, 1.0),
        fvPatchFieldBase::zeroGradientType()
    )
{
    if (solute_.dimensions() != dimDensity)
    {
        FatalErrorInFunction
            << "Solute field '" << solute_.name() << "' has dimensions "
            << solute_.dimensions() << ", expected " << dimDensity
            << exit(FatalError);
    }

    if (impurity_.dimensions() != dimDensity)
    {
        FatalErrorInFunction
            << "Impurity field '" << impurity_.name() << "' has dimensions "
            << impurity_.dimensions() << ", expected " << dimDensity
            << exit(FatalError);
    }

    if (!(rhoHost_ > 0) || !(volumeShapeFactor_ > 0))
    {
        FatalErrorInFunction
            << "The host density and volume shape factor must be positive. "
            << "Received " << rhoHost_ << " and " << volumeShapeFactor_
            << exit(FatalError);
    }

    if (dict.found("inclusion"))
    {
        epsOcc_ = readNonNegative(dict.subDict("inclusion"), "epsOcc");
    }
}


// * * * * * * * * * * * * * * * * Selectors * * * * * * * * * * * * * * * * //

Foam::autoPtr
<Foam::populationBalanceSubModels::impurityIncorporationModel>
Foam::populationBalanceSubModels::impurityIncorporationModel::New
(
    const dictionary& dict,
    const fvMesh& mesh,
    const scalar rhoHost,
    const scalar volumeShapeFactor
)
{
    const word modelType(dict.lookup("impurityIncorporationModel"));

    Info<< "Selecting impurityIncorporationModel " << modelType << endl;

    auto cstrIter = dictionaryConstructorTablePtr_->find(modelType);

    if (cstrIter == dictionaryConstructorTablePtr_->end())
    {
        FatalIOErrorInLookup
        (
            dict,
            "impurityIncorporationModel",
            modelType,
            *dictionaryConstructorTablePtr_
        ) << abort(FatalIOError);
    }

    return autoPtr<impurityIncorporationModel>
    (
        cstrIter()(dict, mesh, rhoHost, volumeShapeFactor)
    );
}


// * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModel
::soluteConcentration(const label celli) const
{
    const scalar c = solute_[celli];

    // Accommodate small transport-solver undershoots without hiding a
    // physically invalid concentration field.
    if (!std::isfinite(c) || c < -ROOTSMALL*max(scalar(1), mag(c)))
    {
        FatalErrorInFunction
            << "Solute concentration must be finite and non-negative. "
            << "Received " << c << " in cell " << celli
            << exit(FatalError);
    }

    return max(c, scalar(0));
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModel
::impurityConcentration(const label celli) const
{
    const scalar ci = impurity_[celli];

    if (!std::isfinite(ci) || ci < -ROOTSMALL*max(scalar(1), mag(ci)))
    {
        FatalErrorInFunction
            << "Impurity concentration must be finite and non-negative. "
            << "Received " << ci << " in cell " << celli
            << exit(FatalError);
    }

    return max(ci, scalar(0));
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModel::langmuir
(
    const scalar K,
    const scalar c
)
{
    const scalar Kc = K*c;

    return Kc/(1.0 + Kc);
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModel
::readNonNegative(const dictionary& dict, const word& key)
{
    const scalar value = readScalar(dict.lookup(key));

    if (!std::isfinite(value) || value < 0)
    {
        FatalIOErrorInFunction(dict)
            << key << " must be finite and non-negative, but is " << value
            << exit(FatalIOError);
    }

    return value;
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModel
::readPositive(const dictionary& dict, const word& key)
{
    const scalar value = readScalar(dict.lookup(key));

    if (!std::isfinite(value) || !(value > 0))
    {
        FatalIOErrorInFunction(dict)
            << key << " must be finite and positive, but is " << value
            << exit(FatalIOError);
    }

    return value;
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModel
::readDimensioned
(
    const dictionary& dict,
    const word& key,
    const dimensionSet& dims,
    const bool strictlyPositive,
    const bool signFree
)
{
    const dimensionedScalar coefficient(key, dims, dict);
    const scalar value = coefficient.value();

    if (coefficient.dimensions() != dims)
    {
        FatalIOErrorInFunction(dict)
            << key << " has dimensions " << coefficient.dimensions()
            << ", expected " << dims << exit(FatalIOError);
    }

    if
    (
        !std::isfinite(value)
     || (!signFree && strictlyPositive && !(value > 0))
     || (!signFree && !strictlyPositive && value < 0)
    )
    {
        FatalIOErrorInFunction(dict)
            << key << " must be finite and "
            << (strictlyPositive ? "positive" : "non-negative")
            << ", but is " << value << exit(FatalIOError);
    }

    return value;
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModel::temperature
(
    const label celli
) const
{
    const scalar T = T_[celli];

    if (!std::isfinite(T) || !(T > 0))
    {
        FatalErrorInFunction
            << "Temperature must be finite and positive. Received " << T
            << " in cell " << celli << exit(FatalError);
    }

    return T;
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModel::calcCoverage
(
    const label
) const
{
    return 0.0;
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModel
::calcGrowthFactor
(
    const label,
    const scalar
) const
{
    return 1.0;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::impurityIncorporationModel::preUpdate()
{
    correct();
}


void Foam::populationBalanceSubModels::impurityIncorporationModel::correct()
{
    forAll(coverage_, celli)
    {
        const scalar theta = calcCoverage(celli);

        if (!std::isfinite(theta) || theta < -ROOTSMALL || theta > 1 + ROOTSMALL)
        {
            FatalErrorInFunction
                << type() << " produced coverage " << theta
                << " outside [0, 1] in cell " << celli
                << exit(FatalError);
        }

        // Remove only round-off excursions at the physical bounds.
        coverage_[celli] = min(max(theta, scalar(0)), scalar(1));

        const scalar factor = calcGrowthFactor(celli, coverage_[celli]);

        if (!std::isfinite(factor) || factor < -ROOTSMALL || factor > 1 + ROOTSMALL)
        {
            FatalErrorInFunction
                << type() << " produced growth factor " << factor
                << " outside [0, 1] in cell " << celli
                << exit(FatalError);
        }

        growthFactor_[celli] = min(max(factor, scalar(0)), scalar(1));
    }

    coverage_.correctBoundaryConditions();
    growthFactor_.correctBoundaryConditions();
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModel::depositRatio
(
    const label celli,
    const scalar growthRate
) const
{
    scalar ratio = latticeDepositRatio(celli, max(growthRate, scalar(0)));

    if (epsOcc_ > 0)
    {
        ratio += epsOcc_*impurityConcentration(celli)/rhoHost_;
    }

    if (!std::isfinite(ratio) || ratio < 0)
    {
        FatalErrorInFunction
            << type() << " produced deposit ratio " << ratio
            << " in cell " << celli << " for growth rate " << growthRate
            << exit(FatalError);
    }

    return ratio;
}


// ************************************************************************* //
