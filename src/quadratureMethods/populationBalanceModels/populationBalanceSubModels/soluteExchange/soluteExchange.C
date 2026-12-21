/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Junjie Li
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

#include "soluteExchange.H"
#include "zeroGradientFvPatchFields.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::populationBalanceSubModels::soluteExchange::updateSaturation()
{
    forAll(Csat_, celli)
    {
        Csat_[celli] = saturationModel_->Csat(T_[celli]);

        if (Csat_[celli] <= 0)
        {
            FatalErrorInFunction
                << "The solubility " << saturationModel_->type() << " is "
                << Csat_[celli] << " kg/m^3 at T = " << T_[celli]
                << " K in cell " << celli << ", outside its range." << nl
                << exit(FatalError);
        }
    }

    Csat_.correctBoundaryConditions();
}


void Foam::populationBalanceSubModels::soluteExchange::updateSupersaturation()
{
    sigma_.primitiveFieldRef() =
        C_.primitiveField()/Csat_.primitiveField() - 1;

    sigma_.correctBoundaryConditions();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::soluteExchange::soluteExchange
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    mesh_(mesh),
    saturationModel_
    (
        solutionSaturationModel::New(dict.subDict("saturationModel"))
    ),
    rhoCrystal_(dimensionedScalar("rhoCrystal", dimDensity, dict).value()),
    shapeFactor_
    (
        dict.getOrDefault<scalar>("shapeFactor", constant::mathematical::pi/6)
    ),
    crystalMass_(rhoCrystal_*shapeFactor_),
    ownC_(readField(dict.getOrDefault<word>("solute", "C"), mesh)),
    C_
    (
        mesh.lookupObjectRef<volScalarField>
        (
            dict.getOrDefault<word>("solute", "C")
        )
    ),
    ownT_(readField(dict.getOrDefault<word>("temperature", "T"), mesh)),
    T_
    (
        mesh.lookupObject<volScalarField>
        (
            dict.getOrDefault<word>("temperature", "T")
        )
    ),
    Csat_
    (
        IOobject
        (
            IOobject::groupName(C_.name(), "saturation"),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(C_.dimensions(), Zero),
        zeroGradientFvPatchScalarField::typeName
    ),
    sigma_
    (
        IOobject
        (
            dict.getOrDefault<word>("supersaturation", "sigma"),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, Zero),
        zeroGradientFvPatchScalarField::typeName
    ),
    mass_(mesh.nCells(), Zero)
{
    if (rhoCrystal_ <= 0 || shapeFactor_ <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "The density and the shape factor of the crystals have to be "
            << "positive." << nl
            << exit(FatalIOError);
    }

    if (C_.dimensions() != dimDensity)
    {
        FatalIOErrorInFunction(dict)
            << "The concentration " << C_.name() << " has the dimensions "
            << C_.dimensions() << " and not those of a density." << nl
            << exit(FatalIOError);
    }

    updateSaturation();
    updateSupersaturation();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::autoPtr<Foam::volScalarField>
Foam::populationBalanceSubModels::soluteExchange::readField
(
    const word& name,
    const fvMesh& mesh
)
{
    if (mesh.foundObject<volScalarField>(name))
    {
        return nullptr;
    }

    Info<< "Reading field " << name << endl;

    return autoPtr<volScalarField>::New
    (
        IOobject
        (
            name,
            mesh.time().timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::AUTO_WRITE
        ),
        mesh
    );
}


void Foam::populationBalanceSubModels::soluteExchange::start
(
    const volScalarField& m3
)
{
    mass_ = C_.primitiveField() + crystalMass_*m3.primitiveField();

    updateSaturation();
    updateSupersaturation();
}


void Foam::populationBalanceSubModels::soluteExchange::finish
(
    const volScalarField& m3
)
{
    forAll(mass_, celli)
    {
        update(celli, m3[celli]);

        if (C_[celli] < -ROOTSMALL*mass_[celli])
        {
            FatalErrorInFunction
                << "The crystals of cell " << celli << " took more solute "
                << "than there is: the concentration is " << C_[celli]
                << " kg/m^3. The step is too long for the explicit "
                << "integration of the sources; set solveOde." << nl
                << exit(FatalError);
        }
    }

    C_.correctBoundaryConditions();
    sigma_.correctBoundaryConditions();
}


// ************************************************************************* //
