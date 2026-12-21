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

#include "crystalImpurity.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::crystalImpurity::crystalImpurity
(
    const word& name,
    const dictionary& dict,
    const fvMesh& mesh,
    const soluteExchange& solute
)
:
    solute_(solute),
    ownC_(soluteExchange::readField(dict.get<word>("field"), mesh)),
    C_(mesh.lookupObjectRef<volScalarField>(dict.get<word>("field"))),
    nucleusRatio_(dict.getOrDefault<scalar>("nucleusRatio", 0)),
    incorporation_(impurityIncorporationModel::New(dict, mesh, solute, C_)),
    mass_(mesh.nCells(), Zero),
    C0_(C_.primitiveField()),
    ratio_
    (
        IOobject
        (
            IOobject::groupName("impurityRatio", name),
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, Zero),
        zeroGradientFvPatchScalarField::typeName
    )
{
    if (nucleusRatio_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "nucleusRatio cannot be negative." << nl
            << exit(FatalIOError);
    }

    if (C_.dimensions() != dimDensity)
    {
        FatalIOErrorInFunction(dict)
            << "The concentration " << C_.name() << " has the dimensions "
            << C_.dimensions() << " and not those of a density." << nl
            << exit(FatalIOError);
    }

    if (ownC_)
    {
        ownC_->oldTime();
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::crystalImpurity::start
(
    const volScalarField& m31
)
{
    soluteExchange::restart(ownC_);

    C0_ = C_.primitiveField();
    mass_ = C0_ + solute_.crystalMass()*m31.primitiveField();
}


void Foam::populationBalanceSubModels::crystalImpurity::updateRatio
(
    const volScalarField& m31,
    const volScalarField& m3
)
{
    forAll(ratio_, celli)
    {
        ratio_[celli] = m3[celli] > 0 ? m31[celli]/m3[celli] : 0;
    }

    ratio_.correctBoundaryConditions();
}


void Foam::populationBalanceSubModels::crystalImpurity::finish
(
    const volScalarField& m31,
    const volScalarField& m3
)
{
    forAll(mass_, celli)
    {
        update(celli, m31[celli]);

        soluteExchange::checkConcentration
        (
            C_,
            celli,
            C0_[celli],
            solute_.crystalMass()*m31[celli]
        );
    }

    C_.correctBoundaryConditions();

    updateRatio(m31, m3);
}


// ************************************************************************* //
