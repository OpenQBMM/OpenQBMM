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
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::crystalImpurity::start
(
    const volScalarField& m31
)
{
    mass_ = C_.primitiveField() + solute_.crystalMass()*m31.primitiveField();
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

        if (C_[celli] < -ROOTSMALL*mass_[celli])
        {
            FatalErrorInFunction
                << "The crystals of cell " << celli << " took more of the "
                << "impurity " << C_.name() << " than there is: its "
                << "concentration is " << C_[celli] << " kg/m^3. The step is "
                << "too long for the explicit integration of the sources; "
                << "set solveOde." << nl
                << exit(FatalError);
        }

        ratio_[celli] =
            m3[celli] > 0 ? m31[celli]/m3[celli] : 0;
    }

    C_.correctBoundaryConditions();
    ratio_.correctBoundaryConditions();
}


// ************************************************************************* //
