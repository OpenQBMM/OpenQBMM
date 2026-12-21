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

#include "turbulentShear.H"
#include "fluidThermo.H"
#include "turbulenceModel.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::turbulentShear::readOptional
(
    const dictionary& dict,
    const word& name,
    const dimensionSet& dims
)
{
    if (!dict.found(name))
    {
        return -1;
    }

    const scalar value = dimensionedScalar(name, dims, dict).value();

    if (value < 0 || (value == 0 && name != "epsilon"))
    {
        FatalIOErrorInFunction(dict)
            << "The entry " << name << " has to be positive." << nl
            << exit(FatalIOError);
    }

    return value;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::turbulentShear::turbulentShear
(
    const dictionary& dict,
    const fvMesh& mesh,
    const word& continuousPhase,
    const bool needsRho
)
:
    mesh_(mesh),
    continuousPhase_(continuousPhase),
    epsilon0_(readOptional(dict, "epsilon", sqr(dimVelocity)/dimTime)),
    nu0_(readOptional(dict, "nu", dimViscosity)),
    rho0_(needsRho ? readOptional(dict, "rho", dimDensity) : -1),
    needsRho_(needsRho),
    epsilon_(mesh.nCells(), max(epsilon0_, scalar(0))),
    nu_(mesh.nCells(), nu0_),
    rho_(needsRho ? mesh.nCells() : 0, rho0_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::turbulentShear::update()
{
    const fluidThermo* thermoPtr =
        mesh_.cfindObject<fluidThermo>
        (
            IOobject::groupName(basicThermo::dictName, continuousPhase_)
        );

    if (epsilon0_ < 0 || (nu0_ < 0 && !thermoPtr))
    {
        const turbulenceModel& turb =
            mesh_.lookupObject<turbulenceModel>
            (
                IOobject::groupName
                (
                    turbulenceModel::propertiesName,
                    continuousPhase_
                )
            );

        if (epsilon0_ < 0)
        {
            epsilon_ = max(turb.epsilon()().primitiveField(), scalar(0));
        }

        if (nu0_ < 0 && !thermoPtr)
        {
            nu_ = turb.nu()().primitiveField();
        }
    }

    if (nu0_ < 0 && thermoPtr)
    {
        nu_ =
            thermoPtr->mu()().primitiveField()
           /thermoPtr->rho()().primitiveField();
    }

    if (needsRho_ && rho0_ < 0)
    {
        if (!thermoPtr)
        {
            FatalErrorInFunction
                << "The continuous phase has no thermophysical model: give "
                << "its density as the entry rho of the kernel." << nl
                << exit(FatalError);
        }

        rho_ = thermoPtr->rho()().primitiveField();
    }
}


// ************************************************************************* //
