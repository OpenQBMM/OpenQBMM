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

#include "slowAdsorption.H"
#include "addToRunTimeSelectionTable.H"
#include <cmath>
#include "fvc.H"
#include "gaussConvectionScheme.H"
#include "upwind.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace impurityIncorporationModels
{
    defineTypeNameAndDebug(slowAdsorption, 0);

    addToRunTimeSelectionTable
    (
        impurityIncorporationModel,
        slowAdsorption,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::impurityIncorporationModels::
slowAdsorption::slowAdsorption
(
    const dictionary& dict,
    const fvMesh& mesh,
    const soluteExchange& solute,
    const volScalarField& impurity
)
:
    adsorptionControlled(dict, mesh, solute, impurity),
    K_(readDimensioned(dict, "K", inv(dimDensity))),
    tau_(readDimensioned(dict, "tau", dimTime, true)),
    alpha_(readNonNegative(dict, "alpha")),
    phi_
    (
        mesh.lookupObject<surfaceScalarField>
        (
            dict.lookupOrDefault<word>("phi", "phi")
        )
    ),
    thetaC_
    (
        IOobject
        (
            IOobject::groupName("thetaC", dict.dictName()),
            mesh.time().timeName(),
            mesh,
            IOobject::READ_IF_PRESENT,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar("zero", dimless, 0.0),
        fvPatchFieldBase::zeroGradientType()
    )
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void
Foam::populationBalanceSubModels::impurityIncorporationModels::
slowAdsorption::preUpdate()
{
    const scalar dt = mesh_.time().deltaTValue();

    // Explicit first-order upwind transport with the carrier flux, bounded up
    // to the Courant number of one the transport of the moments needs
    const volScalarField advection
    (
        fv::gaussConvectionScheme<scalar>
        (
            mesh_,
            phi_,
            tmp<surfaceInterpolationScheme<scalar>>
            (
                new upwind<scalar>(mesh_, phi_)
            )
        ).fvcDiv(phi_, thetaC_)
      - fvc::div(phi_)*thetaC_
    );

    // Exact relaxation towards the equilibrium coverage, from the coverage at
    // the start of the step
    const scalar relaxed = -std::expm1(-dt/tau_);

    const scalarField& theta0 = thetaC_.oldTime().primitiveField();

    forAll(thetaC_, celli)
    {
        const scalar transported = theta0[celli] - dt*advection[celli];
        const scalar thetaEq = langmuir(K_, impurityConcentration(celli));

        thetaC_[celli] = transported + (thetaEq - transported)*relaxed;
    }

    thetaC_.correctBoundaryConditions();
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
slowAdsorption::calcCoverage
(
    const label celli
) const
{
    return thetaC_[celli];
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::
slowAdsorption::calcGrowthFactor
(
    const label,
    const scalar coverage
) const
{
    return max(1.0 - alpha_*coverage, scalar(0));
}


// ************************************************************************* //
