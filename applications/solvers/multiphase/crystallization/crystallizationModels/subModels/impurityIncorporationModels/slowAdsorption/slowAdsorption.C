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

Foam::populationBalanceSubModels::impurityIncorporationModels::slowAdsorption::slowAdsorption
(
    const dictionary& dict,
    const fvMesh& mesh,
    const scalar rhoHost,
    const scalar volumeShapeFactor
)
:
    adsorptionControlled(dict, mesh, rhoHost, volumeShapeFactor),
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
    ),
    lastTimeIndex_(mesh.time().timeIndex())
{
    // The coverage at the start time is the initial condition; it is advanced
    // from the next time step on.
    impurityIncorporationModel::correct();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

void
Foam::populationBalanceSubModels::impurityIncorporationModels::slowAdsorption::correct
(

)
{
    const label timeIndex = mesh_.time().timeIndex();

    // correct() is called before the population-balance sources and again
    // after the species equations; the coverage advances once per time step.
    if (timeIndex != lastTimeIndex_)
    {
        lastTimeIndex_ = timeIndex;

        const scalar dt = mesh_.time().deltaTValue();

        // Explicit first-order upwind transport with the carrier flux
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

        // Exact relaxation towards the local equilibrium coverage
        const scalar relaxed = -std::expm1(-dt/tau_);

        forAll(thetaC_, celli)
        {
            const scalar transported =
                min(max(thetaC_[celli] - dt*advection[celli], scalar(0)), scalar(1));
            const scalar thetaEq = langmuir(K_, impurityConcentration(celli));

            thetaC_[celli] = transported + (thetaEq - transported)*relaxed;
        }

        thetaC_.correctBoundaryConditions();
    }

    impurityIncorporationModel::correct();
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::slowAdsorption::calcCoverage
(
    const label celli
) const
{
    return thetaC_[celli];
}


Foam::scalar
Foam::populationBalanceSubModels::impurityIncorporationModels::slowAdsorption::calcGrowthFactor
(
    const label,
    const scalar coverage
) const
{
    return max(1.0 - alpha_*coverage, scalar(0));
}


// ************************************************************************* //
