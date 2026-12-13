/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2019 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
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

#include "LuoFilmDrainageEfficiency.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{
namespace coalescenceEfficiencyKernels
{
    defineTypeNameAndDebug(LuoFilmDrainage, 0);

    addToRunTimeSelectionTable
    (
        coalescenceEfficiencyKernel,
        LuoFilmDrainage,
        dictionary
    );
}
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::LuoFilmDrainage::LuoFilmDrainage
(
    const dictionary& dict,
    const fvMesh& mesh,
    const word& continuousPhase
)
:
    coalescenceEfficiencyKernel(dict, mesh, continuousPhase),
    dispersedPhase_(dict.get<word>("dispersedPhase")),
    C1_(dict.getOrDefault<scalar>("C1", 1.0)),
    beta_(dict.getOrDefault<scalar>("beta", 2.05)),
    Cvm_(dict.getOrDefault<scalar>("Cvm", 0.5)),
    sigma_("sigma", dimForce/dimLength, dict),
    epsilonc_
    (
        IOobject
        (
            "LuoFilmDrainage:epsilonc",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar(sqr(dimVelocity)/dimTime, Zero)
    ),
    rhoc_
    (
        IOobject
        (
            "LuoFilmDrainage:rhoc",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar(dimDensity, Zero)
    ),
    rhod_
    (
        IOobject
        (
            "LuoFilmDrainage:rhod",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar(dimDensity, Zero)
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::LuoFilmDrainage::~LuoFilmDrainage()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::LuoFilmDrainage::update
(
    const fluidThermo& thermo,
    const turbulenceModel& turb
)
{
    epsilonc_ = turb.epsilon();
    epsilonc_.clamp_min(0);
    rhoc_ = thermo.rho();
    rhod_ =
        mesh_.lookupObject<volScalarField>
        (
            IOobject::groupName("thermo:rho", dispersedPhase_)
        );
}


Foam::scalar Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::LuoFilmDrainage::Pc
(
    const scalar& d1,
    const scalar& d2,
    const vector& Ur,
    const label celli
) const
{
    if (d1 <= 0 || d2 <= 0)
    {
        return 1;
    }

    const scalar xi = d1/d2;

    const scalar uij =
        sqrt(beta_)*cbrt(epsilonc_[celli])
       *sqrt(pow(d1, 2.0/3.0) + pow(d2, 2.0/3.0));

    return
        exp
        (
          - C1_*sqrt(0.75*(1 + sqr(xi))*(1 + pow3(xi)))
           /(sqrt(rhod_[celli]/rhoc_[celli] + Cvm_)*pow3(1 + xi))
           *sqrt(rhoc_[celli]*d1*sqr(uij)/sigma_.value())
        );
}


// ************************************************************************* //
