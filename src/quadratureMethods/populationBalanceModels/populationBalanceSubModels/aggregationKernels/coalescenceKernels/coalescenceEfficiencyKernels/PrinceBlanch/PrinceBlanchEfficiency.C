/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2018-2019 OpenFOAM Foundation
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

#include "PrinceBlanchEfficiency.H"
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
    defineTypeNameAndDebug(PrinceBlanch, 0);

    addToRunTimeSelectionTable
    (
        coalescenceEfficiencyKernel,
        PrinceBlanch,
        dictionary
    );
}
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::PrinceBlanch::PrinceBlanch
(
    const dictionary& dict,
    const fvMesh& mesh,
    const word& continuousPhase
)
:
    coalescenceEfficiencyKernel(dict, mesh, continuousPhase),
    h0_(dict.getOrDefault<scalar>("h0", 1e-4)),
    hf_(dict.getOrDefault<scalar>("hf", 1e-8)),
    sigma_("sigma", dimForce/dimLength, dict),
    epsilonc_
    (
        IOobject
        (
            "PrinceBlanchEfficiency:epsilonc",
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
            "PrinceBlanchEfficiency:rhoc",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar(dimDensity, Zero)
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::PrinceBlanch::~PrinceBlanch()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::PrinceBlanch::update
(
    const fluidThermo& thermo,
    const turbulenceModel& turb
)
{
    epsilonc_ = turb.epsilon();
    epsilonc_.clamp_min(0);
    rhoc_ = thermo.rho();
}


Foam::scalar Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::PrinceBlanch::Pc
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

    const scalar rij = 1.0/(1.0/d1 + 1.0/d2);

    // The time the film takes to drain over the time of the contact
    const scalar tByTau =
        sqrt(pow3(rij)*rhoc_[celli]/(16.0*sigma_.value()))*log(h0_/hf_)
       *cbrt(epsilonc_[celli])/pow(rij, 2.0/3.0);

    return exp(-tByTau);
}


// ************************************************************************* //
