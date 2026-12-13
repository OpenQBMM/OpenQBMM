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

#include "CoulaloglouTavlaridesEfficiency.H"
#include "addToRunTimeSelectionTable.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{
namespace coalescenceEfficiencyKernels
{
    defineTypeNameAndDebug(CoulaloglouTavlarides, 0);

    addToRunTimeSelectionTable
    (
        coalescenceEfficiencyKernel,
        CoulaloglouTavlarides,
        dictionary
    );
}
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::CoulaloglouTavlarides::CoulaloglouTavlarides
(
    const dictionary& dict,
    const fvMesh& mesh,
    const word& continuousPhase
)
:
    coalescenceEfficiencyKernel(dict, mesh, continuousPhase),
    continuousPhase_(continuousPhase),
    C2_(dict.getOrDefault<scalar>("C2", 1.83e9)),
    sigma_("sigma", dimForce/dimLength, dict),
    epsilonc_
    (
        IOobject
        (
            "CoulaloglouTavlaridesEfficiency:epsilonc",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar(sqr(dimVelocity)/dimTime, Zero)
    ),
    muc_
    (
        IOobject
        (
            "CoulaloglouTavlaridesEfficiency:muc",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar(dimDynamicViscosity, Zero)
    ),
    rhoc_
    (
        IOobject
        (
            "CoulaloglouTavlaridesEfficiency:rhoc",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar(dimDensity, Zero)
    ),
    alphad_
    (
        IOobject
        (
            "CoulaloglouTavlaridesEfficiency:alphad",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar(dimless, Zero)
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::CoulaloglouTavlarides::~CoulaloglouTavlarides()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::CoulaloglouTavlarides::update
(
    const fluidThermo& thermo,
    const turbulenceModel& turb
)
{
    epsilonc_ = turb.epsilon();
    epsilonc_.clamp_min(0);
    muc_ = thermo.mu();
    rhoc_ = thermo.rho();

    const word alphaName(IOobject::groupName("alpha", continuousPhase_));

    if (mesh_.foundObject<volScalarField>(alphaName))
    {
        alphad_ = 1 - mesh_.lookupObject<volScalarField>(alphaName);
        alphad_.clamp_range(0, 1);
    }
}


Foam::scalar Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::CoulaloglouTavlarides::Pc
(
    const scalar& d1,
    const scalar& d2,
    const vector& Ur,
    const label celli
) const
{
    const scalar cbrtV1 = cbrt(constant::mathematical::pi/6.0*pow3(d1));
    const scalar cbrtV2 = cbrt(constant::mathematical::pi/6.0*pow3(d2));

    if (cbrtV1 + cbrtV2 <= 0)
    {
        return 1;
    }

    return
        exp
        (
          - C2_*muc_[celli]*rhoc_[celli]*epsilonc_[celli]
           /(sqr(sigma_.value())*pow3(1 + alphad_[celli]))
           *pow4(cbrtV1*cbrtV2/(cbrtV1 + cbrtV2))
        );
}


// ************************************************************************* //
