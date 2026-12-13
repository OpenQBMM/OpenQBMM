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

#include "PrinceBlanchFrequency.H"
#include "addToRunTimeSelectionTable.H"
#include "mathematicalConstants.H"
#include "uniformDimensionedFields.H"
#include "fvcGrad.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{
namespace coalescenceFrequencyKernels
{
    defineTypeNameAndDebug(PrinceBlanch, 0);

    addToRunTimeSelectionTable
    (
        coalescenceFrequencyKernel,
        PrinceBlanch,
        dictionary
    );
}
}
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::populationBalanceSubModels::aggregationKernels::
coalescenceFrequencyKernels::PrinceBlanch::riseVelocity
(
    const scalar d,
    const label celli
) const
{
    if (d <= 0)
    {
        return 0;
    }

    return
        sqrt
        (
            2.14*sigma_.value()/(rhoc_[celli]*d) + 0.505*g_*d
        );
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceFrequencyKernels::PrinceBlanch::PrinceBlanch
(
    const dictionary& dict,
    const fvMesh& mesh,
    const word& continuousPhase
)
:
    coalescenceFrequencyKernel(dict, mesh, continuousPhase),
    mesh_(mesh),
    continuousPhase_(continuousPhase),
    C1_(dict.getOrDefault<scalar>("C1", 0.356)),
    turbulence_(dict.getOrDefault<Switch>("turbulence", true)),
    buoyancy_(dict.getOrDefault<Switch>("buoyancy", true)),
    laminarShear_(dict.getOrDefault<Switch>("laminarShear", false)),
    sigma_("sigma", dimForce/dimLength, dict),
    g_(0),
    epsilonc_
    (
        IOobject
        (
            "PrinceBlanch:epsilonc",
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
            "PrinceBlanch:rhoc",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar(dimDensity, Zero)
    ),
    shearRate_
    (
        IOobject
        (
            "PrinceBlanch:shearRate",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar(inv(dimTime), Zero)
    )
{
    if (buoyancy_)
    {
        g_ =
            mag
            (
                mesh.time().lookupObject<uniformDimensionedVectorField>("g")
               .value()
            );
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceFrequencyKernels::PrinceBlanch::~PrinceBlanch()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::aggregationKernels::
coalescenceFrequencyKernels::PrinceBlanch::update
(
    const fluidThermo& thermo,
    const turbulenceModel& turb
)
{
    epsilonc_ = turb.epsilon();
    epsilonc_.clamp_min(0);
    rhoc_ = thermo.rho();

    if (laminarShear_)
    {
        const volVectorField& Uc =
            mesh_.lookupObject<volVectorField>
            (
                IOobject::groupName("U", continuousPhase_)
            );

        shearRate_ = sqrt(2.0)*mag(symm(fvc::grad(Uc)));
    }
}


Foam::scalar Foam::populationBalanceSubModels::aggregationKernels::
coalescenceFrequencyKernels::PrinceBlanch::omega
(
    const scalar& d1,
    const scalar& d2,
    const vector& Ur,
    const label celli
) const
{
    const scalar pi = constant::mathematical::pi;
    scalar omega = 0;

    if (turbulence_)
    {
        omega +=
            C1_*pi*sqr(d1 + d2)*cbrt(epsilonc_[celli])
           *sqrt(pow(d1, 2.0/3.0) + pow(d2, 2.0/3.0));
    }

    if (buoyancy_)
    {
        omega +=
            pi/4.0*sqr(d1 + d2)
           *mag(riseVelocity(d1, celli) - riseVelocity(d2, celli));
    }

    if (laminarShear_)
    {
        omega += pow3(d1 + d2)/6.0*shearRate_[celli];
    }

    return omega;
}


// ************************************************************************* //
