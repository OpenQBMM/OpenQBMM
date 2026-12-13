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

#include "LaakkonenAlopaeusAittamaa.H"
#include "addToRunTimeSelectionTable.H"
#include "turbulentFluidThermoModel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace breakupKernels
{
    defineTypeNameAndDebug(LaakkonenAlopaeusAittamaa, 0);

    addToRunTimeSelectionTable
    (
        breakupKernel,
        LaakkonenAlopaeusAittamaa,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::breakupKernels::LaakkonenAlopaeusAittamaa
::LaakkonenAlopaeusAittamaa
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    breakupKernel(dict, mesh),
    continuousPhase_(dict.get<word>("continuousPhase")),
    C1_(dict.getOrDefault<scalar>("C1", 6.0)),
    C2_(dict.getOrDefault<scalar>("C2", 0.04)),
    C3_(dict.getOrDefault<scalar>("C3", 0.01)),
    sigma_("sigma", dimForce/dimLength, dict),
    epsilonc_
    (
        IOobject
        (
            "LaakkonenAlopaeusAittamaa:epsilonc",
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
            "LaakkonenAlopaeusAittamaa:muc",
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
            "LaakkonenAlopaeusAittamaa:rhoc",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar(dimDensity, Zero)
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::breakupKernels::LaakkonenAlopaeusAittamaa
::~LaakkonenAlopaeusAittamaa()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::breakupKernels::
LaakkonenAlopaeusAittamaa::preUpdate()
{
    breakupKernel::preUpdate();

    const fluidThermo& thermo =
        mesh_.lookupObject<fluidThermo>
        (
            IOobject::groupName(basicThermo::dictName, continuousPhase_)
        );

    const turbulenceModel& turb =
        mesh_.lookupObject<turbulenceModel>
        (
            IOobject::groupName
            (
                turbulenceModel::propertiesName,
                continuousPhase_
            )
        );

    epsilonc_ = turb.epsilon();
    epsilonc_.clamp_min(0);
    muc_ = thermo.mu();
    rhoc_ = thermo.rho();
}


Foam::scalar
Foam::populationBalanceSubModels::breakupKernels::LaakkonenAlopaeusAittamaa::Kb
(
    const scalar& abscissa,
    const label celli,
    const label environment
) const
{
    FatalErrorInFunction
        << "The kernel " << typeName << " is written on the diameter of a "
        << "bubble and the density of its gas, which only the nodes of a "
        << "quadrature with velocities give it"
        << abort(FatalError);

    return 0;
}


Foam::scalar Foam::populationBalanceSubModels::breakupKernels::
LaakkonenAlopaeusAittamaa::nodeKb
(
    const scalar& abscissa,
    const scalar& d,
    const scalar& rho,
    const label celli,
    const label environment
) const
{
    if (rho <= 0)
    {
        FatalErrorInFunction
            << "The kernel " << typeName << " needs the density of the gas "
            << "of the bubbles, which the nodes of this quadrature do not "
            << "have: their size is not a mass"
            << abort(FatalError);
    }

    const scalar epsilon = epsilonc_[celli];

    if (d <= 0 || epsilon <= 0)
    {
        return 0;
    }

    const scalar cbrtEpsilon = cbrt(epsilon);

    return
        C1_*cbrtEpsilon
       *erfc
        (
            sqrt
            (
                C2_*sigma_.value()
               /(rhoc_[celli]*sqr(cbrtEpsilon)*pow(d, 5.0/3.0))
              + C3_*muc_[celli]
               /(sqrt(rhoc_[celli]*rho)*cbrtEpsilon*pow(d, 4.0/3.0))
            )
        );
}


// ************************************************************************* //
