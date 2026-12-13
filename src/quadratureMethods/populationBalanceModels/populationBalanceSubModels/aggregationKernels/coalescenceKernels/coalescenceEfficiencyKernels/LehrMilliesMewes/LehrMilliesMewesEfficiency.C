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

#include "LehrMilliesMewesEfficiency.H"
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
    defineTypeNameAndDebug(LehrMilliesMewes, 0);

    addToRunTimeSelectionTable
    (
        coalescenceEfficiencyKernel,
        LehrMilliesMewes,
        dictionary
    );
}
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::LehrMilliesMewes::LehrMilliesMewes
(
    const dictionary& dict,
    const fvMesh& mesh,
    const word& continuousPhase
)
:
    coalescenceEfficiencyKernel(dict, mesh, continuousPhase),
    continuousPhase_(continuousPhase),
    uCrit_(dict.getOrDefault<scalar>("uCrit", 0.08)),
    alphaMax_(dict.getOrDefault<scalar>("alphaMax", 0.6)),
    residualAlpha_(dict.getOrDefault<scalar>("residualAlpha", 1e-6)),
    epsilonc_
    (
        IOobject
        (
            "LehrMilliesMewesEfficiency:epsilonc",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar(sqr(dimVelocity)/dimTime, Zero)
    ),
    alphad_
    (
        IOobject
        (
            "LehrMilliesMewesEfficiency:alphad",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar(dimless, alphaMax_)
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::LehrMilliesMewes::~LehrMilliesMewes()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::LehrMilliesMewes::update
(
    const fluidThermo& thermo,
    const turbulenceModel& turb
)
{
    epsilonc_ = turb.epsilon();
    epsilonc_.clamp_min(0);

    const word alphaName(IOobject::groupName("alpha", continuousPhase_));

    if (mesh_.foundObject<volScalarField>(alphaName))
    {
        alphad_ = 1 - mesh_.lookupObject<volScalarField>(alphaName);
        alphad_.clamp_range(residualAlpha_, 1);
    }
}


Foam::scalar Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::LehrMilliesMewes::Pc
(
    const scalar& d1,
    const scalar& d2,
    const vector& Ur,
    const label celli
) const
{
    const scalar uChar =
        max
        (
            sqrt(2.0)*cbrt(epsilonc_[celli])
           *sqrt(pow(d1, 2.0/3.0) + pow(d2, 2.0/3.0)),
            mag(Ur)
        );

    const scalar velocityShare = uChar > uCrit_ ? uCrit_/uChar : scalar(1);

    return
        velocityShare
       *exp(-sqr(cbrt(alphaMax_)/cbrt(alphad_[celli]) - 1));
}


// ************************************************************************* //
