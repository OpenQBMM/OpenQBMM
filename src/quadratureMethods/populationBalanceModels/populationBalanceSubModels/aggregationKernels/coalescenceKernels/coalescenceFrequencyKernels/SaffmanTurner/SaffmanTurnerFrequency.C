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

#include "SaffmanTurnerFrequency.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{
namespace coalescenceFrequencyKernels
{
    defineTypeNameAndDebug(SaffmanTurner, 0);

    addToRunTimeSelectionTable
    (
        coalescenceFrequencyKernel,
        SaffmanTurner,
        dictionary
    );
}
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceFrequencyKernels::SaffmanTurner::SaffmanTurner
(
    const dictionary& dict,
    const fvMesh& mesh,
    const word& continuousPhase
)
:
    coalescenceFrequencyKernel(dict, mesh, continuousPhase),
    C_(dict.getOrDefault<scalar>("C", 0.1618)),
    epsilonc_
    (
        IOobject
        (
            "SaffmanTurner:epsilonc",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar(sqr(dimVelocity)/dimTime, Zero)
    ),
    nuc_
    (
        IOobject
        (
            "SaffmanTurner:nuc",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar(dimViscosity, Zero)
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceFrequencyKernels::SaffmanTurner::~SaffmanTurner()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::aggregationKernels::
coalescenceFrequencyKernels::SaffmanTurner::update
(
    const fluidThermo& thermo,
    const turbulenceModel& turb
)
{
    epsilonc_ = turb.epsilon();
    epsilonc_.clamp_min(0);
    nuc_ = thermo.mu()/thermo.rho();
}


Foam::scalar Foam::populationBalanceSubModels::aggregationKernels::
coalescenceFrequencyKernels::SaffmanTurner::omega
(
    const scalar& d1,
    const scalar& d2,
    const vector& Ur,
    const label celli
) const
{
    return C_*pow3(d1 + d2)*sqrt(epsilonc_[celli]/nuc_[celli]);
}


// ************************************************************************* //
