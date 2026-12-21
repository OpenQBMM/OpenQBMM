/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2024 Junjie Li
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

#include "HounslowEfficiency.H"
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
    defineTypeNameAndDebug(Hounslow, 0);

    addToRunTimeSelectionTable
    (
        coalescenceEfficiencyKernel,
        Hounslow,
        dictionary
    );
}
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::Hounslow::Hounslow
(
    const dictionary& dict,
    const fvMesh& mesh,
    const word& continuousPhase
)
:
    coalescenceEfficiencyKernel(dict, mesh, continuousPhase),
    LstarSigmaY_("Lstar_sigmaY", dimForce/dimLength, dict),
    Mg_(dict.get<scalar>("Mg")),
    sigmag_(dict.get<scalar>("sigmag")),
    shear_(dict, mesh, continuousPhase, true),
    growthModel_(growthModel::New(dict.subDict("growthModel"), mesh))
{
    if (LstarSigmaY_.value() <= 0 || Mg_ <= 0 || sigmag_ <= 1)
    {
        FatalIOErrorInFunction(dict)
            << "Lstar_sigmaY and Mg have to be positive, and sigmag larger "
            << "than one." << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::Hounslow::preUpdate()
{
    shear_.update();
}


Foam::scalar Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::Hounslow::Pc
(
    const scalar& d1,
    const scalar& d2,
    const vector& Ur,
    const label celli
) const
{
    const scalar G = growthModel_->Kg(sqrt(d1*d2), celli);

    if (G <= 0)
    {
        return 0;
    }

    // The tension the shear puts on the bridge
    const scalar tension = sqr(shear_.rate(celli))*shear_.mu(celli)*d1*d2;

    if (tension <= 0)
    {
        return 1;
    }

    const scalar M = LstarSigmaY_.value()*G/tension;

    return 0.5*(1 + erf(log(M/Mg_)/(sqrt(2.0)*log(sigmag_))));
}


// ************************************************************************* //
