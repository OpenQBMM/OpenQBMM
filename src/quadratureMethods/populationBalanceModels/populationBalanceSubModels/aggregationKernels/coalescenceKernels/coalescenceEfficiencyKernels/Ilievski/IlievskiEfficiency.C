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

#include "IlievskiEfficiency.H"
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
    defineTypeNameAndDebug(Ilievski, 0);

    addToRunTimeSelectionTable
    (
        coalescenceEfficiencyKernel,
        Ilievski,
        dictionary
    );
}
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::Ilievski::Ilievski
(
    const dictionary& dict,
    const fvMesh& mesh,
    const word& continuousPhase
)
:
    coalescenceEfficiencyKernel(dict, mesh, continuousPhase),
    psi0_(dict.get<scalar>("psi0")),
    CIlievski_(dict.get<scalar>("CIlievski")),
    Utip_("Utip", dimVelocity, dict),
    shear_(dict, mesh, continuousPhase, true),
    growthModel_(growthModel::New(dict.subDict("growthModel"), mesh)),
    m0_
    (
        mesh.lookupObject<volScalarField>
        (
            dict.getOrDefault<word>("m0Name", "moment.0.populationBalance")
        )
    ),
    m1_
    (
        mesh.lookupObject<volScalarField>
        (
            dict.getOrDefault<word>("m1Name", "moment.1.populationBalance")
        )
    )
{
    if (psi0_ < 0 || psi0_ > 1 || CIlievski_ < 0 || Utip_.value() <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "psi0 has to be between zero and one, CIlievski not negative "
            << "and Utip positive." << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::Ilievski::preUpdate()
{
    shear_.update();
}


Foam::scalar Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::Ilievski::Pc
(
    const scalar& d1,
    const scalar& d2,
    const vector& Ur,
    const label celli
) const
{
    if (m0_[celli] <= 0 || m1_[celli] <= 0)
    {
        return 0;
    }

    const scalar L10 = m1_[celli]/m0_[celli];
    const scalar G = growthModel_->Kg(L10, celli);

    if (G <= 0)
    {
        return 0;
    }

    return
        psi0_
       /(
            1
          + CIlievski_*pow(shear_.mu(celli), 1.5)
           *pow(sqr(shear_.rate(celli))/Utip_.value(), 2.25)
           *pow3(L10/G)
        );
}


// ************************************************************************* //
