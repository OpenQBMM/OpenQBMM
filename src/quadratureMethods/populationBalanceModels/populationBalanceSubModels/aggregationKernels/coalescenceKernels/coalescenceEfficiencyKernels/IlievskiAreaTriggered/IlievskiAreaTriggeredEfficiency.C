/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Junjie Li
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

#include "IlievskiAreaTriggeredEfficiency.H"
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
    defineTypeNameAndDebug(IlievskiAreaTriggered, 0);

    addToRunTimeSelectionTable
    (
        coalescenceEfficiencyKernel,
        IlievskiAreaTriggered,
        dictionary
    );
}
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::IlievskiAreaTriggered::IlievskiAreaTriggered
(
    const dictionary& dict,
    const fvMesh& mesh,
    const word& continuousPhase
)
:
    Ilievski(dict, mesh, continuousPhase),
    psiBoostMax_(dict.get<scalar>("psiBoostMax")),
    alphaAreaAgg_("alphaAreaAgg", dimLength, dict),
    areaPowerAgg_(dict.getOrDefault<scalar>("areaPowerAgg", 1)),
    m2Offset_
    (
        dimensionedScalar::getOrDefault("m2Offset", dict, inv(dimLength), 0)
    ),
    m2_
    (
        mesh.lookupObject<volScalarField>
        (
            dict.getOrDefault<word>("m2Name", "moment.2.populationBalance")
        )
    )
{
    if
    (
        psiBoostMax_ < 0
     || psiBoostMax_ + dict.get<scalar>("psi0") > 1
     || alphaAreaAgg_.value() < 0
     || areaPowerAgg_ <= 0
    )
    {
        FatalIOErrorInFunction(dict)
            << "psiBoostMax and alphaAreaAgg cannot be negative, nor psi0 and "
            << "psiBoostMax together larger than one; areaPowerAgg has to be "
            << "positive." << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::populationBalanceSubModels::aggregationKernels::
coalescenceEfficiencyKernels::IlievskiAreaTriggered::Pc
(
    const scalar& d1,
    const scalar& d2,
    const vector& Ur,
    const label celli
) const
{
    const scalar Pc = Ilievski::Pc(d1, d2, Ur, celli);

    if (Pc <= 0)
    {
        return 0;
    }

    const scalar area =
        alphaAreaAgg_.value()*max(m2_[celli] - m2Offset_.value(), scalar(0));

    return Pc + psiBoostMax_*(1 - exp(-pow(area, areaPowerAgg_)));
}


// ************************************************************************* //
