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

#include "shearPowerLawBreakup.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace breakupKernels
{
    defineTypeNameAndDebug(shearPowerLawBreakup, 0);

    addToRunTimeSelectionTable
    (
        breakupKernel,
        shearPowerLawBreakup,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::breakupKernels::
shearPowerLawBreakup::shearPowerLawBreakup
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    breakupKernel(dict, mesh),
    shearExponent_(dict.get<scalar>("shearExponent")),
    sizeExponent_(dict.get<scalar>("sizeExponent")),
    bStar_
    (
        "bStar",
        pow(dimLength, -sizeExponent_)*pow(dimTime, shearExponent_ - 1),
        dict
    ),
    shear_
    (
        dict,
        mesh,
        dict.getOrDefault<word>("continuousPhase", word::null)
    )
{
    if (bStar_.value() < 0 || shearExponent_ < 0 || sizeExponent_ < 0)
    {
        FatalIOErrorInFunction(dict)
            << "bStar, shearExponent and sizeExponent cannot be negative."
            << nl << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::breakupKernels::
shearPowerLawBreakup::preUpdate()
{
    breakupKernel::preUpdate();

    shear_.update();
}


Foam::scalar Foam::populationBalanceSubModels::breakupKernels::
shearPowerLawBreakup::Kb
(
    const scalar& abscissa,
    const label celli,
    const label environment
) const
{
    return
        bStar_.value()*pow(shear_.rate(celli), shearExponent_)
       *pow(abscissa, sizeExponent_);
}


// ************************************************************************* //
