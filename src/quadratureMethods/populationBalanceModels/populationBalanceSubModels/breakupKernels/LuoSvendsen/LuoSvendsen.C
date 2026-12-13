/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2015-2018 by Alberto Passalacqua
    Contributed 2018-07-31 to the OpenFOAM Foundation
    Copyright (C) 2018 OpenFOAM Foundation
    Copyright (C) 2019-2026 Alberto Passalacqua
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

#include "LuoSvendsen.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace breakupKernels
{
    defineTypeNameAndDebug(LuoSvendsen, 0);

    addToRunTimeSelectionTable
    (
        breakupKernel,
        LuoSvendsen,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace
{

//- The dictionary of the kernel; one that holds the coefficients of
//  turbulentPowerLaw is refused
const Foam::dictionary& checkPowerLaw(const Foam::dictionary& dict)
{
    for (const Foam::word key : {"epsilonExp", "nuExp", "sizeExp"})
    {
        if (dict.found(key))
        {
            FatalIOErrorInFunction(dict)
                << "Breakup kernel LuoSvendsen given the power-law "
                << "coefficient " << key << ": the power law is selected "
                << "as breakupKernel turbulentPowerLaw" << Foam::nl
                << Foam::exit(Foam::FatalIOError);
        }
    }

    return dict;
}

}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::breakupKernels::LuoSvendsen
::LuoSvendsen
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    breakupKernel(checkPowerLaw(dict), mesh),
    breakup_(dict, mesh),
    alphacPtr_(nullptr)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::breakupKernels::LuoSvendsen::~LuoSvendsen()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::breakupKernels::LuoSvendsen::preUpdate()
{
    breakupKernel::preUpdate();

    breakup_.update();

    // A continuous phase without a name, alone in its domain, fills it
    const word& phase = breakup_.continuousPhase();

    alphacPtr_ =
        phase.empty()
      ? nullptr
      : mesh_.findObject<volScalarField>
        (
            IOobject::groupName("alpha", phase)
        );
}


Foam::scalar
Foam::populationBalanceSubModels::breakupKernels::LuoSvendsen::Kb
(
    const scalar& abscissa,
    const label celli,
    const label environment
) const
{
    FatalErrorInFunction
        << "The kernel " << typeName << " is written on the diameter of a "
        << "particle, which the nodes of a quadrature give it"
        << abort(FatalError);

    return 0;
}


Foam::scalar
Foam::populationBalanceSubModels::breakupKernels::LuoSvendsen::nodeKb
(
    const scalar& abscissa,
    const scalar& d,
    const scalar& rho,
    const label celli,
    const label environment
) const
{
    const scalar alphac = alphacPtr_ ? (*alphacPtr_)[celli] : scalar(1);

    return alphac*breakup_.specificRate(d, celli);
}


// ************************************************************************* //
