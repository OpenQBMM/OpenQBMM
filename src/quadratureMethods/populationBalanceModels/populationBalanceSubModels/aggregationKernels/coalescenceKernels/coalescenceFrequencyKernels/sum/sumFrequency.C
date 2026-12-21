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

#include "sumFrequency.H"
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
    defineTypeNameAndDebug(sum, 0);

    addToRunTimeSelectionTable
    (
        coalescenceFrequencyKernel,
        sum,
        dictionary
    );
}
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceFrequencyKernels::sum::sum
(
    const dictionary& dict,
    const fvMesh& mesh,
    const word& continuousPhase
)
:
    coalescenceFrequencyKernel(dict, mesh, continuousPhase),
    frequencies_()
{
    const List<dictionary> dicts(dict.lookup("frequencies"));

    if (dicts.empty())
    {
        FatalIOErrorInFunction(dict)
            << "The frequencies of the sum are empty: list the "
            << "sub-dictionaries of the frequencies to add, each with its "
            << "frequency entry" << exit(FatalIOError);
    }

    frequencies_.resize(dicts.size());

    forAll(dicts, i)
    {
        frequencies_.set
        (
            i,
            coalescenceFrequencyKernel::New(dicts[i], mesh, continuousPhase)
        );
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::
coalescenceFrequencyKernels::sum::~sum()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::aggregationKernels::
coalescenceFrequencyKernels::sum::preUpdate()
{
    forAll(frequencies_, i)
    {
        frequencies_[i].preUpdate();
    }
}


bool Foam::populationBalanceSubModels::aggregationKernels::
coalescenceFrequencyKernels::sum::requiresUpdate() const
{
    forAll(frequencies_, i)
    {
        if (frequencies_[i].requiresUpdate())
        {
            return true;
        }
    }

    return false;
}


void Foam::populationBalanceSubModels::aggregationKernels::
coalescenceFrequencyKernels::sum::update
(
    const fluidThermo& thermo,
    const turbulenceModel& turb
)
{
    forAll(frequencies_, i)
    {
        frequencies_[i].update(thermo, turb);
    }
}


Foam::scalar Foam::populationBalanceSubModels::aggregationKernels::
coalescenceFrequencyKernels::sum::omega
(
    const scalar& d1,
    const scalar& d2,
    const vector& Ur,
    const label celli
) const
{
    scalar omega = 0;

    forAll(frequencies_, i)
    {
        omega += frequencies_[i].omega(d1, d2, Ur, celli);
    }

    return omega;
}


// ************************************************************************* //
