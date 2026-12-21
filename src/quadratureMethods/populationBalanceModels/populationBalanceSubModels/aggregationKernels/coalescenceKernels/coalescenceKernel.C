/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2017-2018 by Alberto Passalacqua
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

#include "coalescenceKernel.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace aggregationKernels
{
    defineTypeNameAndDebug(coalescence, 0);

    addToRunTimeSelectionTable
    (
        aggregationKernel,
        coalescence,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::dictionary
Foam::populationBalanceSubModels::aggregationKernels::coalescence::modelDict
(
    const dictionary& dict,
    const word& coeffsName
)
{
    dictionary modelDict(dict);
    modelDict.merge(dict.subOrEmptyDict(coeffsName));

    return modelDict;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::coalescence::
coalescence
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    aggregationKernel(dict, mesh),
    continuousPhase_(dict.getOrDefault("continuousPhase", word::null)),
    frequencyDict_(modelDict(dict, "frequencyCoeffs")),
    efficiencyDict_(modelDict(dict, "efficiencyCoeffs")),
    frequency_
    (
        coalescenceFrequencyKernel::New
        (
            frequencyDict_,
            mesh,
            continuousPhase_
        )
    ),
    efficiency_
    (
        coalescenceEfficiencyKernel::New
        (
            efficiencyDict_,
            mesh,
            continuousPhase_
        )
    )
{
    if
    (
        dict.found("C1")
     && (
            !dict.subOrEmptyDict("frequencyCoeffs").found("C1")
         || !dict.subOrEmptyDict("efficiencyCoeffs").found("C1")
        )
    )
    {
        WarningInFunction
            << "C1 of the dictionary of the coalescence kernel goes to its "
            << "frequency " << frequencyDict_.get<word>("frequency")
            << " and its efficiency " << efficiencyDict_.get<word>("efficiency")
            << ", except where frequencyCoeffs or efficiencyCoeffs gives "
            << "one." << nl
            << "    Give C1 in the sub-dictionary of the model it belongs to."
            << nl << endl;
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernels::coalescence::
~coalescence()
{}


// * * * * * * * * * * * * * Public Member Functions * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::aggregationKernels::coalescence::
preUpdate()
{
    frequency_->preUpdate();
    efficiency_->preUpdate();

    if (!frequency_->requiresUpdate() && !efficiency_->requiresUpdate())
    {
        return;
    }

    const fluidThermo& thermo =
        mesh_.lookupObject<fluidThermo>
        (
            IOobject::groupName
            (
                basicThermo::dictName,
                continuousPhase_
            )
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

    frequency_->update(thermo, turb);
    efficiency_->update(thermo, turb);
}

Foam::scalar
Foam::populationBalanceSubModels::aggregationKernels::coalescence::Ka
(
    const scalar& d1,
    const scalar& d2,
    const vector& Ur,
    const label celli,
    const label environment
) const
{
    return
        Ca_.value()*frequency_->omega(d1, d2, Ur, celli)
       *efficiency_->Pc(d1, d2, Ur, celli);
}


// ************************************************************************* //
