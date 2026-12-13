/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2018 OpenFOAM Foundation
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

#include "Burns.H"
#include "blendedInterfacialModel.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace turbulentDispersionModels
{
    defineTypeNameAndDebug(Burns, 0);
    addToRunTimeSelectionTable
    (
        turbulentDispersionModel,
        Burns,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::turbulentDispersionModels::Burns::Burns
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    turbulentDispersionModel(dict, pair),
    Ctd_(dimensionedScalar::getOrDefault("Ctd", dict, dimless, 1)),
    Sct_(dimensionedScalar::getOrDefault("Sct", dict, dimless, 0.9)),
    residualAlpha_
    (
        dimensionedScalar::getOrDefault("residualAlpha", dict, dimless, 0.01)
    ),
    drag_()
{
    const word key(pairKey(pair.phase1(), pair.relation(), pair.phase2()));

    const HashTable<dictionary> drags
    (
        readPairDicts(pair.phaseProperties(), "drag")
    );

    if (!drags.found(key))
    {
        FatalIOErrorInFunction(dict)
            << "The dispersion of Burns of (" << key << ") is built on the "
            << "drag of the same pair, which the drag list does not have."
            << nl << exit(FatalIOError);
    }

    drag_ = dragModel::New(drags[key], pair);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::turbulentDispersionModels::Burns::~Burns()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::turbulentDispersionModels::Burns::K
(
    const orderedPair& pair
) const
{
    const phaseState& d = pair.dispersed();
    const phaseState& c = pair.continuous();

    return
        Ctd_*drag_->K(pair)*c.nut()/Sct_
       *(
            1/max(d.phaseAlpha(), residualAlpha_)
          + 1/max(c.phaseAlpha(), residualAlpha_)
        );
}


// ************************************************************************* //
