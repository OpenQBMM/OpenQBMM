/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2018 OpenFOAM Foundation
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

#include "Henry.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace interfaceCompositionModels
{
    defineTypeNameAndDebug(Henry, 0);
    addToRunTimeSelectionTable(interfaceCompositionModel, Henry, dictionary);
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::interfaceCompositionModels::Henry::Henry
(
    const dictionary& dict
)
:
    interfaceCompositionModel(dict),
    kRef_(dict.get<scalarList>("k")),
    C_
    (
        dict.getOrDefault<scalarList>
        (
            "C",
            scalarList(species_.size(), Zero)
        )
    ),
    Tref_(dict.getOrDefault<scalar>("Tref", 298.15))
{
    if (kRef_.size() != species_.size() || C_.size() != species_.size())
    {
        FatalIOErrorInFunction(dict)
            << "Henry's law needs one solubility k, and one C where given, "
            << "for every one of the species " << species_ << "." << nl
            << exit(FatalIOError);
    }

    forAll(kRef_, speciei)
    {
        if (kRef_[speciei] <= 0)
        {
            FatalIOErrorInFunction(dict)
                << "The solubility of " << species_[speciei] << " has to be "
                << "positive, not " << kRef_[speciei] << "." << nl
                << exit(FatalIOError);
        }
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::interfaceCompositionModels::Henry::~Henry()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::interfacialTransfer::interfaceCompositionModels::Henry::k
(
    const label speciei,
    const scalar T
) const
{
    return
        kRef_[speciei]*(T/Tref_)
       *Foam::exp(C_[speciei]*(1/T - 1/Tref_));
}


// ************************************************************************* //
