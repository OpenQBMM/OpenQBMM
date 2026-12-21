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

#include "sizeMoment.H"

// * * * * * * * * * * * * * * * Global Functions  * * * * * * * * * * * * * //

const Foam::volScalarField& Foam::populationBalanceSubModels::sizeMoment
(
    const dictionary& dict,
    const fvMesh& mesh,
    const label order
)
{
    const word entryName("m" + Foam::name(order) + "Name");

    const word first("moment." + Foam::name(order));
    const word population("populationBalance");

    if (!dict.found(entryName))
    {
        word name(first);

        // A population has few coordinates
        for (label dimi = 1; dimi <= 10; dimi++)
        {
            const volScalarField* momentPtr =
                mesh.cfindObject<volScalarField>
                (
                    IOobject::groupName(name, population)
                );

            if (momentPtr)
            {
                return *momentPtr;
            }

            name += "_0";
        }
    }

    return
        mesh.lookupObject<volScalarField>
        (
            dict.getOrDefault<word>
            (
                entryName,
                IOobject::groupName(first, population)
            )
        );
}


// ************************************************************************* //
