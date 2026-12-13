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

#include "blendedInterfacialModel.H"

// * * * * * * * * * * * * * * * Global Functions  * * * * * * * * * * * * * //

Foam::word Foam::interfacialTransfer::pairKey
(
    const word& phase1,
    const word& relation,
    const word& phase2
)
{
    if (relation == "and")
    {
        return
            phase1 < phase2
          ? phase1 + " and " + phase2
          : phase2 + " and " + phase1;
    }

    return phase1 + " in " + phase2;
}


Foam::HashTable<Foam::dictionary> Foam::interfacialTransfer::readPairDicts
(
    const dictionary& dict,
    const word& keyword
)
{
    HashTable<dictionary> dicts;

    if (!dict.found(keyword))
    {
        return dicts;
    }

    ITstream& is = dict.lookup(keyword);

    is.readBegin("pairList");

    while (true)
    {
        token t(is);

        if (t.isPunctuation(token::END_LIST))
        {
            break;
        }

        if (!t.isPunctuation(token::BEGIN_LIST))
        {
            FatalIOErrorInFunction(dict)
                << "Expected a pair of phases, as (air in water), in the "
                << "list " << keyword << ", found " << t.info() << nl
                << exit(FatalIOError);
        }

        const word phase1(is);
        const word relation(is);
        const word phase2(is);

        is.readEnd("pair");

        if (relation != "in" && relation != "and")
        {
            FatalIOErrorInFunction(dict)
                << "The pair (" << phase1 << ' ' << relation << ' '
                << phase2 << ") of the list " << keyword << " is not of "
                << "the form (a in b) or (a and b)" << nl
                << exit(FatalIOError);
        }

        const dictionary modelDict(is);

        dicts.insert(pairKey(phase1, relation, phase2), modelDict);
    }

    return dicts;
}


// ************************************************************************* //
