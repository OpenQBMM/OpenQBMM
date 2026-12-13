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

#include "pairInfo.H"
#include "blendedInterfacialModel.H"

// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::word Foam::interfacialTransfer::pairInfo::key() const
{
    return pairKey(phase1_, relation_, phase2_);
}


Foam::dictionary Foam::interfacialTransfer::pairInfo::modelDict
(
    const word& force
) const
{
    const HashTable<dictionary> dicts(readPairDicts(phaseProperties_, force));

    return dicts.found(key()) ? dicts[key()] : dictionary();
}


Foam::dimensionedScalar Foam::interfacialTransfer::pairInfo::sigma() const
{
    // The list of pairs and their surface tensions, ((a and b) 0.07)
    if (!phaseProperties_.found("sigma"))
    {
        FatalIOErrorInFunction(phaseProperties_)
            << "No sigma list of the surface tension of the pairs of phases "
            << "is given, which the pair (" << key() << ") needs." << nl
            << exit(FatalIOError);
    }

    ITstream& is = phaseProperties_.lookup("sigma");

    is.readBegin("sigma");

    const word wanted(pairKey(phase1_, "and", phase2_));

    while (true)
    {
        token t(is);

        if (t.isPunctuation(token::END_LIST))
        {
            break;
        }

        const word a(is);
        const word relation(is);
        const word b(is);

        is.readEnd("pair");

        const scalar value(readScalar(is));

        if (pairKey(a, relation, b) == wanted)
        {
            return dimensionedScalar("sigma", dimForce/dimLength, value);
        }
    }

    FatalIOErrorInFunction(phaseProperties_)
        << "The sigma list has no surface tension of (" << wanted << ")."
        << nl << exit(FatalIOError);

    return dimensionedScalar("sigma", dimForce/dimLength, 0);
}


// ************************************************************************* //
