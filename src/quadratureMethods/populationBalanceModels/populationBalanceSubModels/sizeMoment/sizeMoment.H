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

InNamespace
    Foam::populationBalanceSubModels

Description
    The moment of an order in the size alone, for the laws that depend on the
    population as a whole.

    It is the field the entry m0Name, m1Name, m2Name or m3Name of the
    dictionary of the law names. Without the entry it is that of the
    population of name populationBalance, moment.2.populationBalance or, with
    other coordinates, moment.2_0.populationBalance and so on.

SourceFiles
    sizeMoment.C

\*---------------------------------------------------------------------------*/

#ifndef sizeMoment_H
#define sizeMoment_H

#include "dictionary.H"
#include "volFields.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{

//- The moment of the given order in the size alone
const volScalarField& sizeMoment
(
    const dictionary& dict,
    const fvMesh& mesh,
    const label order
);

} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
