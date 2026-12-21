/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2018 OpenFOAM Foundation
    Copyright (C) 2026 Junjie Li
    Copyright (C) 2026 Alberto Passalacqua
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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

#include "K2SO4H2O.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace solutionSaturationModels
{
    defineTypeNameAndDebug(K2SO4H2O, 0);
    addToRunTimeSelectionTable(solutionSaturationModel, K2SO4H2O, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solutionSaturationModels::K2SO4H2O::K2SO4H2O(const dictionary& dict)
:
    A_(dict.getOrDefault<scalar>("A", -688.302247)),
    B_(dict.getOrDefault<scalar>("B", 3.59000071)),
    C_(dict.getOrDefault<scalar>("C", -0.00294146913)),
    rhoSolution_("rhoSolution", dimDensity, dict)
{
    if (rhoSolution_.value() <= 0)
    {
        FatalIOErrorInFunction(dict)
            << "The density rhoSolution has to be positive." << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar
Foam::solutionSaturationModels::K2SO4H2O::Csat(const scalar T) const
{
    const scalar w = 1e-3*(A_ + (B_ + C_*T)*T);

    return rhoSolution_.value()*w/(1 + w);
}


// ************************************************************************* //
