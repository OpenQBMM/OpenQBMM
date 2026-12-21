/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Junjie Li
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

#include "solventSolubility.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solutionSaturationModels::solventSolubility::solventSolubility
(
    const dictionary& dict
)
:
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
Foam::solutionSaturationModels::solventSolubility::Csat(const scalar T) const
{
    const scalar w = wSat(T);

    return rhoSolution_.value()*w/(1 + w);
}


Foam::scalar
Foam::solutionSaturationModels::solventSolubility::supersaturation
(
    const scalar C,
    const scalar Csat
) const
{
    const scalar rho = rhoSolution_.value();

    if (C >= rho)
    {
        FatalErrorInFunction
            << "The concentration of the solute, " << C << " kg/m^3, is not "
            << "below the density of the solution, rhoSolution = " << rho
            << " kg/m^3." << nl
            << exit(FatalError);
    }

    return C*(rho - Csat)/(Csat*(rho - C)) - 1;
}


// ************************************************************************* //
