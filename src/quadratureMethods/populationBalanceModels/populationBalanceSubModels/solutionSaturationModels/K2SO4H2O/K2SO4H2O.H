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

Class
    Foam::solutionSaturationModels::K2SO4H2O

Description
    Solubility of potassium sulfate in water, in grams per kilogram of water,

    \f[
        1000 w_\mathrm{sat} = A + B T + C T^2,
    \f]

    with T in K. The coefficients A, B and C can be given in the dictionary;
    by default they are -688.302247, 3.59000071 and -0.00294146913, those of
    the molality of Krumgalz (2018) with the molar mass of 174.26 g/mol.

    The density of the solution is the entry rhoSolution
    (solventSolubility).

    Reference
    \verbatim
        "Temperature dependence of mineral solubility in water. Part 3.
        Alkaline and alkaline earth sulfates"
        B S Krumgalz
        Journal of Physical and Chemical Reference Data
        Volume 47, 023101, 2018
    \endverbatim

SourceFiles
    K2SO4H2O.C

\*---------------------------------------------------------------------------*/

#ifndef solutionSaturationModels_K2SO4H2O_H
#define solutionSaturationModels_K2SO4H2O_H

#include "solventSolubility.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solutionSaturationModels
{

/*---------------------------------------------------------------------------*\
                          Class K2SO4H2O Declaration
\*---------------------------------------------------------------------------*/

class K2SO4H2O
:
    public solventSolubility
{
    // Private data

        //- Coefficients of the polynomial in the temperature
        const scalar A_;
        const scalar B_;
        const scalar C_;


protected:

    // Protected Member Functions

        //- Mass of solute per mass of solvent at saturation at the
        //  temperature T [K]
        virtual scalar wSat(const scalar T) const;


public:

    //- Runtime type information
    TypeName("K2SO4H2O");


    // Constructors

        //- Construct from the dictionary of the model
        K2SO4H2O(const dictionary& dict);


    //- Destructor
    virtual ~K2SO4H2O() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solutionSaturationModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
