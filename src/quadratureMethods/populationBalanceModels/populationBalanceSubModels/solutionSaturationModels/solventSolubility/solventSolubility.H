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

Class
    Foam::solutionSaturationModels::solventSolubility

Description
    Abstract base class of the solubilities known as the mass w_sat of solute
    per mass of solvent. The concentration at saturation is that of the
    solution,

    \f[
        C_\mathrm{sat} = \rho \frac{w_\mathrm{sat}}{1 + w_\mathrm{sat}},
    \f]

    with \f$\rho\f$ the density of the solution, the entry rhoSolution, taken
    as constant. The supersaturation is that of the mass of solute per mass of
    solvent, the basis of the constants of growth and nucleation published for
    these solutions,

    \f[
        \sigma = \frac{w}{w_\mathrm{sat}} - 1,
        \quad
        w = \frac{C}{\rho - C}.
    \f]

SourceFiles
    solventSolubility.C

\*---------------------------------------------------------------------------*/

#ifndef solutionSaturationModels_solventSolubility_H
#define solutionSaturationModels_solventSolubility_H

#include "solutionSaturationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solutionSaturationModels
{

/*---------------------------------------------------------------------------*\
                      Class solventSolubility Declaration
\*---------------------------------------------------------------------------*/

class solventSolubility
:
    public solutionSaturationModel
{
    // Private data

        //- Density of the solution
        const dimensionedScalar rhoSolution_;


protected:

    // Protected Member Functions

        //- Mass of solute per mass of solvent at saturation at the
        //  temperature T [K]
        virtual scalar wSat(const scalar T) const = 0;


public:

    // Constructors

        //- Construct from the dictionary of the model
        solventSolubility(const dictionary& dict);


    //- Destructor
    virtual ~solventSolubility() = default;


    // Member Functions

        //- Concentration at saturation [kg/m^3] at the temperature T [K]
        virtual scalar Csat(const scalar T) const;

        //- Relative supersaturation, on the mass of solvent, at the
        //  concentration C [-]
        virtual scalar supersaturation
        (
            const scalar C,
            const scalar Csat
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solutionSaturationModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
