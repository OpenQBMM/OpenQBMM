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
        1000 w = A + B T + C T^2,
    \f]

    with T in K. The coefficients A, B and C can be given in the dictionary;
    by default they are -688.302247, 3.59000071 and -0.00294146913, within
    1% of the tabulated solubility from 0 to 80 degrees Celsius.

    The concentration at saturation is that of the solution,

    \f[
        C_\mathrm{sat} = \rho \frac{w}{1 + w},
    \f]

    with \f$\rho\f$ the density of the saturated solution, the entry
    rhoSolution, taken as constant.

SourceFiles
    K2SO4H2O.C

\*---------------------------------------------------------------------------*/

#ifndef solutionSaturationModels_K2SO4H2O_H
#define solutionSaturationModels_K2SO4H2O_H

#include "solutionSaturationModel.H"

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
    public solutionSaturationModel
{
    // Private data

        //- Coefficients of the polynomial in the temperature
        const scalar A_;
        const scalar B_;
        const scalar C_;

        //- Density of the saturated solution
        const dimensionedScalar rhoSolution_;



public:

    //- Runtime type information
    TypeName("K2SO4H2O");


    // Constructors

        //- Construct from the dictionary of the model
        K2SO4H2O(const dictionary& dict);


    //- Destructor
    virtual ~K2SO4H2O() = default;


    // Member Functions

        //- Concentration at saturation [kg/m^3] at the temperature T [K]
        virtual scalar Csat(const scalar T) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solutionSaturationModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
