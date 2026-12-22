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
    Foam::solutionSaturationModels::LlysineH2O

Description
    Solubility of L-lysine in water, in grams per kilogram of water,

    \f[
        1000 w_\mathrm{sat} = A + B T + C T^2,
    \f]

    with T in K. The coefficients A, B and C can be given in the dictionary;
    by default they are 3041.7992, -30.1725 and 0.0750, a fit of the
    tabulated values of 40, 63, 96 and 131 g in 100 mL of water at 0, 20, 40
    and 60 degrees Celsius, with 1 kg of water per litre. Between 38.5 and 43
    degrees Celsius the fit is 11 to 12% above the solubility of Wu et al.
    (2017).

    The density of the solution is the entry rhoSolution
    (solventSolubility).

    Reference
    \verbatim
        "Batch cooling crystallization in non-isothermal Taylor vortex flow:
        Effective method for controlling crystal size distribution"
        Z Wu, D H Kim, W-S Kim
        Crystal Growth & Design
        Volume 17, Pages 28-36, 2017
    \endverbatim

SourceFiles
    LlysineH2O.C

\*---------------------------------------------------------------------------*/

#ifndef solutionSaturationModels_LlysineH2O_H
#define solutionSaturationModels_LlysineH2O_H

#include "solventSolubility.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solutionSaturationModels
{

/*---------------------------------------------------------------------------*\
                         Class LlysineH2O Declaration
\*---------------------------------------------------------------------------*/

class LlysineH2O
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
    TypeName("LlysineH2O");


    // Constructors

        //- Construct from the dictionary of the model
        LlysineH2O(const dictionary& dict);


    //- Destructor
    virtual ~LlysineH2O() = default;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace solutionSaturationModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
