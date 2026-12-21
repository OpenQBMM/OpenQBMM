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
    Foam::solutionSaturationModels::KDPH2O

Description
    Solubility of potassium dihydrogen phosphate (KDP) in water, from the
    mass of KDP per unit mass of water of Majumder and Nagy (2013),

    \f[
        w = 9.3027 \times 10^{-5} T_C^2 - 9.7629 \times 10^{-5} T_C + 0.2087,
    \f]

    with T_C in degrees Celsius.

    The concentration at saturation is that of the solution,

    \f[
        C_\mathrm{sat} = \rho \frac{w}{1 + w},
    \f]

    with \f$\rho\f$ the density of the saturated solution, the entry
    rhoSolution, taken as constant.

    Reference
    \verbatim
        "Prediction and control of crystal shape distribution in the presence
        of crystal growth modifiers"
        A Majumder, Z K Nagy
        Chemical Engineering Science 101, 593-602, 2013
    \endverbatim

SourceFiles
    KDPH2O.C

\*---------------------------------------------------------------------------*/

#ifndef solutionSaturationModels_KDPH2O_H
#define solutionSaturationModels_KDPH2O_H

#include "solutionSaturationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace solutionSaturationModels
{

/*---------------------------------------------------------------------------*\
                           Class KDPH2O Declaration
\*---------------------------------------------------------------------------*/

class KDPH2O
:
    public solutionSaturationModel
{
    // Private data

        //- Density of the saturated solution
        const dimensionedScalar rhoSolution_;



public:

    //- Runtime type information
    TypeName("KDPH2O");


    // Constructors

        //- Construct from the dictionary of the model
        KDPH2O(const dictionary& dict);


    //- Destructor
    virtual ~KDPH2O() = default;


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
