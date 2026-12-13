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

Class
    Foam::interfacialTransfer::enhancementModel

Description
    Base class of the enhancement of the absorption of a gas species by a
    reaction with a reactant of the liquid fast enough to take place in the
    liquid film, as carbon dioxide with hydroxide ions. The mass transfer
    coefficient is multiplied by a factor E of the Hatta number:

    \f[
        Ha = \frac{(k_2 c_B D)^{1/2}}{k_L},
        \qquad
        k_2 = A \exp\left(-\frac{T_a}{T}\right)
    \f]

    with \f$c_B = \rho_L Y_B/W_B\f$ the concentration of the reactant, D
    the diffusivity of the species in the liquid and \f$k_L\f$ the
    liquid-side coefficient. The reaction is of first order in the species
    and of pseudo-first order in the reactant, whose concentration in the
    film is that of the bulk. The absorbed species enters the liquid, whose
    chemistry turns it into the products. For carbon dioxide with hydroxide
    ions, Pohorecki and Moniuk (1988) give A = 7.8524e11 m^3/kmol/s and
    Ta = 5484.76 K.

    Reference
    \verbatim
        "Kinetics of reaction between carbon dioxide and hydroxyl ions in
        aqueous electrolyte solutions"
        R Pohorecki, W Moniuk
        Chemical Engineering Science
        Volume 43, Pages 1677-1684, 1988
    \endverbatim

Usage
    \verbatim
    enhancement
    {
        CO2
        {
            type            surfaceRenewal;     // or filmTheory
            reactant        OH;
            A               7.8524e11;
            Ta              5484.76;
        }
    }
    \endverbatim

    \table
        Property | Description                          | Required | Default
        reactant | Reactant species of the liquid       | yes      |
        A        | Pre-exponential factor [m^3/kmol/s]  | yes      |
        Ta       | Activation temperature [K]           | no       | 0
    \endtable

SourceFiles
    enhancementModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferEnhancementModel_H
#define interfacialTransferEnhancementModel_H

#include "dictionary.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                      Class enhancementModel Declaration
\*---------------------------------------------------------------------------*/

class enhancementModel
{
    // Private data

        //- The reactant of the liquid
        const word reactant_;

        //- Pre-exponential factor of the rate constant [m^3/kmol/s]
        const scalar A_;

        //- Activation temperature of the rate constant [K]
        const scalar Ta_;


public:

    //- Runtime type information
    TypeName("enhancementModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            enhancementModel,
            dictionary,
            (
                const dictionary& dict
            ),
            (dict)
        );


    // Constructors

        //- Construct from the dictionary of the model
        enhancementModel(const dictionary& dict);


    //- Destructor
    virtual ~enhancementModel();


    // Selectors

        //- Select from the dictionary of the model
        static autoPtr<enhancementModel> New(const dictionary& dict);


    // Member Functions

        //- The reactant of the liquid
        const word& reactant() const
        {
            return reactant_;
        }

        //- Rate constant at the temperature T [m^3/kmol/s]
        scalar k2(const scalar T) const
        {
            return A_*Foam::exp(-Ta_/T);
        }

        //- Hatta number of the rate constant k2, the concentration cB of the
        //  reactant, the diffusivity D and the coefficient kL; zero at kL 0
        static scalar Hatta
        (
            const scalar k2,
            const scalar cB,
            const scalar D,
            const scalar kL
        );

        //- The enhancement factor of a Hatta number
        virtual scalar E(const scalar Ha) const = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
