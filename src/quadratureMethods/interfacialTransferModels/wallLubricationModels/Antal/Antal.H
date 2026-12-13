/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2018 OpenFOAM Foundation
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
    Foam::interfacialTransfer::wallLubricationModels::Antal

Description
    Wall lubrication of a bubble of Antal et al. (1991):

    \f[
        F_i = \max\left(0, \frac{C_{w1}}{d} + \frac{C_{w2}}{y}\right)
            \rho_c |U_r - (U_r \cdot n) n|^2 n
    \f]

    With \f$C_{w1}\f$ negative, the force acts within a distance
    \f$-C_{w2} d/C_{w1}\f$ of the wall, where it pushes the node away from
    it.

    \vartable
        y       | Distance to the nearest wall [m]
        n       | Normal of the nearest wall, pointing into it [-]
        U_r     | Velocity of the node relative to the phase around it [m/s]
        d       | Diameter of the node [m]
        \rho_c  | Density of the phase around the node [kg/m3]
    \endvartable

    Reference
    \verbatim
        "Analysis of phase distribution in fully developed laminar bubbly
        two-phase flow"
        S P Antal, R T Lahey, J E Flaherty
        International Journal of Multiphase Flow
        Volume 17, Issue 5, Pages 635-652, 1991
    \endverbatim

Usage
    \verbatim
    wallLubrication
    (
        (air in water)
        {
            type    Antal;
            Cw1     -0.01;
            Cw2     0.05;
        }
    );
    \endverbatim

    \table
        Property | Description                          | Required | Default
        Cw1      | Coefficient of 1/d, negative         | yes      |
        Cw2      | Coefficient of 1/y                   | yes      |
    \endtable

SourceFiles
    Antal.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferAntal_H
#define interfacialTransferAntal_H

#include "wallLubricationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace wallLubricationModels
{

/*---------------------------------------------------------------------------*\
                        Class Antal Declaration
\*---------------------------------------------------------------------------*/

class Antal
:
    public wallLubricationModel
{
    // Private data

        //- Coefficient of 1/d, negative
        const dimensionedScalar Cw1_;

        //- Coefficient of 1/y
        const dimensionedScalar Cw2_;


public:

    //- Runtime type information
    TypeName("Antal");


    // Constructors

        //- Construct from the dictionary of the model and its pair
        Antal(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~Antal();


    // Member Functions

        //- The force per unit volume of the dispersed node of the pair
        virtual tmp<volVectorField> Fi(const orderedPair& pair) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace wallLubricationModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
