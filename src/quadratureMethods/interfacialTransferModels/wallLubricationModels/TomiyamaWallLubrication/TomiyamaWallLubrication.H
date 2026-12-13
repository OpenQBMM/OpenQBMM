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
    Foam::interfacialTransfer::wallLubricationModels::TomiyamaWallLubrication

Description
    Wall lubrication of a bubble of Tomiyama (1998) between two walls a
    distance D apart, the diameter of a pipe or the width of a plane
    column:

    \f[
        F_i = C_w(Eo) \frac{d}{2}
            \left(\frac{1}{y^2} - \frac{1}{(D - y)^2}\right)
            \rho_c |U_r - (U_r \cdot n) n|^2 n,
        \qquad
        C_w =
        \left\{ \begin{array}{ll}
            0                          & Eo < 1 \\
            \exp(-0.933 Eo + 0.179)    & 1 \le Eo < 5 \\
            0.00599 Eo - 0.0187        & 5 \le Eo < 33 \\
            0.179                      & Eo \ge 33
        \end{array} \right.
    \f]

    with y the distance to the nearest wall, n its normal pointing into it,
    \f$U_r\f$ the slip of the node, d its diameter, Eo its Eotvos number on
    the surface tension of its pair and \f$\rho_c\f$ the density of the
    phase around it. The force pushes the node away from the nearer wall
    and vanishes midway; Tomiyama's lift is measured with it.

    References
    \verbatim
        "Struggle with computational bubble dynamics"
        A Tomiyama
        Multiphase Science and Technology
        Volume 10, Issue 4, Pages 369-405, 1998

        "Implementation and comparison of correlations for interfacial
        forces in a gas-liquid system within an Euler-Euler framework"
        M Otromke
        PhD Thesis, Karlsruhe Institute of Technology, 2013
    \endverbatim

Usage
    \verbatim
    wallLubrication
    (
        (air in water)
        {
            type    Tomiyama;
            D       0.15;
        }
    );
    \endverbatim

    \table
        Property | Description                          | Required | Default
        D        | Distance between the walls [m]       | yes      |
    \endtable

SourceFiles
    TomiyamaWallLubrication.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferTomiyamaWallLubrication_H
#define interfacialTransferTomiyamaWallLubrication_H

#include "wallLubricationModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace wallLubricationModels
{

/*---------------------------------------------------------------------------*\
                   Class TomiyamaWallLubrication Declaration
\*---------------------------------------------------------------------------*/

class TomiyamaWallLubrication
:
    public wallLubricationModel
{
    // Private data

        //- Surface tension of the pair
        const dimensionedScalar sigma_;

        //- Distance between the walls: the diameter of a pipe, the width
        //  of a plane column
        const dimensionedScalar D_;


public:

    //- Runtime type information
    TypeName("Tomiyama");


    // Constructors

        //- Construct from the dictionary of the model and its pair
        TomiyamaWallLubrication(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~TomiyamaWallLubrication();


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
