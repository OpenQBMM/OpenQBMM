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
    Foam::interfacialTransfer::aspectRatioModels::nearWallAspectRatio

Description
    Aspect ratio of a bubble that rounds near a wall:

    \f[
        E = \max\left(1 - C \frac{y}{d}, E_0\right)
    \f]

    E is 1 at the wall and E0 farther than (1 - E0)/C diameters from it.
    Ray et al. use it in Tomiyama's lift, with E0 = 0.65 and C = 0.35, so
    that the lift within a diameter of the wall is that of a rounder
    bubble.

    \vartable
        y       | Distance to the nearest wall [m]
        d       | Diameter of the bubble [m]
        E_0     | Aspect ratio away from the wall, in (0, 1] [-]
        C       | Rate of rounding per diameter of distance [-]
    \endvartable

    Reference
    \verbatim
        "Comparison of velocity PDFs obtained from experiments and
        simulations of a pilot-scale bubble column"
        M Ray, M Obligado, R O Fox, A Cartellier, A Passalacqua
        International Journal of Multiphase Flow, submitted
    \endverbatim

Usage
    \verbatim
    aspectRatio
    (
        (air in water)
        {
            type    nearWall;
            E0      0.65;
            C       0.35;
        }
    );
    \endverbatim

    \table
        Property | Description                        | Required | Default
        E0       | Aspect ratio away from the wall    | yes      |
        C        | Rate of rounding per diameter      | no       | 0.35
    \endtable

SourceFiles
    nearWallAspectRatio.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferNearWallAspectRatio_H
#define interfacialTransferNearWallAspectRatio_H

#include "aspectRatioModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace aspectRatioModels
{

/*---------------------------------------------------------------------------*\
                      Class nearWallAspectRatio Declaration
\*---------------------------------------------------------------------------*/

class nearWallAspectRatio
:
    public aspectRatioModel
{
    // Private data

        //- The aspect ratio away from the wall
        const dimensionedScalar E0_;

        //- The rate of rounding with the distance to the wall in diameters
        const dimensionedScalar C_;


public:

    //- Runtime type information
    TypeName("nearWall");


    // Constructors

        //- Construct from the dictionary of the model and its pair
        nearWallAspectRatio(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~nearWallAspectRatio();


    // Member Functions

        //- The aspect ratio of the dispersed node of the pair
        virtual tmp<volScalarField> E(const orderedPair& pair) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace aspectRatioModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
