/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2018 OpenFOAM Foundation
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
    Foam::interfacialTransfer::massTransferModels::Frossling

Description
    Convective mass transfer in the phase around a sphere after Frossling
    (1938), in the form of the multiphase solvers of OpenFOAM:

    \f[
        Sh = 2 + 0.552 Re^{1/2} Sc^{1/3},
        \qquad
        k_L = \frac{Sh\, D_c}{d}
    \f]

    The model gives the coefficient of the continuous side only.

    \vartable
        Re      | Reynolds number, \f$ \vert U_d - U_c \vert d/\nu_c \f$ [-]
        Sc      | Schmidt number, \f$ \nu_c/D_c \f$ [-]
        D_c     | Diffusivity of the species in the phase around the node [m2/s]
        d       | Diameter of the node [m]
    \endvartable

    Reference
    \verbatim
        "Uber die Verdunstung fallender Tropfen"
        N Frossling
        Gerlands Beitrage zur Geophysik
        Volume 52, Pages 170-216, 1938
    \endverbatim

Usage
    \verbatim
    massTransfer
    (
        (air in water)
        {
            type            Frossling;
        }
    );
    \endverbatim

SourceFiles
    Frossling.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferFrosslingMassTransfer_H
#define interfacialTransferFrosslingMassTransfer_H

#include "massTransferModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace massTransferModels
{

/*---------------------------------------------------------------------------*\
                         Class Frossling Declaration
\*---------------------------------------------------------------------------*/

class Frossling
:
    public massTransferModel
{
public:

    //- Runtime type information
    TypeName("Frossling");


    // Constructors

        //- Construct from the dictionary of the model
        Frossling
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    //- Destructor
    virtual ~Frossling();


    // Member Functions

        //- Coefficient of the side of the liquid per unit area of the
        //  interface
        virtual tmp<volScalarField> kL(const orderedPair& pair) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace massTransferModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
