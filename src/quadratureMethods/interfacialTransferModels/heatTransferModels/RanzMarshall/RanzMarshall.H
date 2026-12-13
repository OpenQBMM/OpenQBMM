/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2018 OpenFOAM Foundation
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
    Foam::interfacialTransfer::heatTransferModels::RanzMarshall

Description
    Convective heat transfer in the phase around a sphere, after Ranz and
    Marshall (1952):

    \f[
        Nu = 2 + 0.6 Re^{1/2} Pr^{1/3},
        \qquad
        H = \frac{Nu\, \kappa_c}{d}
    \f]

    The model gives the coefficient of the continuous side of the interface
    only.

    \vartable
        Re      | Reynolds number, \f$ \vert U_d - U_c \vert d/\nu_c \f$ [-]
        Pr      | Prandtl number, \f$ C_{p,c} \rho_c \nu_c/\kappa_c \f$ [-]
        \kappa_c | Thermal conductivity of the phase around the node [W/m/K]
        d       | Diameter of the node [m]
    \endvartable

    Reference
    \verbatim
        "Evaporation from drops"
        W E Ranz, W R Marshall
        Chemical Engineering Progress
        Volume 48, Pages 141-146 and 173-180, 1952
    \endverbatim

Usage
    \verbatim
    heatTransfer
    (
        (air in water)
        {
            type            RanzMarshall;
        }
    );
    \endverbatim

SourceFiles
    RanzMarshall.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferRanzMarshallHeatTransfer_H
#define interfacialTransferRanzMarshallHeatTransfer_H

#include "heatTransferModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace heatTransferModels
{

/*---------------------------------------------------------------------------*\
                        Class RanzMarshall Declaration
\*---------------------------------------------------------------------------*/

class RanzMarshall
:
    public heatTransferModel
{
public:

    //- Runtime type information
    TypeName("RanzMarshall");


    // Constructors

        //- Construct from the dictionary of the model
        RanzMarshall
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    //- Destructor
    virtual ~RanzMarshall();


    // Member Functions

        //- Coefficient of the interface per unit of its area
        virtual tmp<volScalarField> H(const orderedPair& pair) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace heatTransferModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
