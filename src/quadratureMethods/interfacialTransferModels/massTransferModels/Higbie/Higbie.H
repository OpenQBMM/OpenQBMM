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
    Foam::interfacialTransfer::massTransferModels::Higbie

Description
    Penetration theory of Higbie (1935): the species penetrates the liquid
    around a bubble over the contact time \f$d/|U_d - U_c|\f$ the liquid
    takes to pass it,

    \f[
        k_L = 2 \left(\frac{D_c |U_d - U_c|}{\pi d}\right)^{1/2}
    \f]

    The model gives the coefficient of the continuous side only. A bubble
    at rest has no coefficient: the penetration theory has no limit of
    pure diffusion.

    \vartable
        D_c     | Diffusivity of the species in the phase around the node [m2/s]
        U_d     | Velocity of the node [m/s]
        U_c     | Velocity of the phase around the node [m/s]
        d       | Diameter of the node [m]
    \endvartable

    Reference
    \verbatim
        "The rate of absorption of a pure gas into a still liquid during short
        periods of exposure"
        R Higbie
        Transactions of the American Institute of Chemical Engineers
        Volume 31, Pages 365-389, 1935
    \endverbatim

Usage
    \verbatim
    massTransfer
    (
        (air in water)
        {
            type            Higbie;
        }
    );
    \endverbatim

SourceFiles
    Higbie.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferHigbieMassTransfer_H
#define interfacialTransferHigbieMassTransfer_H

#include "massTransferModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace massTransferModels
{

/*---------------------------------------------------------------------------*\
                           Class Higbie Declaration
\*---------------------------------------------------------------------------*/

class Higbie
:
    public massTransferModel
{
public:

    //- Runtime type information
    TypeName("Higbie");


    // Constructors

        //- Construct from the dictionary of the model
        Higbie
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    //- Destructor
    virtual ~Higbie();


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
