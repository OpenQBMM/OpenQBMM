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
    Foam::interfacialTransfer::heatTransferModels::twoResistance

Description
    Heat transfer through the two sides of the interface in series, the
    phase around the node (outer) and the inside of the bubble or drop
    (inner):

    \f[
        \frac{1}{H} = \frac{1}{H_{outer}} + \frac{1}{H_{inner}}
    \f]

    Each side is a heat transfer model of its own, whose side is set by its
    sub-dictionary whatever its side entry says.

Usage
    \verbatim
    heatTransfer
    (
        (air in water)
        {
            type            twoResistance;

            outer
            {
                type        RanzMarshall;
            }

            inner
            {
                type        constantNusselt;
                Nu          6.58;
            }
        }
    );
    \endverbatim

SourceFiles
    twoResistance.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransfertwoResistanceHeatTransfer_H
#define interfacialTransfertwoResistanceHeatTransfer_H

#include "heatTransferModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace heatTransferModels
{

/*---------------------------------------------------------------------------*\
                       Class twoResistance Declaration
\*---------------------------------------------------------------------------*/

class twoResistance
:
    public heatTransferModel
{
    // Private data

        //- The model of the phase around the node
        autoPtr<heatTransferModel> outer_;

        //- The model of the inside of the node
        autoPtr<heatTransferModel> inner_;


    // Private Member Functions

        //- The dictionary of a side, with its side set
        static dictionary sideDict
        (
            const dictionary& dict,
            const word& name,
            const word& side
        );


public:

    //- Runtime type information
    TypeName("twoResistance");


    // Constructors

        //- Construct from the dictionary of the model
        twoResistance
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    //- Destructor
    virtual ~twoResistance();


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
