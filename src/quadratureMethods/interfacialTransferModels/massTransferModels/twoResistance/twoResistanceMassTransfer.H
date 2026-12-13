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
    Foam::interfacialTransfer::massTransferModels::twoResistance

Description
    Mass transfer through the two sides of the interface in series, the
    phase around the node (outer) and the inside of the bubble or drop
    (inner). One side is the liquid, the side the dictionary names
    (continuous for a bubble, dispersed for a drop), the other the gas. For
    a species of solubility \f$k = c_L/c_G\f$ at the interface,

    \f[
        \frac{1}{K} = \frac{1}{E K_L} + \frac{k}{K_G}
    \f]

    with \f$K_L\f$ and \f$K_G\f$ the coefficients of the liquid and gas
    sides, each \f$6 k/d\f$ on the area of the node, and E the enhancement
    of the transfer by a reaction in the liquid film. The gas side matters
    for soluble gases, of large k.

    Each side is a one-side model, whose side is set by its sub-dictionary
    whatever its side entry says. The Hatta number of an enhancement is
    taken on the k_L of the liquid model.

    Inside a bubble, the Sherwood number is \f$2 \pi^2/3 = 6.58\f$ in a
    rigid sphere and 17.9 in a circulating one (Kronig and Brink).

Usage
    \verbatim
    massTransfer
    (
        (air in water)
        {
            type            twoResistance;

            outer
            {
                type        Higbie;
            }

            inner
            {
                type        constantSherwood;
                Sh          17.9;
            }
        }
    );
    \endverbatim

    \table
        Property | Description                          | Required | Default
        side     | Side of the liquid                   | no       | continuous
        outer    | Model of the phase around the node   | yes      |
        inner    | Model of the inside of the node      | yes      |
    \endtable

SourceFiles
    twoResistanceMassTransfer.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransfertwoResistanceMassTransfer_H
#define interfacialTransfertwoResistanceMassTransfer_H

#include "massTransferModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace massTransferModels
{

/*---------------------------------------------------------------------------*\
                       Class twoResistance Declaration
\*---------------------------------------------------------------------------*/

class twoResistance
:
    public massTransferModel
{
    // Private data

        //- The model of the phase around the node
        autoPtr<massTransferModel> outer_;

        //- The model of the inside of the node
        autoPtr<massTransferModel> inner_;


    // Private Member Functions

        //- The dictionary of a side, with its side set
        static dictionary sideDict
        (
            const dictionary& dict,
            const word& name,
            const word& side
        );

        //- The model of the liquid side
        const massTransferModel& liquid() const;

        //- The model of the gas side
        const massTransferModel& gas() const;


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
    virtual ~twoResistance() = default;


    // Member Functions

        //- Coefficient of the liquid side per unit area [m/s]
        virtual tmp<volScalarField> kL(const orderedPair& pair) const;

        //- Coefficient of the dispersed node, the two sides in series for a
        //  species of solubility k enhanced by E
        virtual tmp<volScalarField> K
        (
            const orderedPair& pair,
            const volScalarField& k,
            const volScalarField& E
        ) const;

        //- Coefficient of the dispersed node, liquid side
        using massTransferModel::K;

        //- The model gives the resistance of the gas side
        virtual bool gasSide() const
        {
            return true;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace massTransferModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
