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
    Foam::interfacialTransfer::massTransferModels::constantSherwood

Description
    Constant Sherwood number of the side of the interface the dictionary
    names, on the diameter of the node and the diffusivity of that side:

    \f[
        k_L = \frac{Sh\, D}{d}
    \f]

    Inside a drop, the Sherwood number of the developed diffusion is
    \f$2 \pi^2/3 = 6.58\f$, as for the heat; around a sphere at rest it is
    2.

    \vartable
        Sh      | Sherwood number [-]
        D       | Diffusivity of the species in the side [m2/s]
        d       | Diameter of the node [m]
    \endvartable

Usage
    \verbatim
    massTransfer
    (
        (water in air)
        {
            type            constantSherwood;
            side            dispersed;
            Sh              6.58;
        }
    );
    \endverbatim

    \table
        Property | Description                          | Required | Default
        Sh       | Sherwood number                      | yes      |
        side     | continuous or dispersed              | no       | continuous
    \endtable

SourceFiles
    constantSherwood.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferconstantSherwoodMassTransfer_H
#define interfacialTransferconstantSherwoodMassTransfer_H

#include "massTransferModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace massTransferModels
{

/*---------------------------------------------------------------------------*\
                      Class constantSherwood Declaration
\*---------------------------------------------------------------------------*/

class constantSherwood
:
    public massTransferModel
{
    // Private data

        //- The Sherwood number
        const dimensionedScalar Sh_;


public:

    //- Runtime type information
    TypeName("constantSherwood");


    // Constructors

        //- Construct from the dictionary of the model
        constantSherwood
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    //- Destructor
    virtual ~constantSherwood();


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
