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
    Foam::interfacialTransfer::massTransferModels::segregated

Description
    Mass transfer where neither phase is dispersed: the two phases are
    segregated by an interface the cells do not resolve, as the surface of
    a liquid under a gas. The interfacial area per unit volume is
    \f$|\nabla \alpha_c|\f$, shared among the nodes by their share of
    their phase:

    \f[
        K = \frac{\alpha_d}{\max(\alpha_{p,d}, \alpha_{r,d})}
            k_L |\nabla \alpha_c|
    \f]

    with \f$k_L\f$ a given liquid-side coefficient, of order 1e-5 to 1e-4
    m/s at a stirred or bubbling surface. The gas side is not modelled.
    The blending gives the model its weight f1 - f2, where neither phase is
    dispersed; thresholds that leave no such band give it none.

    \vartable
        \alpha_d     | Volume fraction of the node [-]
        \alpha_{p,d} | Volume fraction of the phase of the node [-]
        \alpha_{r,d} | Residual volume fraction of that phase [-]
        \alpha_c     | Volume fraction of the phase around the node [-]
        k_L          | Liquid-side coefficient of the interface [m/s]
    \endvartable

Usage
    \verbatim
    massTransfer
    (
        (gas and water)
        {
            type            segregated;
            kL              1e-4;
        }
    );
    \endverbatim

SourceFiles
    segregatedMassTransfer.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferSegregatedMassTransfer_H
#define interfacialTransferSegregatedMassTransfer_H

#include "massTransferModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace massTransferModels
{

/*---------------------------------------------------------------------------*\
                          Class segregated Declaration
\*---------------------------------------------------------------------------*/

class segregated
:
    public massTransferModel
{
    // Private data

        //- The coefficient per unit area of the interface
        const dimensionedScalar coeff_;


public:

    //- Runtime type information
    TypeName("segregated");


    // Constructors

        //- Construct from the dictionary of the model
        segregated
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    //- Destructor
    virtual ~segregated();


    // Member Functions

        //- Coefficient per unit area of the interface
        virtual tmp<volScalarField> kL(const orderedPair& pair) const;

        //- The coefficient of the node on the area of the interface the
        //  gradient of the volume fraction of the phase around it gives
        virtual tmp<volScalarField> K(const orderedPair& pair) const;

        using massTransferModel::K;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace massTransferModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
