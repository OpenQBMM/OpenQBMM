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
    Foam::interfacialTransfer::heatTransferModels::segregated

Description
    Heat transfer where neither phase is dispersed: the two phases are
    segregated by an interface the cells do not resolve, as the surface of
    a liquid under a gas. The interfacial area per unit volume is
    \f$|\nabla \alpha_c|\f$, shared among the nodes by their share of
    their phase:

    \f[
        K = \frac{\alpha_d}{\max(\alpha_{p,d}, \alpha_{r,d})}
            H |\nabla \alpha_c|
    \f]

    with H a given coefficient of the interface, its two sides in series.
    The blending gives the model its weight f1 - f2, where neither phase is
    dispersed; thresholds that leave no such band give it none.

    \vartable
        \alpha_d     | Volume fraction of the node [-]
        \alpha_{p,d} | Volume fraction of the phase of the node [-]
        \alpha_{r,d} | Residual volume fraction of that phase [-]
        \alpha_c     | Volume fraction of the phase around the node [-]
        H            | Coefficient of the interface [W/m2/K]
    \endvartable

Usage
    \verbatim
    heatTransfer
    (
        (gas and water)
        {
            type            segregated;
            H               1000;
        }
    );
    \endverbatim

SourceFiles
    segregatedHeatTransfer.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferSegregatedHeatTransfer_H
#define interfacialTransferSegregatedHeatTransfer_H

#include "heatTransferModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace heatTransferModels
{

/*---------------------------------------------------------------------------*\
                          Class segregated Declaration
\*---------------------------------------------------------------------------*/

class segregated
:
    public heatTransferModel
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
        virtual tmp<volScalarField> H(const orderedPair& pair) const;

        //- The coefficient of the node on the area of the interface the
        //  gradient of the volume fraction of the phase around it gives
        virtual tmp<volScalarField> K(const orderedPair& pair) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace heatTransferModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
