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
    Foam::interfacialTransfer::heatTransferModels::constantNusselt

Description
    Constant Nusselt number of the side of the interface the dictionary
    names, on the diameter of the node and the conductivity of that side:

    \f[
        H = \frac{Nu\, \kappa}{d}
    \f]

    Inside a bubble or a drop, the Nusselt number of the developed
    conduction is \f$2 \pi^2/3 = 6.58\f$ in a sphere without internal
    circulation, as millimetric bubbles in water that is not pure behave,
    and about 17.9 in a sphere with the internal circulation of Hadamard
    and Rybczynski (Kronig and Brink, 1950). Around a sphere at rest it
    is 2.

    \vartable
        Nu      | Nusselt number [-]
        \kappa  | Thermal conductivity of the side [W/m/K]
        d       | Diameter of the node [m]
    \endvartable

    Reference
    \verbatim
        "On the theory of extraction from falling droplets"
        R Kronig, J C Brink
        Applied Scientific Research
        Volume A2, Pages 142-154, 1950
    \endverbatim

Usage
    \verbatim
    inner
    {
        type            constantNusselt;
        Nu              6.58;
        side            dispersed;
    }
    \endverbatim

    \table
        Property | Description                          | Required | Default
        Nu       | Nusselt number, positive             | yes      |
        side     | continuous or dispersed              | no       | continuous
    \endtable

    Within twoResistance, the side is that of the sub-dictionary.

SourceFiles
    constantNusselt.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferconstantNusseltHeatTransfer_H
#define interfacialTransferconstantNusseltHeatTransfer_H

#include "heatTransferModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace heatTransferModels
{

/*---------------------------------------------------------------------------*\
                      Class constantNusselt Declaration
\*---------------------------------------------------------------------------*/

class constantNusselt
:
    public heatTransferModel
{
    // Private data

        //- The Nusselt number
        const dimensionedScalar Nu_;


public:

    //- Runtime type information
    TypeName("constantNusselt");


    // Constructors

        //- Construct from the dictionary of the model
        constantNusselt
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    //- Destructor
    virtual ~constantNusselt();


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
