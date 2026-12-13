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
    Foam::interfacialTransfer::virtualMassModels::constantCoefficient

Description
    Constant virtual mass coefficient Cvm, 0.5 for a sphere.

Usage
    \verbatim
    virtualMass
    (
        (air in water)
        {
            type            constantCoefficient;
            Cvm             0.5;
        }
    );
    \endverbatim

SourceFiles
    constantCoefficient.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferConstantCoefficient_H
#define interfacialTransferConstantCoefficient_H

#include "virtualMassModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace virtualMassModels
{

/*---------------------------------------------------------------------------*\
                     Class constantCoefficient Declaration
\*---------------------------------------------------------------------------*/

class constantCoefficient
:
    public virtualMassModel
{
    // Private data

        //- The coefficient
        const dimensionedScalar Cvm_;


public:

    //- Runtime type information
    TypeName("constantCoefficient");


    // Constructors

        //- Construct from the dictionary of the model
        constantCoefficient
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    //- Destructor
    virtual ~constantCoefficient();


    // Member Functions

        //- Virtual mass coefficient
        virtual tmp<volScalarField> Cvm(const orderedPair& pair) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace virtualMassModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
