/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2018 OpenFOAM Foundation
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
    Foam::interfacialTransfer::aspectRatioModels::constantAspectRatio

Description
    Constant aspect ratio E0 of the bubbles of a pair.

Usage
    \verbatim
    aspectRatio
    (
        (air in water)
        {
            type    constant;
            E0      1.0;
        }
    );
    \endverbatim

SourceFiles
    constantAspectRatio.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferConstantAspectRatio_H
#define interfacialTransferConstantAspectRatio_H

#include "aspectRatioModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace aspectRatioModels
{

/*---------------------------------------------------------------------------*\
                        Class constantAspectRatio Declaration
\*---------------------------------------------------------------------------*/

class constantAspectRatio
:
    public aspectRatioModel
{
    // Private data

        //- The aspect ratio
        const dimensionedScalar E0_;


public:

    //- Runtime type information
    TypeName("constant");


    // Constructors

        //- Construct from the dictionary of the model and its pair
        constantAspectRatio(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~constantAspectRatio();


    // Member Functions

        //- The aspect ratio of the dispersed node of the pair
        virtual tmp<volScalarField> E(const orderedPair& pair) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace aspectRatioModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
