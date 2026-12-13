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
    Foam::interfacialTransfer::blendingMethods::noBlending

Description
    No blending, selected as none: the phase named continuous is continuous
    everywhere, and the models in which the other phase is dispersed apply
    alone.

Usage
    \verbatim
    blending
    {
        default
        {
            type            none;
            continuousPhase water;
        }
    }
    \endverbatim

SourceFiles
    noBlending.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferNoBlending_H
#define interfacialTransferNoBlending_H

#include "blendingMethod.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace blendingMethods
{

/*---------------------------------------------------------------------------*\
                         Class noBlending Declaration
\*---------------------------------------------------------------------------*/

class noBlending
:
    public blendingMethod
{
    // Private data

        //- Name of the phase that is continuous
        const word continuousPhase_;


public:

    //- Runtime type information
    TypeName("none");


    // Constructors

        //- Construct from the dictionary of the method and the names of
        //  the phases
        noBlending(const dictionary& dict, const wordList& phaseNames);


    //- Destructor
    virtual ~noBlending();


    // Member Functions

        //- One unless phase 2 is the continuous one
        virtual tmp<volScalarField> f1
        (
            const phaseState& phase1,
            const phaseState& phase2
        ) const;

        //- One if phase 1 is the continuous one
        virtual tmp<volScalarField> f2
        (
            const phaseState& phase1,
            const phaseState& phase2
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace blendingMethods
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
