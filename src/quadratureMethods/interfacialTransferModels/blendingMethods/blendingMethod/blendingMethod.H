/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2018 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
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
    Foam::interfacialTransfer::blendingMethod

Description
    Base class of the weighting of the models of an interface by the volume
    fractions of the two phases. With phase 1 and phase 2 in the order of
    the list of phases, the functions f1 and f2 give the blended
    coefficient

    \f[
        K = K_{1\,and\,2} (f_1 - f_2) + K_{1\,in\,2} (1 - f_1)
          + K_{2\,in\,1} f_2
    \f]

    so that f1 = f2 = 0 where phase 1 is dispersed in phase 2, and
    f1 = f2 = 1 where phase 2 is dispersed in phase 1. Both are functions
    of the volume fractions of the whole phases.

SourceFiles
    blendingMethod.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferBlendingMethod_H
#define interfacialTransferBlendingMethod_H

#include "phaseState.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                       Class blendingMethod Declaration
\*---------------------------------------------------------------------------*/

class blendingMethod
{
public:

    //- Runtime type information
    TypeName("blendingMethod");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            blendingMethod,
            dictionary,
            (
                const dictionary& dict,
                const wordList& phaseNames
            ),
            (dict, phaseNames)
        );


    // Constructors

        //- Construct from the dictionary of the method and the names of
        //  the phases
        blendingMethod(const dictionary& dict);


    //- Destructor
    virtual ~blendingMethod();


    // Selectors

        //- Select from the dictionary of the method
        static autoPtr<blendingMethod> New
        (
            const dictionary& dict,
            const wordList& phaseNames
        );


    // Member Functions

        //- Weight of the models in which phase 1 is dispersed
        virtual tmp<volScalarField> f1
        (
            const phaseState& phase1,
            const phaseState& phase2
        ) const = 0;

        //- Weight of the models in which phase 2 is dispersed
        virtual tmp<volScalarField> f2
        (
            const phaseState& phase1,
            const phaseState& phase2
        ) const = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
