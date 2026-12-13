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
    Foam::interfacialTransfer::swarmCorrection

Description
    Base class of the correction of the drag of a node for the other
    bubbles around it, as a factor Cs of the drag of an isolated bubble.
    A model is selected by the swarmCorrection sub-dictionary of a drag
    model.

Usage
    \verbatim
    swarmCorrection
    {
        type        none;
    }
    \endverbatim

SourceFiles
    swarmCorrection.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferSwarmCorrection_H
#define interfacialTransferSwarmCorrection_H

#include "phaseState.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                      Class swarmCorrection Declaration
\*---------------------------------------------------------------------------*/

class swarmCorrection
{
public:

    //- Runtime type information
    TypeName("swarmCorrection");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            swarmCorrection,
            dictionary,
            (
                const dictionary& dict
            ),
            (dict)
        );


    // Constructors

        //- Construct from the dictionary of the correction
        swarmCorrection(const dictionary& dict);


    //- Destructor
    virtual ~swarmCorrection();


    // Selectors

        //- Select from the dictionary of the correction
        static autoPtr<swarmCorrection> New(const dictionary& dict);


    // Member Functions

        //- The factor of the drag of the dispersed node of the pair
        virtual tmp<volScalarField> Cs(const orderedPair& pair) const = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
