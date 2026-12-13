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
    Foam::interfacialTransfer::aspectRatioModel

Description
    Base class of the aspect ratio E of the bubbles of a node in the phase
    around it, the ratio of the vertical to the horizontal axis of a
    bubble, for the forces on deformed bubbles. A model is selected per
    pair from the aspectRatio list of the phase properties; a pair without
    an entry has E = 1.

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
    aspectRatioModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferAspectRatioModel_H
#define interfacialTransferAspectRatioModel_H

#include "phaseState.H"
#include "pairInfo.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                     Class aspectRatioModel Declaration
\*---------------------------------------------------------------------------*/

class aspectRatioModel
{
protected:

    // Protected data


public:

    //- The field the model gives
    typedef volScalarField fieldType;

    //- Runtime type information
    TypeName("aspectRatioModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            aspectRatioModel,
            dictionary,
            (
                const dictionary& dict,
                const pairInfo& pair
            ),
            (dict, pair)
        );


    // Static data members

        //- Dimensions of what the model gives
        static const dimensionSet dimK;


    // Constructors

        //- Construct from the dictionary of the model and its pair
        aspectRatioModel(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~aspectRatioModel();


    // Selectors

        //- Select from the dictionary of the model and its pair
        static autoPtr<aspectRatioModel> New
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    // Member Functions

        //- The aspect ratio of the dispersed node of the pair
        virtual tmp<volScalarField> E(const orderedPair& pair) const = 0;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
