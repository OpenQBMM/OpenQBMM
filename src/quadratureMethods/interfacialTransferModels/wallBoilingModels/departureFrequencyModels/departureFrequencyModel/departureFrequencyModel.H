/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2016-2018 OpenFOAM Foundation
    Copyright (C) 2020-2021 OpenCFD Ltd.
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
    Foam::interfacialTransfer::departureFrequencyModel

Description
    Base class of the frequency at which bubbles leave a nucleation site of
    a heated wall, for wall boiling. A model gives the departure frequency
    [1/s] from the departure diameter and the properties of the two
    phases.

Usage
    \verbatim
    departureFrequency
    {
        type            Cole;
    }
    \endverbatim

SourceFiles
    departureFrequencyModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransfer_departureFrequencyModel_H
#define interfacialTransfer_departureFrequencyModel_H

#include "dictionary.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                  Class departureFrequencyModel Declaration                  
\*---------------------------------------------------------------------------*/

class departureFrequencyModel
{
public:

    //- Runtime type information
    TypeName("departureFrequencyModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            departureFrequencyModel,
            dictionary,
            (
                const dictionary& dict
            ),
            (dict)
        );


    // Constructors

        //- Construct from the dictionary of the model
        departureFrequencyModel(const dictionary& dict);


    //- Destructor
    virtual ~departureFrequencyModel();


    // Selectors

        //- Select from the dictionary of the model
        static autoPtr<departureFrequencyModel> New(const dictionary& dict);


    // Member Functions

        //- The frequency of departure [1/s] at the departure diameter d
        //  [m], with the densities of the liquid and the vapour [kg/m^3],
        //  the surface tension [N/m] and the gravity [m/s^2]
        virtual scalar f
        (
            const scalar d,
            const scalar rhoL,
            const scalar rhoV,
            const scalar sigma,
            const scalar g
        ) const = 0;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

}
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
