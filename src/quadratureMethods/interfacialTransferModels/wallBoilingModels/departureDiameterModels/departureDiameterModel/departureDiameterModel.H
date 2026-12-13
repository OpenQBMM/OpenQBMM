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
    Foam::interfacialTransfer::departureDiameterModel

Description
    Base class of the diameter of a bubble when it leaves the nucleation
    site of a heated wall, for wall boiling. A model gives the departure
    diameter [m] from the subcooling of the liquid next to the wall,
    \f$T_{sat} - T_L\f$, and the properties of the two phases.

Usage
    \verbatim
    departureDiameter
    {
        type            TolubinskiKostanchuk;
        ...
    }
    \endverbatim

SourceFiles
    departureDiameterModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransfer_departureDiameterModel_H
#define interfacialTransfer_departureDiameterModel_H

#include "dictionary.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                   Class departureDiameterModel Declaration                  
\*---------------------------------------------------------------------------*/

class departureDiameterModel
{
public:

    //- Runtime type information
    TypeName("departureDiameterModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            departureDiameterModel,
            dictionary,
            (
                const dictionary& dict
            ),
            (dict)
        );


    // Constructors

        //- Construct from the dictionary of the model
        departureDiameterModel(const dictionary& dict);


    //- Destructor
    virtual ~departureDiameterModel();


    // Selectors

        //- Select from the dictionary of the model
        static autoPtr<departureDiameterModel> New(const dictionary& dict);


    // Member Functions

        //- Departure diameter [m] at the saturation temperature Tsat and
        //  the temperature TL of the liquid next to the wall [K], with the
        //  densities, surface tension [N/m] and gravity [m/s^2]
        virtual scalar d
        (
            const scalar Tsat,
            const scalar TL,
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
