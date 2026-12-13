/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2016-2018 OpenFOAM Foundation
    Copyright (C) 2021 OpenCFD Ltd.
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
    Foam::interfacialTransfer::departureDiameterModels::TolubinskiKostanchuk

Description
    Departure diameter of Tolubinski and Kostanchuk (1970), as in OpenFOAM:

    \f[
        d = \min\left(\max\left(d_{ref}
            \exp\left(-\frac{T_{sat} - T_L}{\Delta T_{ref}}\right),
            d_{min}\right), d_{max}\right)
    \f]

    The subcooled liquid next to the wall condenses the top of a growing
    bubble, which leaves smaller.

    \vartable
        T_{sat}       | Saturation temperature [K]
        T_L           | Temperature of the liquid next to the wall [K]
        d_{ref}       | Reference diameter [m]
        \Delta T_{ref} | Reference subcooling [K]
        d_{min}, d_{max} | Bounds of the diameter [m]
    \endvartable

Usage
    \verbatim
    departureDiameter
    {
        type            TolubinskiKostanchuk;
        dRef            6e-4;
        deltaTRef       45;
        dMin            1e-6;
        dMax            1.4e-3;
    }
    \endverbatim

    \table
        Property  | Description                          | Required | Default
        dRef      | Reference diameter [m]               | no       | 6e-4
        deltaTRef | Reference subcooling [K]             | no       | 45
        dMin      | Smallest diameter [m]                | no       | 1e-6
        dMax      | Largest diameter [m]                 | no       | 1.4e-3
    \endtable

SourceFiles
    TolubinskiKostanchuk.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransfer_TolubinskiKostanchuk_H
#define interfacialTransfer_TolubinskiKostanchuk_H

#include "departureDiameterModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace departureDiameterModels
{

/*---------------------------------------------------------------------------*\
                    Class TolubinskiKostanchuk Declaration                   
\*---------------------------------------------------------------------------*/

class TolubinskiKostanchuk
:
    public departureDiameterModel
{
    // Private data

        //- The diameter at saturation [m]
        scalar dRef_;

        //- The subcooling that lowers it by e [K]
        scalar deltaTRef_;

        //- The smallest diameter [m]
        scalar dMin_;

        //- The largest diameter [m]
        scalar dMax_;


public:

    //- Runtime type information
    TypeName("TolubinskiKostanchuk");


    // Constructors

        //- Construct from the dictionary of the model
        TolubinskiKostanchuk(const dictionary& dict);


    //- Destructor
    virtual ~TolubinskiKostanchuk() = default;


    // Member Functions

        //- The diameter of a bubble when it leaves the wall, from the
        //  subcooling of the liquid alone
        virtual scalar d
        (
            const scalar Tsat,
            const scalar TL,
            const scalar rhoL,
            const scalar rhoV,
            const scalar sigma,
            const scalar g
        ) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

}
}
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
