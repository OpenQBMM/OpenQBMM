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
    Foam::interfacialTransfer::departureFrequencyModels::Cole

Description
    Departure frequency of Cole (1960), as in OpenFOAM: the inverse of the
    time a bubble takes to rise through its own diameter under its
    buoyancy,

    \f[
        f = \sqrt{\frac{4 g (\rho_L - \rho_V)}{3 d \rho_L}}
    \f]

    with d the departure diameter. The difference of the densities is
    floored at 0.1 kg/m^3.

Usage
    \verbatim
    departureFrequency
    {
        type            Cole;
    }
    \endverbatim

SourceFiles
    Cole.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransfer_Cole_H
#define interfacialTransfer_Cole_H

#include "departureFrequencyModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace departureFrequencyModels
{

/*---------------------------------------------------------------------------*\
                            Class Cole Declaration                           
\*---------------------------------------------------------------------------*/

class Cole
:
    public departureFrequencyModel
{
public:

    //- Runtime type information
    TypeName("Cole");


    // Constructors

        //- Construct from the dictionary of the model
        Cole(const dictionary& dict);


    //- Destructor
    virtual ~Cole() = default;


    // Member Functions

        //- The frequency of departure, from the diameter, the densities
        //  and the gravity alone
        virtual scalar f
        (
            const scalar d,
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
