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
    Foam::interfacialTransfer::nucleationSiteDensityModels::LemmertChawla

Description
    Nucleation site density of Lemmert and Chawla (1977), as fitted by
    Egorov and Menter (2004) and implemented in OpenFOAM:

    \f[
        N = C_n N_{ref}
            \left(\frac{T_w - T_{sat}}{\Delta T_{ref}}\right)^{m}
    \f]

    With the defaults, N is \f$(210 (T_w - T_{sat}))^{1.805}\f$ to within
    0.2 %. CFX and Krepper, Koncar and Egorov (2007) take \f$C_n = 0.8\f$.

    \vartable
        T_w            | Wall temperature [K]
        T_{sat}        | Saturation temperature [K]
        N_{ref}        | Reference site density [1/m^2]
        \Delta T_{ref} | Reference superheat [K]
        m              | Exponent [-]
        C_n            | Coefficient [-]
    \endvartable

Usage
    \verbatim
    siteDensity
    {
        type            LemmertChawla;
        Cn              1;
        NRef            9.922e5;
        deltaTRef       10;
        exponent        1.805;
    }
    \endverbatim

    \table
        Property  | Description                          | Required | Default
        Cn        | Coefficient                          | no       | 1
        NRef      | Reference site density [1/m^2]       | no       | 9.922e5
        deltaTRef | Reference superheat [K]              | no       | 10
        exponent  | Exponent                             | no       | 1.805
    \endtable

SourceFiles
    LemmertChawla.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransfer_LemmertChawla_H
#define interfacialTransfer_LemmertChawla_H

#include "nucleationSiteDensityModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace nucleationSiteDensityModels
{

/*---------------------------------------------------------------------------*\
                       Class LemmertChawla Declaration                       
\*---------------------------------------------------------------------------*/

class LemmertChawla
:
    public nucleationSiteDensityModel
{
    // Private data

        //- The coefficient on the reference density
        scalar Cn_;

        //- The reference density [1/m^2]
        scalar NRef_;

        //- The reference superheat [K]
        scalar deltaTRef_;

        //- The exponent of the superheat
        scalar exponent_;


public:

    //- Runtime type information
    TypeName("LemmertChawla");


    // Constructors

        //- Construct from the dictionary of the model
        LemmertChawla(const dictionary& dict);


    //- Destructor
    virtual ~LemmertChawla() = default;


    // Member Functions

        //- The number of sites per unit area of the wall, from the
        //  superheat of the wall alone
        virtual scalar N
        (
            const scalar Tw,
            const scalar Tsat,
            const scalar rhoL,
            const scalar rhoV,
            const scalar sigma,
            const scalar L
        ) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

}
}
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
