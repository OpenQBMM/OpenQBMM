/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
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
    Foam::interfacialTransfer::vapourPressureModels::Antoine

Description
    Vapour pressure of Antoine's equation, in pascals and kelvins:

    \f[
        \log_{10} p_{sat} = A - \frac{B}{C + T}
    \f]

    with the saturation temperature its inverse in closed form,

    \f[
        T_{sat} = \frac{B}{A - \log_{10} p} - C
    \f]

    For water between 256 and 373 K, the NIST coefficients in bar and
    kelvins (Stull, 1947), with 5 added to A for pascals, are A = 9.6543,
    B = 1435.264 and C = -64.848: 3554 Pa at 300 K.

Usage
    \verbatim
    vapourPressure
    {
        type            Antoine;
        A               9.6543;
        B               1435.264;
        C               -64.848;
    }
    \endverbatim

    \table
        Property | Description                          | Required | Default
        A        | Coefficient [-], for p in Pa         | yes      |
        B        | Coefficient [K]                      | yes      |
        C        | Coefficient [K]                      | yes      |
    \endtable

SourceFiles
    AntoineVapourPressure.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransfer_AntoineVapourPressure_H
#define interfacialTransfer_AntoineVapourPressure_H

#include "vapourPressureModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace vapourPressureModels
{

/*---------------------------------------------------------------------------*\
                          Class Antoine Declaration
\*---------------------------------------------------------------------------*/

class Antoine
:
    public vapourPressureModel
{
    // Private data

        //- Coefficient A, for the pressure in pascals
        scalar A_;

        //- Coefficient B [K]
        scalar B_;

        //- Coefficient C [K]
        scalar C_;


public:

    //- Runtime type information
    TypeName("Antoine");


    // Constructors

        //- Construct from the dictionary of the model
        Antoine(const dictionary& dict);


    //- Destructor
    virtual ~Antoine() = default;


    // Member Functions

        //- The vapour pressure at the temperature T [Pa]
        virtual scalar pSat(const scalar T) const;

        //- The saturation temperature at the pressure p [K]
        virtual scalar TSat(const scalar p) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace vapourPressureModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
