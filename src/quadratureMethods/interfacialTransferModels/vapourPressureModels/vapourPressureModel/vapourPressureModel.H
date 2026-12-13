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
    Foam::interfacialTransfer::vapourPressureModel

Description
    Base class of the vapour pressure \f$p_{sat}(T)\f$ of the solvent of a
    liquid, and of its inverse, the saturation temperature
    \f$T_{sat}(p)\f$ at which a liquid boils and its pure vapour condenses.
    The gas at the interface holds in equilibrium with the liquid the
    partial pressure of Raoult's law, \f$x_s p_{sat}\f$, with \f$x_s\f$ the
    mole fraction of the solvent in the liquid. A model gives TSat in
    closed form, or leaves it to the bisection of pSat between 1 K and
    10000 K.

Usage
    \verbatim
    vapourPressure
    {
        type            Antoine;
        ...
    }
    \endverbatim

SourceFiles
    vapourPressureModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransfer_vapourPressureModel_H
#define interfacialTransfer_vapourPressureModel_H

#include "dictionary.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                      Class vapourPressureModel Declaration
\*---------------------------------------------------------------------------*/

class vapourPressureModel
{
public:

    //- Runtime type information
    TypeName("vapourPressureModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            vapourPressureModel,
            dictionary,
            (
                const dictionary& dict
            ),
            (dict)
        );


    // Constructors

        //- Construct from the dictionary of the model
        vapourPressureModel(const dictionary& dict);


    //- Destructor
    virtual ~vapourPressureModel();


    // Selectors

        //- Select from the dictionary of the model
        static autoPtr<vapourPressureModel> New(const dictionary& dict);


    // Member Functions

        //- The vapour pressure at the temperature T [Pa]
        virtual scalar pSat(const scalar T) const = 0;

        //- The saturation temperature at the pressure p [K], the inverse
        //  of pSat
        virtual scalar TSat(const scalar p) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
