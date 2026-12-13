/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2018 OpenFOAM Foundation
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
    Foam::interfacialTransfer::interfaceCompositionModel

Description
    Base class of the composition of the liquid at its interface with the
    gas: the concentration \f$c^*\f$ of a dissolved species there, towards
    which the mass transfer drives the liquid. For every species that
    dissolves, a model gives the ratio of its concentration in the liquid
    at the interface to its concentration in the gas,

    \f[
        k = \frac{c^*_L}{c_G}
    \f]

    at the temperature of the interface. The species are those the model
    names, which the thermos of both phases must have under the same name.

Usage
    \verbatim
    interfaceComposition
    {
        type            Henry;
        ...
    }
    \endverbatim

SourceFiles
    interfaceCompositionModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferInterfaceCompositionModel_H
#define interfacialTransferInterfaceCompositionModel_H

#include "dictionary.H"
#include "wordList.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                  Class interfaceCompositionModel Declaration
\*---------------------------------------------------------------------------*/

class interfaceCompositionModel
{
protected:

    // Protected data

        //- The species that dissolve
        wordList species_;


public:

    //- Runtime type information
    TypeName("interfaceCompositionModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            interfaceCompositionModel,
            dictionary,
            (
                const dictionary& dict
            ),
            (dict)
        );


    // Constructors

        //- Construct from the dictionary of the model
        interfaceCompositionModel(const dictionary& dict);


    //- Destructor
    virtual ~interfaceCompositionModel();


    // Selectors

        //- Select from the dictionary of the model
        static autoPtr<interfaceCompositionModel> New
        (
            const dictionary& dict
        );


    // Member Functions

        //- The species that dissolve
        const wordList& species() const
        {
            return species_;
        }

        //- The ratio of the concentration of species speciei in the liquid
        //  at the interface to its concentration in the gas, at the
        //  temperature T of the interface
        virtual scalar k(const label speciei, const scalar T) const = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
