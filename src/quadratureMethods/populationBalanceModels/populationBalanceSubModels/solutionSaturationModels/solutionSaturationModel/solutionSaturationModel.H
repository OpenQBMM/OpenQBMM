/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2018 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
    Copyright (C) 2026 Junjie Li
    Copyright (C) 2026 Alberto Passalacqua
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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
    Foam::solutionSaturationModel

Description
    Abstract base class of the solubilities: the concentration C_sat of the
    solute at saturation, in kilograms per unit volume of the solution, as a
    function of the temperature, and the relative supersaturation

    \f[
        \sigma = \frac{C}{C_\mathrm{sat}} - 1
    \f]

    the laws of growth and nucleation are written on. The solubilities known
    per mass of solvent take the two concentrations of sigma on that basis
    (solventSolubility). The constants of a law have to be those of the basis
    of the solubility it is used with.

SourceFiles
    solutionSaturationModel.C

\*---------------------------------------------------------------------------*/

#ifndef solutionSaturationModel_H
#define solutionSaturationModel_H

#include "dictionary.H"
#include "volFields.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                   Class solutionSaturationModel Declaration
\*---------------------------------------------------------------------------*/

class solutionSaturationModel
{
public:

    //- Runtime type information
    TypeName("solutionSaturationModel");


    //- Declare runtime constructor selection table
    declareRunTimeSelectionTable
    (
        autoPtr,
        solutionSaturationModel,
        dictionary,
        (
            const dictionary& dict
        ),
        (dict)
    );


    // Constructors

        //- Default construct
        solutionSaturationModel() = default;

        //- Disallow default bitwise copy construct
        solutionSaturationModel(const solutionSaturationModel&) = delete;


    // Selectors

        //- The model the entry solutionSaturationModel of dict names
        static autoPtr<solutionSaturationModel> New(const dictionary& dict);


    //- Destructor
    virtual ~solutionSaturationModel() = default;


    // Member Functions

        //- Concentration at saturation [kg/m^3] at the temperature T [K]
        virtual scalar Csat(const scalar T) const = 0;

        //- Relative supersaturation at the concentration C, for the
        //  concentration at saturation Csat [-]
        virtual scalar supersaturation
        (
            const scalar C,
            const scalar Csat
        ) const
        {
            return C/Csat - 1;
        }


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const solutionSaturationModel&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
