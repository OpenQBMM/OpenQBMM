/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 OpenQBMM contributors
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
    Foam::crystallizationPopulationBalanceModel

Description
    Abstract base class for crystallization population balance models coupled
    to dissolved solute and optional dissolved impurity transport equations.

SourceFiles
    crystallizationPopulationBalanceModel.C

\*---------------------------------------------------------------------------*/

#ifndef crystallizationPopulationBalanceModel_H
#define crystallizationPopulationBalanceModel_H

#include "populationBalanceModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
            Class crystallizationPopulationBalanceModel Declaration
\*---------------------------------------------------------------------------*/

class crystallizationPopulationBalanceModel
:
    public populationBalanceModel
{
public:

    //- Runtime type information
    TypeName("crystallizationPopulationBalanceModel");


    // Constructors

        //- Construct from components
        crystallizationPopulationBalanceModel
        (
            const word& name,
            const dictionary& dict,
            const surfaceScalarField& phi
        );


    // Selectors

        //- Select a crystallization population balance model from
        //  populationBalanceProperties
        static autoPtr<crystallizationPopulationBalanceModel> New
        (
            const word& name,
            const dictionary& dict,
            const surfaceScalarField& phi
        );

        //- Return the dissolved impurity field names required before
        //  constructing the named crystallization model
        static wordList requiredImpurityFields
        (
            const word& modelName,
            const dictionary& coeffs
        );


    //- Destructor
    virtual ~crystallizationPopulationBalanceModel();


    // Member Functions

        //- Whether dissolved species equations are coupled to crystal mass
        //  transfer
        virtual bool speciesCoupled() const = 0;

        //- Solid-phase solute mass gain rate [kg/(m^3 s)]
        virtual const volScalarField::Internal& SYact() const = 0;

        //- Names of dissolved impurity fields coupled to this model
        virtual wordList impurityFieldNames() const
        {
            return wordList();
        }

        //- Solid-phase mass gain rate of impurity i [kg/(m^3 s)]
        virtual const volScalarField::Internal& SIact(const label i) const;

        //- Refresh algebraic adsorption or kinetic diagnostics after the
        //  dissolved species equations have been solved
        virtual void postSpeciesUpdate()
        {}
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
