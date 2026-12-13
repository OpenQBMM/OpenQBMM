/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2018 OpenFOAM Foundation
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
    Foam::interfacialTransfer::heatTransferModel

Description
    Base class of the heat transfer between a node of a dispersed phase and
    the phase around it. The node receives per unit volume of the mixture
    the heat \f$K (T_c - T_d)\f$, with

    \f[
        K = \alpha_d K_i,
        \qquad
        K_i = \frac{6 H}{d}
    \f]

    where \f$\alpha_d\f$ is the volume fraction of the node
    (orderedPair::alpha), d its diameter and H [W/m2/K] the heat transfer
    coefficient of the interface, which the model gives. The coefficient
    has no floor. The resistances of the two sides add in series,
    \f$1/H = 1/H_d + 1/H_c\f$; a model gives the coefficient of the side
    its dictionary names, and twoResistance combines one model per side.

Usage
    The liquid side alone, the gas inside the bubble taken as a perfect
    conductor:
    \verbatim
    heatTransfer
    (
        (air in water)
        {
            type            RanzMarshall;
        }
    );
    \endverbatim

    Both sides, the conduction in a bubble without internal circulation
    inside:
    \verbatim
    heatTransfer
    (
        (air in water)
        {
            type            twoResistance;

            outer
            {
                type        RanzMarshall;
            }

            inner
            {
                type        constantNusselt;
                Nu          6.58;
            }
        }
    );
    \endverbatim

    \table
        Property | Description                          | Required | Default
        side     | continuous or dispersed              | no       | continuous
    \endtable

    The states of the pair must carry the thermal conductivity and the heat
    capacity of their phases (phaseState).

SourceFiles
    heatTransferModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferHeatTransferModel_H
#define interfacialTransferHeatTransferModel_H

#include "phaseState.H"
#include "pairInfo.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                      Class heatTransferModel Declaration
\*---------------------------------------------------------------------------*/

class heatTransferModel
{
public:

    //- The side of the interface whose coefficient a model gives
    enum class interfaceSide
    {
        continuous,
        dispersed
    };


private:

    // Private data

        //- The side of the interface whose coefficient the model gives
        const interfaceSide side_;


public:

    //- The coefficient is a scalar field
    typedef volScalarField fieldType;

    //- Runtime type information
    TypeName("heatTransferModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            heatTransferModel,
            dictionary,
            (
                const dictionary& dict,
                const pairInfo& pair
            ),
            (dict, pair)
        );


    // Static data members

        //- Dimensions of the coefficient per unit volume, K
        static const dimensionSet dimK;

        //- Dimensions of the coefficient per unit area of the interface, H
        static const dimensionSet dimH;


    // Constructors

        //- Construct from the dictionary of the model
        heatTransferModel
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    //- Destructor
    virtual ~heatTransferModel();


    // Selectors

        //- Select from the dictionary of the model
        static autoPtr<heatTransferModel> New
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    // Member Functions

        //- The side of the interface whose coefficient the model gives
        interfaceSide side() const
        {
            return side_;
        }

        //- The state of the side whose coefficient the model gives
        const phaseState& sideState(const orderedPair& pair) const;

        //- Coefficient of the interface per unit area [W/m^2/K]
        virtual tmp<volScalarField> H(const orderedPair& pair) const = 0;

        //- Coefficient of a node that fills its cell, 6 H/d
        virtual tmp<volScalarField> Ki(const orderedPair& pair) const;

        //- Coefficient of the dispersed node of the pair
        virtual tmp<volScalarField> K(const orderedPair& pair) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
