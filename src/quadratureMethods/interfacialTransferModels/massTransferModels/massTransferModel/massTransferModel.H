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
    Foam::interfacialTransfer::massTransferModel

Description
    Base class of the mass transfer between a node of a dispersed phase and
    the phase around it. The liquid receives per unit volume of the mixture
    the mass \f$K (c^* - c)\f$ of a species, with \f$c^*\f$ its
    concentration at the interface, that of its solubility, and c its
    concentration in the liquid:

    \f[
        K = \alpha_d \frac{6 k_L}{d},
        \qquad
        \frac{1}{K} = \frac{1}{E K_L} + \frac{k}{K_G}
    \f]

    with \f$k_L\f$ the liquid-side coefficient per unit area of the
    interface, which the model gives, d the diameter of the node and
    \f$\alpha_d\f$ its volume fraction (orderedPair::alpha). K has no floor.
    The liquid side is the continuous one for (air in water), the dispersed
    one for (water in air); the model gives the side its dictionary names,
    from the diffusivity of the species in it. Where the model also gives
    the gas side (gasSide), the two resistances are in series, the second
    equation, for a species of solubility \f$k = c_L/c_G\f$ whose transfer
    a reaction in the liquid film enhances by E; otherwise K is
    \f$E K_L\f$. E is that of the Hatta number on the \f$k_L\f$ of the
    model, so that in a blend every model enhances its own coefficient.

Usage
    \verbatim
    massTransfer
    (
        (air in water)
        {
            type            Higbie;
        }

        (water in air)
        {
            type            constantSherwood;
            side            dispersed;
            Sh              6.58;
        }
    );
    \endverbatim

    \table
        Property | Description                          | Required | Default
        side     | continuous or dispersed              | no       | continuous
    \endtable

    The states of the pair must carry the diffusivity of their phases
    (phaseState).

SourceFiles
    massTransferModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferMassTransferModel_H
#define interfacialTransferMassTransferModel_H

#include "phaseState.H"
#include "pairInfo.H"
#include "enhancementModel.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                      Class massTransferModel Declaration
\*---------------------------------------------------------------------------*/

class massTransferModel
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
    TypeName("massTransferModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            massTransferModel,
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


    // Constructors

        //- Construct from the dictionary of the model
        massTransferModel
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    //- Destructor
    virtual ~massTransferModel();


    // Selectors

        //- Select from the dictionary of the model
        static autoPtr<massTransferModel> New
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

        //- Coefficient of the liquid side per unit area [m/s]
        virtual tmp<volScalarField> kL(const orderedPair& pair) const = 0;

        //- Coefficient of a node that fills its cell, 6 k_L/d
        virtual tmp<volScalarField> Ki(const orderedPair& pair) const;

        //- Coefficient of the dispersed node of the pair, liquid side
        virtual tmp<volScalarField> K(const orderedPair& pair) const;

        //- Coefficient of the dispersed node for a species of solubility k
        //  enhanced by E: the two sides in series, or E K where the model
        //  gives the liquid side alone
        virtual tmp<volScalarField> K
        (
            const orderedPair& pair,
            const volScalarField& k,
            const volScalarField& E
        ) const;

        //- The same for a species that reacts in the liquid film at the
        //  velocity vReaction, (k_2 c_B D)^(1/2): the enhancement E of the
        //  Hatta number of the model, vReaction/k_L, on its own k_L
        tmp<volScalarField> K
        (
            const orderedPair& pair,
            const volScalarField& k,
            const enhancementModel& enhancement,
            const volScalarField& vReaction
        ) const;

        //- Whether the model gives the resistance of the gas side
        virtual bool gasSide() const
        {
            return false;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
