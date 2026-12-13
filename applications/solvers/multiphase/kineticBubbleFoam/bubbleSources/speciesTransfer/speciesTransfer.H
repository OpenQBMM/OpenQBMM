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
    Foam::speciesTransfer

Description
    The dissolution of the species of the gas of kineticBubbleFoam in
    the liquid, where both phases have species and phaseProperties gives
    their solubility (interfaceComposition), and the species equations of
    the liquid with every source of the step.

    The liquid takes the mass of every species that dissolves implicitly.
    The share of a node over the step is that of its relaxation to the
    concentration in equilibrium with the liquid at the end of the step,
    on the coefficient k_L a of the massTransfer models, taken on the
    diffusivity nu/Sc of the liquid, and on the solubility at the
    temperature of the liquid. The coefficient is enhanced by a reaction in
    the liquid film for a species given an enhancement, every model of the
    blend on the Hatta number of its own k_L, and is in series with the resistance of the gas side
    where the model gives one (twoResistance), on the diffusivity nu/Sc of
    the species in the gas.

    The nodes give up what the liquid took, with its enthalpy at their
    temperatures. A node that falls below the mass of a bubble of minD is
    removed, its mass and enthalpy given to the liquid, each species to the
    liquid species of the same name or to the solvent. The mass of the
    liquid takes what it receives. Where the liquid has species and nothing
    dissolves, its species are solved with the sources of the step alone.

    For every species of the gas the class holds its enthalpy of formation
    less that of the liquid species it goes to (dHc): the heat of solution
    and, for the vapour of the solvent, the latent heat the thermos imply.

SourceFiles
    speciesTransfer.C

\*---------------------------------------------------------------------------*/

#ifndef speciesTransfer_H
#define speciesTransfer_H

#include "blendedInterfacialModels.H"
#include "interfaceCompositionModel.H"
#include "enhancementModel.H"
#include "stepState.H"
#include "massTransferRates.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class bubbleSystem;

/*---------------------------------------------------------------------------*\
                       Class speciesTransfer Declaration
\*---------------------------------------------------------------------------*/

class speciesTransfer
{
    // Private Data

        //- The system
        bubbleSystem& fluid_;

        //- Blended mass transfer models of the pair
        const interfacialTransfer::blendedMassTransfer massTransfer_;

        //- Solubility of the species that dissolve, null where none does
        autoPtr<interfacialTransfer::interfaceCompositionModel> solubility_;

        //- Index of every species that dissolves in the thermo of the gas
        labelList gasSpecies_;

        //- Its index in the thermo of the liquid
        labelList liquidSpecies_;

        //- Enhancement of the absorption of every species that dissolves
        //  by a reaction in the liquid film, where the case gives one
        PtrList<interfacialTransfer::enhancementModel> enhancements_;

        //- Index of the reactant of every enhancement in the liquid
        labelList enhancementReactants_;

        //- Index of the liquid species every species of the gas goes to
        //  when a node is removed: the one of the same name, or the solvent
        labelList removedTo_;

        //- Enthalpy of formation of every species of the gas less that of
        //  the liquid species it goes to [J/kg], added to the sensible
        //  enthalpy a transfer carries
        scalarList dHc_;


public:

    // Constructors

        //- Construct from the system, reading phaseProperties
        explicit speciesTransfer(bubbleSystem& fluid);


    //- Destructor
    ~speciesTransfer() = default;


    // Member Functions

        //- Blended mass transfer models
        const interfacialTransfer::blendedMassTransfer& model() const
        {
            return massTransfer_;
        }

        //- Whether species dissolve
        bool solubilityValid() const
        {
            return solubility_.valid();
        }

        //- Solubility model
        const interfacialTransfer::interfaceCompositionModel& solubility()
        const
        {
            return solubility_();
        }

        //- Index of every species that dissolves in the gas
        const labelList& gasSpecies() const
        {
            return gasSpecies_;
        }

        //- Index of every species that dissolves in the liquid
        const labelList& liquidSpecies() const
        {
            return liquidSpecies_;
        }

        //- Enthalpy of formation of every species of the gas less that of
        //  the liquid species it goes to
        const scalarList& dHc() const
        {
            return dHc_;
        }

        //- Set the solubility of every species at the temperature of the
        //  liquid in the state
        void solubilities(stepState& state) const;

        //- Solve the species of the liquid with the dissolution and the
        //  given sources, and exchange the mass with the nodes; return what
        //  the exchange gives the liquid, zero where nothing dissolves
        massTransferRates solve
        (
            // State of the step, read
            stepState& state,
            // Mass the rest of the step adds to every species of the
            // liquid [kg/m^3/s], in the order of its thermo; may be empty
            const PtrList<volScalarField>& sources
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
