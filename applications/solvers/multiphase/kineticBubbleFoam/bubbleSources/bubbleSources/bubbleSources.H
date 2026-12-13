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
    Foam::bubbleSources

Description
    The exchanges of energy and mass between the phases in a step of
    kineticBubbleFoam, after the fluxes, the velocities and the pressure of
    the step are set. The class owns the source models, each built from
    phaseProperties: heat between the nodes and the liquid (heatExchange),
    dissolution (speciesTransfer), evaporation of the solvent
    (solventEvaporation) and nucleation (bubbleNucleation); it finds the
    wallBoiling conditions of T.\<liquid\>.

    With the enthalpy of the bubbles, correct() computes in order:
    -# the state of the step and the transfer coefficients of the nodes;
    -# the evaporation of the solvent and the solubilities;
    -# the new bubbles of the liquid and of the boiling walls;
    -# the species of the liquid;
    -# the energy of the liquid, the exchange with the nodes implicit;
    -# the new bubbles joining the population, and the mass the liquid
       received with its derivative in pressure, for the next pressure
       equation.
    Without the enthalpy of the bubbles only the species of the liquid are
    solved, with their reactions. Each model returns its contributions and
    the class sums them.

SourceFiles
    bubbleSources.C

\*---------------------------------------------------------------------------*/

#ifndef bubbleSources_H
#define bubbleSources_H

#include "heatExchange.H"
#include "speciesTransfer.H"
#include "solventEvaporation.H"
#include "bubbleNucleation.H"
#include "stepState.H"
#include "massTransferRates.H"
#include "nucleiPopulation.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class bubbleSystem;

/*---------------------------------------------------------------------------*\
                        Class bubbleSources Declaration
\*---------------------------------------------------------------------------*/

class bubbleSources
{
    // Private Classes

        //- What the boiling walls give a step
        struct wallBoilingSources
        {
            //- Bubbles of the vapour that leave the walls
            nucleiPopulation bubbles;

            //- Heat of the walls the liquid takes per unit volume [W/m^3]
            volScalarField Q;

            //- Construct at zero, the bubbles of the species of the gas
            //  named
            wallBoilingSources(const fvMesh& mesh, const word& species)
            :
                bubbles("wallBoiling", mesh, species),
                Q
                (
                    IOobject
                    (
                        "Qwall",
                        mesh.time().timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE,
                        false
                    ),
                    mesh,
                    dimensionedScalar(dimPower/dimVolume, 0)
                )
            {}
        };


    // Private Data

        //- The system
        bubbleSystem& fluid_;

        //- Diameter of the drops of the liquid in the gas for the transfer
        //  of heat and mass: dTransfer of the liquid where given, else d,
        //  the diameter of the momentum exchange
        const volScalarField dLiquidTransfer_;

        //- Heat between the nodes and the liquid
        heatExchange heat_;

        //- Species that dissolve, and the species of the liquid
        speciesTransfer species_;

        //- Solvent that evaporates
        solventEvaporation evaporation_;

        //- Nuclei of the liquid
        bubbleNucleation nucleation_;

        //- Patches of the temperature of the liquid that boil
        const labelList wallBoilingPatches_;


    // Private Member Functions

        //- Check that the drops of the liquid have a diameter where a model
        //  of the heat or mass of the liquid dispersed in the gas is given
        void checkDropDiameter() const;

        //- Set the mole fraction of the solvent in the liquid in the state,
        //  for the vapour in equilibrium with it
        void solventMoleFraction(stepState& state) const;

        //- Set the heat and mass transfer coefficients of every node in the
        //  state
        void coefficients(stepState& state) const;

        //- Boiling at the walls: the bubbles of every wallBoiling patch and
        //  the heat the liquid takes, the bubbles taking no more of the
        //  liquid of a cell than liquidLeft [kg/m^3]
        wallBoilingSources boilAtWalls
        (
            const stepState& state,
            const volScalarField& liquidLeft
        );

        //- Sources of the species of the liquid besides the dissolution: the
        //  solvent that evaporates, less the mass of the nuclei and of the
        //  bubbles of the walls; empty where none acts
        PtrList<volScalarField> liquidSpeciesSources
        (
            const massTransferRates& evaporation,
            const nucleiPopulation& nuclei,
            const wallBoilingSources& boiling
        ) const;

        //- No copy construct
        bubbleSources(const bubbleSources&) = delete;

        //- No copy assignment
        void operator=(const bubbleSources&) = delete;


public:

    // Constructors

        //- Construct from the system, reading phaseProperties and the
        //  boundary conditions of the fields
        explicit bubbleSources(bubbleSystem& fluid);


    //- Destructor
    ~bubbleSources() = default;


    // Member Functions

        //- Whether the liquid boils at walls
        bool wallBoiling() const
        {
            return !wallBoilingPatches_.empty();
        }

        //- Apply the exchanges of energy and mass of the step
        void correct();
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
