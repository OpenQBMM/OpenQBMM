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
    Foam::bubbleNucleation

Description
    The bubbles the liquid of kineticBubbleFoam forms, where
    phaseProperties gives a nucleation model: bubbles of a dissolved gas,
    one of the species that dissolve, whose solubility gives the
    supersaturation, or of the vapour of the solvent, whose vapour pressure
    gives it, the boiling of a superheated liquid.

    The rate is that of the model per unit volume of the liquid, on the
    state of the liquid at the start of the step. The nuclei have the
    diameter of the model and are of the pure gas or vapour, at the
    temperature of the liquid and the pressure inside them, that of the
    liquid plus the Laplace pressure of their diameter where the bubbles
    feel it. They are never more than take the liquid to saturation over
    the step, in the gas dissolved or in the heat they take. The response
    of the rate to the pressure, at the diameter of the nuclei held and for
    a gas whose density is proportional to the pressure, is returned for
    the pressure equation of the next step; it is zero where the rate is
    the one that takes the liquid to saturation. The nuclei are returned as
    a population (nucleiPopulation), which bubbleSources takes from the
    liquid and adds to the bubbles.

SourceFiles
    bubbleNucleation.C

\*---------------------------------------------------------------------------*/

#ifndef bubbleNucleation_H
#define bubbleNucleation_H

#include "bubbleNucleationModel.H"
#include "stepState.H"
#include "nucleiPopulation.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class bubbleSystem;
class speciesTransfer;
class solventEvaporation;

/*---------------------------------------------------------------------------*\
                       Class bubbleNucleation Declaration
\*---------------------------------------------------------------------------*/

class bubbleNucleation
{
    // Private Data

        //- The system
        bubbleSystem& fluid_;

        //- Species that dissolve, for the solubility of the gas of the
        //  nuclei
        const speciesTransfer& species_;

        //- Evaporation of the solvent, for the boiling of a superheated
        //  liquid
        const solventEvaporation& evaporation_;

        //- Nucleation model, null where the liquid forms no nuclei
        autoPtr<interfacialTransfer::bubbleNucleationModel> nucleation_;

        //- Index of the species of the nuclei among those that dissolve,
        //  -1 for the vapour
        label dissolvingSpecies_;

        //- Whether the nuclei are of the vapour of the liquid
        bool boiling_;

        //- Index of the species of the nuclei in the gas
        label gasSpecies_;

        //- Index of the species of the nuclei in the liquid
        label liquidSpecies_;


public:

    // Constructors

        //- Construct from the system, reading phaseProperties
        bubbleNucleation
        (
            bubbleSystem& fluid,
            const speciesTransfer& species,
            const solventEvaporation& evaporation
        );


    //- Destructor
    ~bubbleNucleation() = default;


    // Member Functions

        //- Whether the liquid forms nuclei
        bool valid() const
        {
            return nucleation_.valid();
        }

        //- Whether the nuclei are of the vapour of the liquid
        bool boiling() const
        {
            return boiling_;
        }

        //- Nucleation model
        const interfacialTransfer::bubbleNucleationModel& model() const
        {
            return nucleation_();
        }

        //- Index of the species of the nuclei in the gas
        label gasSpecies() const
        {
            return gasSpecies_;
        }

        //- Its index in the liquid
        label liquidSpecies() const
        {
            return liquidSpecies_;
        }

        //- Return the nuclei of the step: their number, mass, enthalpy and
        //  mass rate per cell and the response of the rate to the pressure,
        //  zero where the liquid forms no nuclei
        nucleiPopulation correct(const stepState& state);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
