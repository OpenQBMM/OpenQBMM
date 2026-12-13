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
    Foam::stepState

Description
    What the sources of a step of kineticBubbleFoam compute once and
    their models read (bubbleSources): the transport properties of the
    liquid at the start of the step and its state for the interfacial
    models, the mole fraction of its solvent, the heat and mass transfer
    coefficients of every node, the effective heat exchange coefficients
    of the nodes over the step, and the solubilities of the species that
    dissolve. bubbleSources builds it at the start of the sources and fills
    it in the order of the step: the solubilities through speciesTransfer,
    the effective heat coefficients after the exchange of mass, on the
    masses it leaves, so that a node it removes has none. The models read
    it and change nothing in it.

SourceFiles
    stepState.H

\*---------------------------------------------------------------------------*/

#ifndef stepState_H
#define stepState_H

#include "volFields.H"
#include "PtrList.H"
#include "phaseState.H"
#include "continuousPhase.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                          Class stepState Declaration
\*---------------------------------------------------------------------------*/

class stepState
{
public:

    // Public Data

        // The liquid at the start of the step

            //- Kinematic viscosity [m^2/s]
            const volScalarField nuL;

            //- Thermal conductivity [W/m/K]
            const volScalarField kappaL;

            //- Heat capacity [J/kg/K]
            const volScalarField CpL;

            //- Diffusivity of the species, nu/Sc, or nu where the liquid is
            //  no solution and nothing dissolves [m^2/s]
            const volScalarField DL;

            //- State of the liquid for the interfacial models
            const interfacialTransfer::phaseState liquidThermalState;

            //- Mole fraction of the solvent, one where the liquid is no
            //  solution
            volScalarField xs;


        // The coefficients of every node

            //- Heat transfer coefficient of every node
            PtrList<volScalarField> Khs;

            //- Mass transfer coefficient of every node, where species
            //  dissolve
            PtrList<volScalarField> Kms;

            //- Effective heat exchange coefficient of every node over the
            //  step
            PtrList<volScalarField> Keffs;


        //- Solubility of every species that dissolves at the temperature
        //  of the liquid
        PtrList<volScalarField> solubilities;


    // Constructors

        //- No copy construct: the state of the liquid refers to its own
        //  members
        stepState(const stepState&) = delete;

        //- No copy assignment
        void operator=(const stepState&) = delete;

        //- Construct for a step from the liquid and the diameter of its
        //  drops for the transfer; xs is one and the lists are empty
        stepState
        (
            const continuousPhase& liquid,
            const volScalarField& dLiquidTransfer
        )
        :
            nuL(liquid.thermo().nu()),
            kappaL(liquid.thermo().kappa()),
            CpL(liquid.thermo().Cp()),
            DL(nuL/(liquid.species() ? liquid.Sc() : 1.0)),
            liquidThermalState
            (
                liquid.name(),
                liquid,
                liquid,
                dLiquidTransfer,
                liquid.U(),
                liquid.rho(),
                nuL,
                kappaL,
                CpL,
                DL,
                liquid.residualAlpha(),
                1
            ),
            xs
            (
                IOobject("xs", liquid.mesh().time().timeName(), liquid.mesh()),
                liquid.mesh(),
                dimensionedScalar(dimless, 1)
            )
        {}
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
