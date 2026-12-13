/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
Copyright (C) 2015-2026 Alberto Passalacqua
-------------------------------------------------------------------------------
2016-06-30 Alberto Passalacqua: Implemented quadrature-based bubbly flow solver.
                                Implementation performed by J. C. Heylmun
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

Application
    kineticBubbleFoam

Group
    grpMultiphaseSolvers

Description
    Solver for polydisperse gas-liquid flows: bubbles of many sizes, each
    size with its own velocity, dispersed in a liquid, on one pressure
    equation of the mixture.

    The bubbles are a population balance of their mass x and velocity u:
    the moments \<x^k\>, k < 2N, and \<x^k u\>, k < N, of their number density
    are inverted to N size nodes with one velocity each, the monokinetic
    closure (dispersedPhase). Where the bubbles carry their enthalpy and
    composition, the moments \<x^k h\> and \<x^k Y_j\>, 1 <= k <= N, are
    transported with them. The gas is compressible: the size coordinate is
    the mass, which the moments conserve, and the volume fraction of a node
    is its mass over the density of the gas. Only the moments of the
    bubbles are transported; there is no equation for their volume fraction
    or their mean velocity. The volume fraction of the liquid is what the
    gas leaves of the unit volume, and its mass is transported
    (continuousPhase).

    A step is, in the methods of bubbleSystem and bubbleSources:
    -# the velocity of the liquid on the patches whose flux it fixes at the
       time of the step, the transport of the moments and of the mass of
       the liquid, and the quantities of the nodes held over the step
       (prepareStep);
    -# in every outer corrector, the interphase coefficients, the momentum
       equations of the liquid and of every node, and in every corrector the
       pressure equation of the mixture, after which the moments and the
       mass of the liquid are transported anew on the corrected fluxes;
       then, where turbCorr is set, the turbulence of the liquid;
    -# the velocity moments rebuilt from the velocities of the nodes and the
       sources of the moments (completeStep);
    -# the exchanges of energy and mass between the phases (bubbleSources);
    -# the volume fraction of the liquid from that of the gas, and the
       volume the two phases leave of every cell, a source of the pressure
       equation of the next step (deriveLiquid).

    The exchanges between the phases, each where the case selects it:
    - Energy, where the quadrature carries the enthalpy (nScalars 1): the
      enthalpy of every node takes the work of the pressure along its path
      and the heat exchanged with the liquid, whose energy equation is
      solved with the exchange implicit. Without it the flow is isothermal.
    - Mass transfer, where the bubbles carry the species of a
      rhoReactionThermo and the liquid is a solution: the species named by
      interfaceComposition dissolve with the coefficients of the
      massTransfer models, enhanced by a fast reaction in the liquid film
      for the species the enhancement dictionary names.
    - Reaction, in the liquid with constant/chemistryProperties.\<liquid\>
      and in every node of the gas with constant/chemistryProperties.\<gas\>.
    - Evaporation, with an evaporation dictionary: the solvent evaporates
      into every node or condenses from it, its vapour relaxing towards
      Raoult's law at the interface.
    - Nucleation, with a nucleation model: a liquid supersaturated in a gas
      that dissolves forms bubbles of it.
    - Wall boiling, on a patch of the liquid temperature of type
      wallBoiling: the heat flux is partitioned after Kurul and Podowski and
      the vapour enters the bubbles as nuclei of the departure diameter.

    The forces between a node and the liquid are the blended models of
    interfacialTransfer read from constant/phaseProperties: drag,
    virtualMass, fluidMediatedStress, turbulentDispersion, lift and
    wallLubrication, the last three optional. The fluid-mediated stress
    (Panicker) makes the equations of the two phases hyperbolic: the solver
    stops where the list has no model of the bubbles in the liquid, and
    runs without one where the model is none. The wall lubrication needs
    the wall distance with its normal (wallDist { method meshWave;
    nRequired yes; } in fvSchemes). The bubble pressure, bubblePressure
    (none where absent), is a face term of the volume flux of every node in
    the pressure equation, with no reaction on the liquid. Where it is
    explicit the step is bounded by its Courant number,
    maxCoBubblePressure in controlDict (0.3 by default).

    A sparger is a patch through which the bubbles enter: every moment of
    the bubbles fixes its value there, the patch is of type inflow in the
    momentAdvection dictionary of their quadrature, U.\<gas\> fixes the
    velocity of the bubbles that enter, the velocity of the liquid is fixed
    (zero at a porous plate), and p_rgh is fixedFluxPressure, so that the
    flux of the mixture through the patch is the one the inflow gives.

Usage
    The phases are listed in constant/phaseProperties as (gas liquid), the
    bubbles first:

    \verbatim
    phases (air water);

    air
    {
        residualAlpha   1e-3;
        minD            1e-4;
        maxD            5e-2;
    }

    water
    {
        residualAlpha   1e-4;

        // The diameter of the liquid where it is dispersed in the gas,
        // needed when a (water in air) model is given
        d               1e-4;
    }

    pMin    10000;
    \endverbatim

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "syncTools.H"
#include "upwind.H"
#include "pimpleControl.H"
#include "IOdictionary.H"
#include "bubbleSystem.H"
#include "bubbleSources.H"
#include "PhaseCompressibleTurbulenceModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Solver for polydisperse gas-liquid flows, the bubbles a population "
        "balance of their size with one velocity at every size node."
    );

    #include "postProcess.H"

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createControl.H"
    #include "createFields.H"
    #include "createTimeControls.H"
    #include "CourantNo.H"
    #include "setInitialDeltaT.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readTimeControls.H"
        #include "CourantNo.H"
        #include "setDeltaT.H"

        runTime++;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        // The velocity of the liquid on the patches whose flux it fixes at
        // the time of the step, the transport of the two phases at its
        // start, the shares and face fractions of the nodes held over the
        // step, the reference velocities of the nodes and the density of the
        // mixture
        fluid.prepareStep();

        while (pimple.loop())
        {
            fluid.correctCoefficients();
            fluid.liquidMomentum();
            fluid.nodeMomenta();

            while (pimple.correct())
            {
                fluid.solvePressure(pimple);
            }

            if (pimple.turbCorr())
            {
                liquid.correctTurbulence();
            }
        }

        // The face histories of the nodes for the next step, the velocity
        // moments from the velocities of the nodes, and the sources of the
        // moments
        fluid.completeStep();

        // The exchanges between the phases: the energy, where the bubbles
        // carry their enthalpy, and every exchange of mass
        sources.correct();

        // The liquid as what the gas leaves of the unit volume, every
        // source of the gas done, and the volume the two phases leave of
        // every cell for the pressure equation of the next step
        fluid.deriveLiquid();

        // The outflow rate of the cells, which the next step is set on
        // (CourantNo.H)
        fluid.correctOutflowRate();

        runTime.write();

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
