/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
    Copyright (C) 2026 Junjie Li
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

Application
    crystallizationFoam

Description
    Transient solver for the crystallization of a solute from an
    incompressible solution in laminar or turbulent flow, on static or moving
    meshes.

    The crystals are described by a population balance, of their size
    (univariate) or of their size and the impurities they hold
    (crystalImpurity). A time step solves, in order,

    - the flow, with the PIMPLE algorithm, unless solveFlow is off in the
      PIMPLE dictionary, as for a vessel described by one cell;
    - the temperature, transported or, with temperatureMode prescribed, that
      of the function prescribedTemperature of the PIMPLE dictionary;
    - the transport of the solute and of the impurities the population balance
      names in its dictionaries soluteExchange and impurities;
    - the population balance, which transports the crystals and exchanges with
      the solution, in every cell, the mass that growth, nucleation and
      dissolution take from it or return to it.

    The species and the crystals are transported with the same flux, the
    species with the Euler scheme in time and without relaxation, so that the
    mass of every species, in the solution and in the crystals, is conserved
    to the tolerance of its linear solver. The velocity of the crystals is
    that of the solution, and the heat of crystallization is neglected.

    The file transportProperties holds, besides the viscosity,

    \table
        Property      | Description                       | Required
        Pr            | Prandtl number                    | with T transported
        Prt           | Turbulent Prandtl number          | with T transported
        Sct           | Turbulent Schmidt number          | with a species
        diffusivities | Dictionary of the diffusivities [m^2/s], one for \
                        every species under its name      | with a species
    \endtable

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "dynamicFvMesh.H"
#include "singlePhaseTransportModel.H"
#include "turbulentTransportModel.H"
#include "pimpleControl.H"
#include "CorrectPhi.H"
#include "fvOptions.H"
#include "localEulerDdtScheme.H"
#include "EulerDdtScheme.H"
#include "fvcSmooth.H"
#include "populationBalanceModel.H"
#include "Function1.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Transient solver for the crystallization of a solute from an "
        "incompressible solution, with a population balance of the crystals."
    );

    #include "postProcess.H"
    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createDynamicFvMesh.H"
    #include "initContinuityErrs.H"
    #include "createDyMControls.H"
    #include "createFields.H"
    #include "createUfIfPresent.H"

    turbulence->validate();

    #include "checkSpecies.H"

    #include "CourantNo.H"
    maxCo = min(maxCo, populationBalance->realizableCo());
    #include "setInitialDeltaT.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readDyMControls.H"
        #include "CourantNo.H"

        // readDyMControls reads maxCo again
        maxCo = min(maxCo, populationBalance->realizableCo());
        #include "setDeltaT.H"

        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        // --- Pressure-velocity PIMPLE corrector loop
        while (solveFlow && pimple.loop())
        {
            if (pimple.firstIter() || moveMeshOuterCorrectors)
            {
                mesh.controlledUpdate();

                if (mesh.changing())
                {
                    MRF.update();

                    if (correctPhi)
                    {
                        phi = mesh.Sf() & Uf();
                        #include "correctPhi.H"
                        fvc::makeRelative(phi, U);
                    }

                    if (checkMeshCourantNo)
                    {
                        #include "meshCourantNo.H"
                    }
                }
            }

            #include "UEqn.H"

            while (pimple.correct())
            {
                #include "pEqn.H"
            }

            if (pimple.turbCorr())
            {
                laminarTransport.correct();
                turbulence->correct();
            }
        }

        if (transportT)
        {
            #include "TEqn.H"
        }
        else
        {
            T ==
                dimensionedScalar
                (
                    dimTemperature,
                    prescribedTemperature->value(runTime.value())
                );
        }

        #include "speciesEqns.H"

        populationBalance->solve();

        runTime.write();
        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
