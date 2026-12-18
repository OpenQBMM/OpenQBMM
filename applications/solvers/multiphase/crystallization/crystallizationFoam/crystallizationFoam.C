/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
    Copyright (C) 2019 OpenCFD Ltd.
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

Application
    crystallizationFoam

Description
    Transient incompressible flow solver coupled to run-time selectable
    crystallization population balance models, temperature (transported or
    prescribed), solute concentration, and optional dissolved impurity
    species.

    Supported populationBalanceModel selections (from
    libcrystallizationModels):
      - crystal: univariate crystal size distribution L;
      - crysImpurityPopulationBalance: bivariate (L, z) crystal/impurity PBE
        with single dissolved impurity Ci;
      - crysImpurityPopulationBalanceX: bivariate (L, x) normalized-impurity
        CGQMOM PBE with single dissolved impurity Ci;
      - crysDualImpurityPopulationBalance: reduced trivariate (L, z1, z2)
        crystal PBE with two dissolved impurities Ci1 and Ci2;
      - twoPopulationBalanceSystem: coupled single-crystal and agglomerate
        univariate populations.

    Flow solving can be disabled for frozen-flow or batch cases by setting
    solveFlow false in the PIMPLE dictionary; temperature can either be
    transported (temperatureMode transport, default) or imposed via a
    Function1 profile (temperatureMode prescribed).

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
#include "crystallizationPopulationBalanceModel.H"
#include "solutionSaturationModel.H"
#include "Function1.H"

#include <cmath>

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Transient incompressible flow solver coupled to crystallization "
        "population balance, temperature, solute and optional impurity "
        "transport."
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

    if (LTS)
    {
        FatalErrorInFunction
            << "crystallizationFoam requires a single global time step so "
            << "that crystal and dissolved-species transfers remain "
            << "conservative; local time stepping is not supported."
            << exit(FatalError);
    }

    const word velocityDdtScheme
    (
        mesh.ddtScheme("ddt(" + U.name() + ')')
    );

    if (mesh.dynamic() && velocityDdtScheme != "Euler")
    {
        FatalErrorInFunction
            << "A dynamic mesh requires ddt(U) Euler in system/fvSchemes "
            << "so that meshPhi matches the Euler update of moments and "
            << "species, but the selected scheme is '" << velocityDdtScheme
            << "'." << exit(FatalError);
    }

    #include "CourantNo.H"
    maxCo = min(maxCo, populationBalance->realizableCo());
    #include "setInitialDeltaT.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readDyMControls.H"
        #include "CourantNo.H"
        // readDyMControls reloads maxCo from controlDict each step.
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

        if (temperatureMode == "transport")
        {
            #include "TEqn.H"
        }
        else
        {
            const scalar imposedTemperature =
                prescribedTemperature->value(runTime.value());

            if
            (
                !std::isfinite(imposedTemperature)
             || imposedTemperature <= 0
            )
            {
                FatalErrorInFunction
                    << "prescribedTemperature must be finite and positive, "
                    << "but is " << imposedTemperature << " K at t = "
                    << runTime.value() << " s." << exit(FatalError);
            }

            T = dimensionedScalar
            (
                "prescribedTemperature",
                dimTemperature,
                imposedTemperature
            );
            T.correctBoundaryConditions();
        }

        #include "updateSaturation.H"

        populationBalance->solve();

        #include "CEqn.H"
        #include "CiEqns.H"

        populationBalance->postSpeciesUpdate();

        runTime.write();
        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
