/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2018 OpenFOAM Foundation
    Copyright (C) 2019-2026 Alberto Passalacqua
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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
    denseAGFoam

Description
    Solver for gas-particle flows with anisotropic Gaussian closures.

    The moments of order zero, one and two of the velocity distribution of
    the particles are transported with fluxes computed from an anisotropic
    Gaussian distribution of the velocity, which describes the dilute
    regime. A switching function weights the dilute and the dense solutions.

    The solver is under review: defects are known in its stress at a restart
    and in its tutorials, and its results are not validated.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "pimpleControl.H"
#include "fvOptions.H"
#include "twoPhaseSystem.H"
#include "PhaseCompressibleTurbulenceModel.H"
#include "kineticTheoryModel.H"
#include "fixedValueFvsPatchFields.H"

#include "fixedFluxPressureFvPatchScalarField.H"
#include "wallFvPatch.H"

// The phase system and the models of the private libraries of denseAGFoam
using Foam::denseAG::twoPhaseSystem;
using Foam::denseAG::phaseModel;
using Foam::denseAG::kineticTheoryModel;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
#include "MULES.H"
#include "subCycle.H"
#include "UniformField.H"

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Solver for gas-particle flows with anisotropic Gaussian closures."
    );
    argList::addNote
    (
        "The solver is under review: its results are not validated."
    );

    #include "postProcess.H"

    #include "setRootCase.H"

    Warning
        << "denseAGFoam is under review: defects are known in its stress "
        << "at a restart" << nl
        << "    and in its tutorials, and its results are not validated."
        << nl << endl;

    #include "createTime.H"
    #include "createMesh.H"
    #include "createControl.H"
    #include "createFields.H"
    #include "createFieldRefs.H"
    #include "createFvOptions.H"
    #include "createTimeControls.H"
    #include "CourantNos.H"
    #include "setInitialDeltaT.H"

    Switch implicitPhasePressure
    (
        mesh.solverDict(alpha1.name()).lookupOrDefault<Switch>
        (
            "implicitPhasePressure", false
        )
    );

    #include "pU/createDDtU.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readTimeControls.H"
        #include "CourantNos.H"
        #include "setDeltaT.H"

        runTime++;
        Info<< "Time = " << runTime.timeName() << nl << endl;

        AGmodel.transportMoments();
        alpha2 = 1.0 - alpha1;
        alpha2.correctBoundaryConditions();

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
            tmp<surfaceScalarField> h2fTmp(AGmodel.h2f());
            const surfaceScalarField& h2f = h2fTmp();

            #include "contErrs.H"

            #include "alphaEqn.H"
            fluid.correct();

			#include "pU/UEqns.H"
            if (solveP_rgh)
            {
                #include "pU/p_rghEqn.H"
            }
            else
            {
                #include "pU/pEqn.H"
            }

            #include "pU/DDtU.H"

            if (pimple.turbCorr())
            {
				fluid.correctTurbulence();
            }
        }

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;

        runTime.write();

    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
