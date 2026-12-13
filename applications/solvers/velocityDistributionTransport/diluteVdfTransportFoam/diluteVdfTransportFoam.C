/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2019 OpenFOAM Foundation
    Copyright (C) 2019 Jeffrey Heylmun
    Copyright (C) 2020-2026 Alberto Passalacqua
-------------------------------------------------------------------------------
02-09-2019 Jeffrey Heylmun: Added Solution of moment trasporport as well as the
                            coupling of the continuous phase with the velocity
                            abscissae.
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
    diluteVdfTransportFoam

Description
    Transient solver for a continuous phase coupled to a dilute dispersed
    phase through the interfacial momentum exchange: drag and, where the
    case selects them, lift, wall lubrication and turbulent dispersion.

    The dispersed phase is described by its velocity distribution, whose
    moments are transported by a quadrature-based moment method. The
    continuous phase, of volume fraction one minus that of the dispersed
    phase, is solved in a PIMPLE loop; the velocities of the quadrature
    nodes are then updated by the interfacial forces.

    No energy equation is solved and the virtual mass is not modelled: the
    solver stops at its start where phaseProperties sets solveEnergy on, or
    selects a heatTransfer or a virtualMass model other than none.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "PhaseCompressibleTurbulenceModel.H"
#include "pimpleControl.H"
#include "fvOptions.H"
#include "constants.H"
#include "phaseModel.H"
#include "vdfPhaseModel.H"
#include "orderedPhasePair.H"
#include "dragModel.H"
#include "liftModel.H"
#include "wallLubricationModel.H"
#include "turbulentDispersionModel.H"

// The phases and the models of the private libraries of the vdf solvers
using Foam::vdf::phaseModel;
using Foam::vdf::vdfPhaseModel;
using Foam::vdf::phasePair;
using Foam::vdf::orderedPhasePair;
using Foam::vdf::dragModel;
using Foam::vdf::liftModel;
using Foam::vdf::wallLubricationModel;
using Foam::vdf::turbulentDispersionModel;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Transient solver which couples a continuous phase with a dilute "
        "dispersed phase through momentum exchange terms."
    );

    #include "postProcess.H"

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createControl.H"
    #include "createFields.H"
    #include "createFieldRefs.H"
    #include "createTimeControls.H"
    #include "contErrs.H"
    #include "CourantNos.H"
    #include "setInitialDeltaT.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readTimeControls.H"
        #include "CourantNos.H"
        #include "setDeltaT.H"

        runTime++;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        phase2->solve();
        alpha1 = 1.0 - alpha2;
        alphaPhi1 = fvc::interpolate(alpha1)*phi1;
        alphaRhoPhi1 = fvc::interpolate(rho1)*alphaPhi1;

        #include "momentumSources.H"

        while (pimple.loop())
        {
            #include "UEqn.H"

            // --- Pressure corrector loop
            while (pimple.correct())
            {
                #include "correctContErrs.H"
                #include "pEqn.H"
            }

            if (pimple.turbCorr())
            {
                phase1->correct();
                phase1->turbulence().correct();
            }
        }
        #include "vEqns.H"

        runTime.write();

        Info<< "ExecutionTime = " << runTime.elapsedCpuTime() << " s"
            << "  ClockTime = " << runTime.elapsedClockTime() << " s"
            << nl << endl;
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
