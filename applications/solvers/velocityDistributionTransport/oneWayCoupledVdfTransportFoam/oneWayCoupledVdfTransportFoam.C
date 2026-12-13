/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2019 OpenFOAM Foundation
    Copyright (C) 2019 Jeffrey Heylmun
    Copyright (C) 2020-2026 Alberto Passalacqua
-------------------------------------------------------------------------------
29-4-2019 Jeffrey Heylmun:  Added moment transort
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
    oneWayCoupledVdfTransportFoam

Description
    Transient solver for the transport of the moments of the velocity
    distribution of a dispersed phase in a fluid of frozen velocity, which
    acts on the dispersed phase by drag alone (one-way coupling).

    The moments are transported by a quadrature-based moment method; the
    velocities of the quadrature nodes are then updated by the drag towards
    the velocity of the fluid and by gravity.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "phaseModel.H"
#include "vdfPhaseModel.H"
#include "dragModel.H"
#include "phasePair.H"
#include "orderedPhasePair.H"

// The phases and the models of the private libraries of the vdf solvers
using Foam::vdf::phaseModel;
using Foam::vdf::vdfPhaseModel;
using Foam::vdf::phasePair;
using Foam::vdf::orderedPhasePair;
using Foam::vdf::dragModel;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Solver for the moment transport of velocity based NDF coupled to "
        "a frozen velocity field by means of drag."
    );

    #include "postProcess.H"

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createControl.H"
    #include "createFields.H"
    #include "createTimeControls.H"

    scalar CoNum = 0.0;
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

        dilutePhase->solve();
        alphaFluid = 1.0 - dilutePhase();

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
