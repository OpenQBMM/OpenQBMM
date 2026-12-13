/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2017 OpenFOAM Foundation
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
    mixingReactingFoam

Description
    Transient solver for the turbulent flow of a fluid whose composition and
    temperature are given by a mixing model: a mixture fraction, and the
    compositions and the enthalpy conditioned on it, mixed and reacted in
    the environments of a quadrature, in place of the transport equations of
    the species and of the energy.

    The flow is solved as in rhoReactingBuoyantFoam: the continuity
    equation, the momentum equation and a pressure equation for p_rgh in a
    PIMPLE loop. The thermophysical model is a rhoThermo selected at run
    time: a perfect gas, a liquid of constant density or a perfect fluid, of
    one species or a reacting mixture. No energy equation is solved. The
    mixing model sets the composition and the temperature of the
    thermophysical model to the means over its environments, and its density
    to their mean density, which the pressure equation reads; with a mixing
    model that sets no temperature, the temperature keeps its initial value.

    The mixing model is solved once per time step, after the continuity
    equation, with the density that satisfies continuity with the mass flux
    transporting the moments: the moments of a mass-weighted distribution
    then stay realizable. A mixing model of a mixture fraction alone is
    transported by the volume flux, phi divided by the face density, and
    holds for a fluid of constant density.

    With frozenFlow on in the PIMPLE dictionary the flow is not solved: the
    velocity, the fluxes, the density and the turbulence keep their initial
    values and the mixing model alone advances, on a velocity field computed
    beforehand or given.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "rhoThermo.H"
#include "turbulentFluidThermoModel.H"
#include "pimpleControl.H"
#include "fvOptions.H"
#include "mixingModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    argList::addNote
    (
        "Transient solver for the turbulent flow of a fluid whose composition"
        " and temperature are those of a mixing model, with reaction in the"
        " environments of its quadrature."
    );

    #include "postProcess.H"

    #include "addCheckCaseOptions.H"
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"
    #include "createControl.H"
    #include "createTimeControls.H"
    #include "initContinuityErrs.H"
    #include "createFields.H"

    turbulence->validate();

    #include "compressibleCourantNo.H"
    #include "realizableCourantNo.H"
    #include "setInitialDeltaT.H"

    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< "\nStarting time loop\n" << endl;

    while (runTime.run())
    {
        #include "readTimeControls.H"
        #include "compressibleCourantNo.H"
        #include "realizableCourantNo.H"
        #include "setDeltaT.H"

        ++runTime;

        Info<< "Time = " << runTime.timeName() << nl << endl;

        const bool frozenFlow =
            pimple.dict().getOrDefault<bool>("frozenFlow", false);

        if (!frozenFlow)
        {
            #include "rhoEqn.H"
        }

        // --- Pressure-velocity PIMPLE corrector loop
        while (pimple.loop())
        {
            // The mixing model advances once per time step, with the density
            // the continuity equation has just given
            if (pimple.firstIter())
            {
                phiByRho = phi/fvc::interpolate(rho);
                mixing->solve();
            }

            if (!frozenFlow)
            {
                #include "UEqn.H"

                // --- Pressure corrector loop
                while (pimple.correct())
                {
                    #include "pEqn.H"
                }

                if (pimple.turbCorr())
                {
                    turbulence->correct();
                }
            }
        }

        if (!frozenFlow)
        {
            rho = thermo.rho();
        }

        runTime.write();

        runTime.printExecutionTime(Info);
    }

    Info<< "End\n" << endl;

    return 0;
}


// ************************************************************************* //
