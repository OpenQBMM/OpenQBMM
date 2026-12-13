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


Application
    Test-BubbleReaction

Description
    Checks the reactions of the gas of the bubbles of kineticBubbleFoam
    (dispersedPhase::react) against their exact solution. A gas A turns into
    B by A = 2B at the constant rate k = 0.2 1/s, B of half the molar mass
    of A, so that the reaction conserves the mass; nitrogen does not react.
    The three species have the heat capacity 1000 J/kg/K, and A the heat of
    formation 2e5 J/kg. Three nodes of 1, 2 and 3 mm, of pure A at 300 K,
    of half A, a fifth B and the rest nitrogen at 350 K, and of a tenth A,
    a tenth B and the rest nitrogen at 400 K, are at rest in every cell and
    react for twenty steps of 0.1 s, nothing else acting on them. At every
    step every node:

    - keeps its mass;
    - has its mass fraction of A decay as Y_A(0) exp(-k t), B gain what A
      loses and nitrogen unchanged;
    - has its temperature rise by 2e5 (Y_A(0) - Y_A(t))/1000, its total
      enthalpy conserved;
    - has the density of the perfect gas of its composition and temperature,
      the number of its moles grown by the reaction, and the diameter of
      its mass at that density.

    These agree with the exact solution to 1e-7, a margin over the relative
    tolerance 1e-10 of the ODE solver of the chemistry, the mass to 1e-12.
    Inverted again at the end, the moments give the same compositions and
    temperatures (to 1e-10): they carry what the nodes reacted to.

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "continuousPhase.H"
#include "dispersedPhase.H"
#include "thermodynamicConstants.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    IOdictionary phaseProperties
    (
        IOobject
        (
            "phaseProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const wordList phases(phaseProperties.get<wordList>("phases"));

    continuousPhase liquid(mesh, phaseProperties, phases[1]);
    dispersedPhase bubbles(mesh, phaseProperties, phases[0]);

    label nTested = 0;
    label nFailed = 0;

    auto check = [&](const bool passed, const string& what)
    {
        nTested++;

        if (passed)
        {
            Info<< "  passed: " << what.c_str() << endl;
        }
        else
        {
            nFailed++;
            Info<< "  FAILED: " << what.c_str() << endl;
        }
    };

    const scalar pi = constant::mathematical::pi;
    const scalar RR = constant::thermodynamic::RR;

    // The gas: A, B and nitrogen, the rate and the heat of the reaction
    const scalarList W({40, 20, 28.0134});
    const scalar Cp = 1000;
    const scalar Tstd = 298.15;
    const scalar k = 0.2;
    const scalar HfA = 2e5;
    const scalar p = bubbles.thermo().p()[0];

    // The nodes
    const scalarList diameters({1e-3, 2e-3, 3e-3});
    const scalarList alphas({0.033, 0.034, 0.033});
    const scalarList temperatures({300, 350, 400});
    const List<scalarList> compositions
    ({
        scalarList({1.0, 0.0, 0.0}),
        scalarList({0.5, 0.2, 0.3}),
        scalarList({0.1, 0.1, 0.8})
    });

    auto density = [&](const scalarList& Y, const scalar T)
    {
        scalar sumYbyW = 0;

        forAll(Y, j)
        {
            sumYbyW += Y[j]/W[j];
        }

        return p/(RR*T*sumYbyW);
    };

    scalarList masses(3);
    scalarList numbers(3);
    scalarList enthalpies(3);

    forAll(diameters, nodei)
    {
        const scalar V = pi/6.0*pow3(diameters[nodei]);

        masses[nodei] =
            density(compositions[nodei], temperatures[nodei])*V;
        numbers[nodei] = alphas[nodei]/V;
        enthalpies[nodei] = Cp*(temperatures[nodei] - Tstd);
    }

    velocityQuadratureApproximation& quadrature =
        mesh.lookupObjectRef<velocityQuadratureApproximation>
        (
            IOobject::groupName("quadratureProperties", bubbles.name())
        );

    volVelocityMomentFieldSet& moments = quadrature.moments();
    const labelListList& orders = quadrature.momentOrders();

    // The same bubbles in every cell, at rest
    forAll(moments, mi)
    {
        const labelList& order = orders[mi];
        scalar m = 0;

        forAll(numbers, nodei)
        {
            scalar term =
                numbers[nodei]
               *Foam::pow(masses[nodei], order[0])
               *Foam::pow(enthalpies[nodei], order[1]);

            for (label j = 0; j < 3; j++)
            {
                term *= Foam::pow(compositions[nodei][j], order[j + 2]);
            }

            for (label cmpt = 0; cmpt < 3; cmpt++)
            {
                term *= order[cmpt + 5] > 0 ? 0 : 1;
            }

            m += term;
        }

        moments[mi].primitiveFieldRef() = m;
        moments[mi].correctBoundaryConditions();
    }

    quadrature.updateQuadrature();
    bubbles.correct();

    check
    (
        bubbles.reacting(),
        "the gas of the bubbles reacts, its case having the chemistry of "
        "phase " + bubbles.name()
    );

    // The node of the quadrature of each node of the construction,
    // identified by its mass (to 1e-9)
    labelList nodeOf(3, -1);

    forAll(masses, i)
    {
        forAll(quadrature.nodes(), nodei)
        {
            const scalar mi = quadrature.nodes()[nodei].abscissae()[0][0];

            if (mag(mi - masses[i]) < 1e-9*masses[i])
            {
                nodeOf[i] = nodei;
            }
        }
    }

    check
    (
        min(nodeOf) >= 0,
        "the quadrature has the three nodes of the bubbles set"
    );

    if (min(nodeOf) < 0)
    {
        return 1;
    }

    // Twenty steps of a tenth of a second
    runTime.setDeltaT(0.1);
    const label nSteps = 20;

    scalar massError = 0;
    scalar decayError = 0;
    scalar balanceError = 0;
    scalar heatError = 0;
    scalar densityError = 0;
    scalar diameterError = 0;

    for (label stepi = 1; stepi <= nSteps; stepi++)
    {
        runTime++;
        bubbles.react();

        const scalar t = stepi*runTime.deltaTValue();

        forAll(masses, i)
        {
            const label nodei = nodeOf[i];
            const volVelocityNode& node = quadrature.nodes()[nodei];

            const scalarList& Y0 = compositions[i];
            const scalar YA = Y0[0]*Foam::exp(-k*t);

            const scalarList Y({YA, Y0[1] + Y0[0] - YA, Y0[2]});
            const scalar T = temperatures[i] + HfA*(Y0[0] - YA)/Cp;
            const scalar rho = density(Y, T);
            const scalar d = Foam::cbrt(6*masses[i]/(pi*rho));

            forAll(mesh.C(), celli)
            {
                massError =
                    max
                    (
                        massError,
                        mag(node.abscissae()[0][celli] - masses[i])/masses[i]
                    );

                if (Y0[0] > 0)
                {
                    decayError =
                        max
                        (
                            decayError,
                            mag(bubbles.Y(nodei, 0)[celli] - YA)/Y0[0]
                        );
                }

                balanceError =
                    max
                    (
                        balanceError,
                        max
                        (
                            mag(bubbles.Y(nodei, 1)[celli] - Y[1]),
                            mag(bubbles.Y(nodei, 2)[celli] - Y[2])
                        )
                    );

                heatError =
                    max
                    (
                        heatError,
                        mag(bubbles.T(nodei)[celli] - T)
                       /max(T - temperatures[i], SMALL)
                    );

                densityError =
                    max
                    (
                        densityError,
                        mag(bubbles.rho(nodei)[celli] - rho)/rho
                    );

                diameterError =
                    max
                    (
                        diameterError,
                        mag(bubbles.d(nodei)[celli] - d)/d
                    );
            }
        }
    }

    const scalar tEnd = nSteps*runTime.deltaTValue();

    Info<< nl << "Over " << nSteps << " steps of " << runTime.deltaTValue()
        << " s, to " << tEnd << " s, the largest relative errors:" << nl
        << "    of the mass of a node " << massError << nl
        << "    of the decay of A " << decayError << nl
        << "    of B and nitrogen " << balanceError << nl
        << "    of the rise of the temperature " << heatError << nl
        << "    of the density " << densityError << nl
        << "    of the diameter " << diameterError << nl
        << "    at the end the node of pure A has Y_A "
        << bubbles.Y(nodeOf[0], 0)[0] << ", T " << bubbles.T(nodeOf[0])[0]
        << " K, d " << bubbles.d(nodeOf[0])[0] << " m" << endl;

    check
    (
        massError < 1e-12,
        "every node keeps its mass"
    );

    check
    (
        decayError < 1e-7,
        "the mass fraction of A decays as exp(-k t) in every node"
    );

    check
    (
        balanceError < 1e-7,
        "B gains what A loses and the nitrogen stays as it was"
    );

    check
    (
        heatError < 1e-7,
        "the temperature rises by the heat of the reaction over the heat "
        "capacity, the total enthalpy of every node conserved"
    );

    check
    (
        densityError < 1e-7 && diameterError < 1e-7,
        "the density is that of a perfect gas of the composition and the "
        "temperature of the node, and the bubbles grow with its volume"
    );

    // The moments carry what the nodes became: inverted again, they give
    // the same nodes
    {
        List<scalarList> before(3, scalarList(3));

        forAll(masses, i)
        {
            forAll(before[i], j)
            {
                before[i][j] = bubbles.Y(nodeOf[i], j)[0];
            }
        }

        scalarList Tbefore(3);

        forAll(masses, i)
        {
            Tbefore[i] = bubbles.T(nodeOf[i])[0];
        }

        quadrature.updateQuadrature();
        bubbles.correct();

        scalar largest = 0;

        forAll(masses, i)
        {
            forAll(before[i], j)
            {
                largest =
                    max
                    (
                        largest,
                        mag(bubbles.Y(nodeOf[i], j)[0] - before[i][j])
                    );
            }

            largest =
                max
                (
                    largest,
                    mag(bubbles.T(nodeOf[i])[0] - Tbefore[i])/Tbefore[i]
                );
        }

        Info<< nl << "The moments inverted again: the largest change of a "
            << "mass fraction or a relative change of a temperature of a node "
            << largest << endl;

        check
        (
            largest < 1e-10,
            "the moments carry the compositions and enthalpies the nodes "
            "reacted to"
        );
    }

    Info<< nl << nTested - nFailed << " of " << nTested << " checks passed"
        << nl << endl;

    return nFailed ? 1 : 0;
}


// ************************************************************************* //
