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
    Test-BubbleMassTransfer

Description
    Checks the mass and heat transfer between the bubbles of
    kineticBubbleFoam and the liquid, in the order of the solver: the
    liquid takes the dissolving species implicitly, the nodes give up what
    it took, the species of the nodes that vanish go to it, its energy
    takes the heat and the enthalpy of the mass it receives, the nodes relax
    to its temperature, and its volume fraction takes the volume of the
    mass.

    Bubbles of carbon dioxide and nitrogen of 1, 2 and 3 mm, of pure carbon
    dioxide, half and half, and a tenth of it, at 290, 330 and 360 K, are at
    rest in water at 300 K without carbon dioxide, in a column of cells.
    Carbon dioxide dissolves with a solubility of 0.83 at the rate
    k_L a/alpha = 50 1/s; nitrogen does not dissolve; the heat relaxes the
    nodes at 100 1/s. The test runs 2000 steps of 1 ms.

    - At every step the carbon dioxide (to 1e-11), the total mass and the
      energy (to 1e-12) of the column are conserved, and the nitrogen of
      every node is unchanged (to 1e-12). The tolerance of the carbon
      dioxide is that of the round-off of the masses of the phases it is a
      small part of, accumulated over the steps.
    - The node of pure carbon dioxide dissolves entirely: its weight is zero
      in every cell with bubbles.
    - At the end every other node is in equilibrium with the liquid: the
      concentration of carbon dioxide in its gas times the solubility is
      that of the liquid (to 1e-6, after a hundred relaxation times).

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "continuousPhase.H"
#include "dispersedPhase.H"
#include "basicSpecieMixture.H"
#include "thermodynamicConstants.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- The bump of the number densities at a height y of the unit column
scalar bump(const scalar y)
{
    const scalar centre = 0.4;
    const scalar width = 0.4;
    const scalar d = y - centre;

    if (mag(d) >= 0.5*width)
    {
        return 0;
    }

    return sqr(Foam::cos(constant::mathematical::pi*d/width));
}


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

    // The species of the gas, CO2 and N2, and of the liquid, H2O and CO2
    const label CO2g = bubbles.composition().species().find("CO2");
    const label N2g = bubbles.composition().species().find("N2");
    const label CO2l = liquid.composition().species().find("CO2");

    const scalarList W({44.01, 28.0134});
    const scalarList Cps({846, 1040});
    const scalar Tstd = 298.15;
    const scalar RR = constant::thermodynamic::RR;

    const scalar p0 = bubbles.thermo().p()[0];

    const scalarList diameters({1e-3, 2e-3, 3e-3});
    const scalarList alphas({0.033, 0.034, 0.033});
    const scalarList temperatures({290, 330, 360});
    const scalarList YCO2({1.0, 0.5, 0.1});

    auto rhoOf = [&](const scalar Y1, const scalar T)
    {
        return p0/(RR*T*(Y1/W[0] + (1 - Y1)/W[1]));
    };

    scalarList masses(3);
    scalarList numbers(3);
    scalarList enthalpies(3);

    forAll(diameters, nodei)
    {
        const scalar V = constant::mathematical::pi/6.0*pow3(diameters[nodei]);

        masses[nodei] = rhoOf(YCO2[nodei], temperatures[nodei])*V;
        numbers[nodei] = alphas[nodei]/V;
        enthalpies[nodei] =
            (YCO2[nodei]*Cps[0] + (1 - YCO2[nodei])*Cps[1])
           *(temperatures[nodei] - Tstd);
    }

    velocityQuadratureApproximation& quadrature =
        mesh.lookupObjectRef<velocityQuadratureApproximation>
        (
            IOobject::groupName("quadratureProperties", bubbles.name())
        );

    volVelocityMomentFieldSet& moments = quadrature.moments();
    const labelListList& orders = quadrature.momentOrders();

    const scalar yMin = gMin(mesh.points().component(vector::Y)());
    const scalar yMax = gMax(mesh.points().component(vector::Y)());

    auto bumpOf = [&](const label celli)
    {
        return bump((mesh.C()[celli].y() - yMin)/(yMax - yMin));
    };

    // The bubbles at rest
    forAll(mesh.C(), celli)
    {
        const scalar b = bumpOf(celli);

        forAll(moments, mi)
        {
            const labelList& order = orders[mi];
            scalar m = 0;

            if (order[4] + order[5] + order[6] == 0)
            {
                forAll(numbers, nodei)
                {
                    m +=
                        b*numbers[nodei]
                       *pow(masses[nodei], order[0])
                       *pow(enthalpies[nodei], order[1])
                       *pow(YCO2[nodei], order[2])
                       *pow(1 - YCO2[nodei], order[3]);
                }
            }

            moments[mi][celli] = m;
        }
    }

    forAll(moments, mi)
    {
        moments[mi].correctBoundaryConditions();
    }

    quadrature.updateQuadrature();
    bubbles.correct();

    forAll(quadrature.nodes(), nodei)
    {
        bubbles.U(nodei) = bubbles.UT(nodei);
    }

    liquid.setAlpha(bubbles);

    // The index of the node of pure carbon dioxide in every cell, -1 where
    // there is none
    auto pureNode = [&](const label celli)
    {
        label best = 0;

        forAll(quadrature.nodes(), nodei)
        {
            if
            (
                mag(quadrature.nodes()[nodei].abscissae()[0][celli] - masses[0])
              < mag(quadrature.nodes()[best].abscissae()[0][celli] - masses[0])
            )
            {
                best = nodei;
            }
        }

        return best;
    };

    labelList pure(mesh.nCells(), -1);

    forAll(pure, celli)
    {
        if (bumpOf(celli) > 1e-6)
        {
            pure[celli] = pureNode(celli);
        }
    }

    // The liquid at 300 K
    volScalarField& TL = liquid.thermo().T();
    TL == dimensionedScalar(dimTemperature, 300);
    liquid.thermo().he() = liquid.thermo().he(liquid.thermo().p(), TL);
    liquid.thermo().correct();

    // The totals of the column: carbon dioxide, mass and energy [kg, kg, J]
    auto totals = [&]()
    {
        scalar CO2 = 0;
        scalar mass = 0;
        scalar energy = 0;

        forAll(mesh.C(), celli)
        {
            const scalar V = mesh.V()[celli];
            const scalar liquidMass = liquid.alphaRho()[celli];

            CO2 += liquidMass*liquid.composition().Y(CO2l)[celli]*V;
            mass += liquidMass*V;
            energy += liquidMass*liquid.thermo().he()[celli]*V;

            forAll(quadrature.nodes(), nodei)
            {
                const volVelocityNode& node = quadrature.nodes()[nodei];

                const scalar nodeMass =
                    node.weight()[celli]*node.abscissae()[0][celli];

                CO2 += nodeMass*node.abscissae()[2 + CO2g][celli]*V;
                mass += nodeMass*V;
                energy += nodeMass*node.abscissae()[1][celli]*V;
            }
        }

        return Vector<scalar>(CO2, mass, energy);
    };

    // The mass of nitrogen of every node per unit volume
    auto nitrogen = [&]()
    {
        List<scalarField> N2(quadrature.nodes().size());

        forAll(N2, nodei)
        {
            const volVelocityNode& node = quadrature.nodes()[nodei];

            N2[nodei] =
                node.weight().primitiveField()
               *node.abscissae()[0].primitiveField()
               *node.abscissae()[2 + N2g].primitiveField();
        }

        return N2;
    };

    const scalar solubility = 0.83;
    const scalar massRate = 50;
    const scalar heatRate = 100;
    const label nSteps = 2000;

    const Vector<scalar> initial(totals());
    const List<scalarField> N20(nitrogen());

    const scalar energyScale =
        gMax
        (
            mag
            (
                liquid.primitiveField()*liquid.rho().primitiveField()
               *liquid.thermo().he().primitiveField()
            )
        )*gSum(mesh.V());

    scalar CO2Drift = 0;
    scalar massDrift = 0;
    scalar energyDrift = 0;
    scalar N2Drift = 0;

    Info<< nl << "Carbon dioxide dissolving from the bubbles over " << nSteps
        << " steps of " << runTime.deltaTValue() << " s" << endl;

    for (label stepi = 0; stepi < nSteps; stepi++)
    {
        runTime++;

        bubbles.integratePressureWork();

        // The heat coefficient of every node, heatRate w m Cp [W/m^3/K],
        // and its mass transfer coefficient, massRate alpha [1/s]
        PtrList<volScalarField> Kh(quadrature.nodes().size());
        PtrList<volScalarField> Km(quadrature.nodes().size());

        forAll(Kh, nodei)
        {
            const volVelocityNode& node = quadrature.nodes()[nodei];

            Kh.set
            (
                nodei,
                new volScalarField
                (
                    IOobject::groupName("Kh", Foam::name(nodei)),
                    dimensionedScalar(inv(dimTime), heatRate)
                   *node.weight()*node.abscissae()[0]*bubbles.Cp(nodei)
                )
            );

            Km.set
            (
                nodei,
                new volScalarField
                (
                    IOobject::groupName("Km", Foam::name(nodei)),
                    dimensionedScalar(inv(dimTime), massRate)
                   *bubbles.alpha(nodei)
                )
            );
        }


        // The mass: the liquid, implicit, then the nodes
        PtrList<volScalarField> solubilities(1);
        solubilities.set
        (
            0,
            volScalarField::New
            (
                "k",
                mesh,
                dimensionedScalar(dimless, solubility)
            )
        );

        PtrList<volScalarField> S;
        PtrList<volScalarField> K;

        bubbles.massTransferShares
        (
            Km,
            solubilities,
            labelList({CO2g}),
            liquid.rho(),
            S,
            K
        );

        PtrList<volScalarField> SL(2);
        PtrList<volScalarField> KL(2);

        forAll(SL, j)
        {
            SL.set(j, 0*S[0]);
            KL.set(j, 0*K[0]);
        }

        SL[CO2l] = S[0];
        KL[CO2l] = K[0];

        liquid.solveSpecies(SL, KL);

        PtrList<volScalarField> YL(1);
        YL.set(0, new volScalarField(liquid.composition().Y(CO2l)));

        volScalarField H
        (
            IOobject("H", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(dimPower/dimVolume, 0)
        );

        PtrList<volScalarField> removed;

        // The species have the same enthalpies of formation in the two
        // phases: no heat of solution
        const scalarList dHc(bubbles.composition().species().size(), Zero);

        const volScalarField Gamma
        (
            bubbles.exchangeMass(YL, liquid.rho(), dHc, H, removed)
        );

        // The heat coefficients on the masses the exchange of mass left, as
        // the solver computes them
        const PtrList<volScalarField> Keffs
        (
            bubbles.heatExchangeCoefficients(Kh)
        );

        // The species of the nodes that vanished go to the liquid: carbon
        // dioxide to its carbon dioxide, nitrogen to its solvent
        PtrList<volScalarField> removedL(2);
        removedL.set(CO2l, new volScalarField(removed[CO2g]));
        removedL.set(liquid.inertIndex(), new volScalarField(removed[N2g]));

        liquid.addSpeciesMass(removedL);

        // The heat, implicit in the liquid, then the nodes
        volScalarField KSum(0*Keffs[0]);
        volScalarField KTSum(0*Keffs[0]*TL);

        forAll(Keffs, nodei)
        {
            KSum += Keffs[nodei];
            KTSum += Keffs[nodei]*bubbles.T(nodei);
        }

        liquid.solveEnergy(KSum, KTSum, H);

        bubbles.exchangeHeat(bubbles.heatExchangeShares(Keffs), TL);

        // The volume of the mass the liquid received is added to its volume
        // fraction; its mass is already in the liquid
        liquid += runTime.deltaT()*Gamma/liquid.rho();
        liquid.correctBoundaryConditions();
        liquid.correctFluxes();

        const Vector<scalar> now(totals());

        CO2Drift = max(CO2Drift, mag(now.x() - initial.x())/initial.x());
        massDrift = max(massDrift, mag(now.y() - initial.y())/initial.y());
        energyDrift =
            max(energyDrift, mag(now.z() - initial.z())/energyScale);

        const List<scalarField> N2(nitrogen());

        forAll(N2, nodei)
        {
            forAll(N2[nodei], celli)
            {
                if (bumpOf(celli) > 1e-6 && nodei != pure[celli])
                {
                    N2Drift =
                        max
                        (
                            N2Drift,
                            mag(N2[nodei][celli] - N20[nodei][celli])
                           /N20[nodei][celli]
                        );
                }
            }
        }
    }

    Info<< "    largest relative drift of the carbon dioxide " << CO2Drift
        << ", of the mass " << massDrift << ", of the energy " << energyDrift
        << " of its scale, of the nitrogen of a node " << N2Drift << endl;

    // The carbon dioxide is a small part of the mass, so that the round-off
    // of the masses of the phases, of order 1e-16 at every step, is of order
    // 1e-12 of it over the steps
    check
    (
        CO2Drift < 1e-11,
        "the carbon dioxide of the column is conserved at every step, to the "
        "round-off of the masses it is part of"
    );

    check
    (
        massDrift < 1e-12,
        "the mass of the column is conserved at every step"
    );

    check
    (
        energyDrift < 1e-12,
        "the energy of the column is conserved at every step"
    );

    check
    (
        N2Drift < 1e-12,
        "the nitrogen of every node is the one it had"
    );

    // The nodes at the end: the pure one gone, the others in equilibrium
    {
        const volScalarField& YCO2L = liquid.composition().Y(CO2l);

        label nGone = 0;
        label nPure = 0;
        scalar equilibrium = 0;

        forAll(mesh.C(), celli)
        {
            if (pure[celli] == -1)
            {
                continue;
            }

            nPure++;

            forAll(quadrature.nodes(), nodei)
            {
                const volVelocityNode& node = quadrature.nodes()[nodei];

                if (nodei == pure[celli])
                {
                    if (node.weight()[celli] == 0)
                    {
                        nGone++;
                    }

                    continue;
                }

                const scalar cL = liquid.rho()[celli]*YCO2L[celli];

                const scalar cStar =
                    solubility*bubbles.rho(nodei)[celli]
                   *node.abscissae()[2 + CO2g][celli];

                equilibrium = max(equilibrium, mag(cStar - cL)/cL);
            }
        }

        Info<< "    the node of pure carbon dioxide is gone in " << nGone
            << " of the " << nPure << " cells with bubbles; the others are "
            << "off the equilibrium with the liquid by at most "
            << equilibrium << " of its concentration" << endl;

        check
        (
            nPure > 0 && nGone == nPure,
            "the node of pure carbon dioxide dissolves entirely and is gone"
        );

        check
        (
            equilibrium < 1e-6,
            "the other nodes end in equilibrium with the liquid"
        );
    }

    Info<< nl << nTested - nFailed << " of " << nTested << " checks passed"
        << nl << endl;

    return nFailed ? 1 : 0;
}


// ************************************************************************* //
