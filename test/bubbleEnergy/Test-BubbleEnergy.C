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
    Test-BubbleEnergy

Description
    Checks the dispersed phase of kineticBubbleFoam when it transports
    the enthalpy of the bubbles, conditioned on their mass: the temperature,
    density, volume fraction and diameter of every quadrature node, the
    temperature and density of the phase, and the sources of the enthalpy
    of the nodes.

    The gas is a perfect gas of constant heat capacity, air (case,
    caseLaplace) or hydrogen (caseHydrogen), so that the density of a node
    at temperature T is p W/(R T), W the molar mass of the thermo. Three
    nodes of 1, 2 and 3 mm at 290, 330 and 360 K have number densities that
    are a cosine bump along a column of cells, velocities of their own, and
    the enthalpy the thermo gives their temperature. Every quantity below is
    then known in closed form; the fields agree with it to a relative 1e-10,
    the round-off of the inversion, unless another tolerance is given.

    - Every node has the temperature of its enthalpy and the density of the
      perfect gas at that temperature.
    - The volume fraction and the diameter of every node are those of its
      mass at that density.
    - The temperature of the phase is the mass-weighted mean of those of the
      nodes; its density is the mass of the nodes over their volume, equal
      to the density of the gas at that temperature.
    - In the cells without bubbles the nodes have the temperature of the
      phase, exactly.
    - At a pressure higher by a fifth every node is denser by a fifth and
      smaller in volume by as much; its mass and temperature are unchanged.
    - Heat exchange with the liquid at 350 K, with a coefficient that relaxes
      every node at the rate 100 1/s, in the order of the solver: the liquid
      with the exchange implicit, then the nodes. The share by which a node
      relaxes is 1 - exp(-K dt/(m Cp)), at most one (to 1e-12); the
      difference between the temperature of every node and the final one of
      the liquid falls by exp(-100 dt); the energy of the column is
      conserved to 1e-13 of its scale.
    - Work of the pressure along the paths of the nodes: in a hydrostatic
      liquid column the enthalpy of a node changes by dt U & grad(p)/rho,
      and a pressure raised by dp over the step adds dp/rho.
    - The volume that the heat of the pressure work gives a node per unit
      change of the pressure (pressureWorkVolume), alpha beta/(rho Cp),
      against the central difference of the volume fraction of the node in
      its enthalpy over its density (to 1e-6, the truncation error of the
      difference), and against alpha/(rho Cp T), its value for the perfect
      gas at p (to 1e-8).
    - With laplacePressure in the dictionary of the gas (caseLaplace,
      surface tension 0.07 N/m) the gas of every node is at the pressure
      inside its bubbles, p + 4 sigma/d, with d the diameter of its mass at
      its density. The expected density is the fixed point of the equation
      of state and of that diameter, which the test iterates to a relative
      change of 1e-15. The 1 mm nodes are then denser than the gas at p by
      more than 2e-3, the density of the phase is the mass of the nodes over
      their volume, and pressureWorkVolume differs from alpha/(rho Cp T).
      Without the switch (case) every node has the density of the gas at p.
    - The temperature range of the thermo of the gas, TMin and TMax of the
      dictionary of the gas, 100 and 5000 K where it gives none: a node of a
      cell set to an enthalpy below that of the gas at TMin, or above that
      at TMax, by 1e-6 of the difference of the two, stops the run with the
      message of the range, which names the entries; within them it passes,
      and so does a node at 283.15 K, where hydrogen has the enthalpy
      -2.1e5 J/kg.

    Between an exchange that changes the nodes and the rebuilding of the
    moments from them, the transport, which inverts the moments, is refused
    with a fatal error.

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "continuousPhase.H"
#include "dispersedPhase.H"
#include "fluidThermo.H"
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

    Info<< nl << "The bubbles carry their enthalpy" << endl;

    check
    (
        bubbles.energy() && bubbles.enthalpyIndex() == 1,
        "the scalar besides the size is the enthalpy"
    );

    // The perfect gas of the case
    const scalar W = bubbles.thermo().W()()[0];
    const scalar Rgas = constant::thermodynamic::RR/W;

    Info<< "    molar mass of the gas " << W << " kg/kmol" << endl;

    volScalarField& p = bubbles.thermo().p();
    const scalar p0 = p[0];

    // The expected density of a node of mass m at T. With laplacePressure
    // the gas is at p + 4 sigma/d, sigma the surface tension of the case and
    // d the diameter of the mass at the density: the fixed point of the
    // equation of state and of d, iterated to a relative change of 1e-15
    const bool laplace = bubbles.laplacePressure();
    const scalar sigma = 0.07;

    auto rhoAt = [&](const scalar p, const scalar T, const scalar m)
    {
        scalar rho = p/(Rgas*T);

        if (!laplace)
        {
            return rho;
        }

        for (label iter = 0; iter < 100; iter++)
        {
            const scalar d =
                Foam::cbrt(6.0*m/(constant::mathematical::pi*rho));

            const scalar rhoNew = (p + 4.0*sigma/d)/(Rgas*T);
            const bool converged = mag(rhoNew - rho) <= 1e-15*rhoNew;

            rho = rhoNew;

            if (converged)
            {
                break;
            }
        }

        return rho;
    };

    Info<< "    the gas of the nodes at the pressure "
        << (laplace ? "inside its bubbles, p + 4 sigma/d" : "of the cell")
        << endl;

    // The nodes: 1, 2 and 3 mm of the gas at 290, 330 and 360 K, rising at
    // velocities of their own
    const scalarList diameters({1e-3, 2e-3, 3e-3});
    const scalarList alphas({0.033, 0.034, 0.033});
    const scalarList temperatures({290, 330, 360});
    const List<vector> velocities
    ({
        vector(0.01, 0.15, -0.02),
        vector(-0.01, 0.25, 0),
        vector(0.02, 0.3, 0.01)
    });

    scalarList masses(3);
    scalarList numbers(3);
    scalarList enthalpies(3);

    forAll(diameters, nodei)
    {
        const scalar V = constant::mathematical::pi/6.0*pow3(diameters[nodei]);
        const scalar rho = p0/(Rgas*temperatures[nodei]);

        masses[nodei] = rho*V;
        numbers[nodei] = alphas[nodei]/V;

        enthalpies[nodei] =
            bubbles.thermo().he
            (
                scalarField(1, p0),
                scalarField(1, temperatures[nodei]),
                labelList(1, Zero)
            )()[0];
    }

    Info<< "    enthalpies of the nodes " << enthalpies << " J/kg" << endl;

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

    forAll(mesh.C(), celli)
    {
        const scalar b = bumpOf(celli);

        forAll(moments, mi)
        {
            const labelList& order = orders[mi];
            scalar m = 0;

            forAll(numbers, nodei)
            {
                scalar mi2 =
                    b*numbers[nodei]
                   *pow(masses[nodei], order[0])
                   *pow(enthalpies[nodei], order[1]);

                for (label cmpt = 0; cmpt < 3; cmpt++)
                {
                    mi2 *= pow(velocities[nodei][cmpt], order[cmpt + 2]);
                }

                m += mi2;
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

    // The index of the node of a cell whose mass is that of node i of the
    // construction (to 1e-6), -1 if there is none
    auto nodeOf = [&](const label celli, const label i)
    {
        forAll(quadrature.nodes(), nodei)
        {
            if
            (
                mag
                (
                    quadrature.nodes()[nodei].abscissae()[0][celli]
                  - masses[i]
                ) < 1e-6*masses[i]
            )
            {
                return nodei;
            }
        }

        return label(-1);
    };

    // The largest relative errors of the fields of the nodes and of the
    // phase over the cells with bubbles, with p0 multiplied by pFactor; the
    // largest temperature difference [K] between nodes and phase in the
    // cells without bubbles
    struct errors
    {
        scalar T = 0, rho = 0, alpha = 0, d = 0, mass = 0;
        scalar Tphase = 0, rhoPhase = 0, empty = 0;
        scalar laplaceShare = 0;
        label nCompared = 0, nEmpty = 0;
        bool found = true;
    };

    auto measure = [&](const scalar pFactor)
    {
        errors e;

        forAll(mesh.C(), celli)
        {
            const scalar b = bumpOf(celli);

            if (b <= 0)
            {
                e.nEmpty++;

                forAll(quadrature.nodes(), nodei)
                {
                    e.empty =
                        max
                        (
                            e.empty,
                            mag
                            (
                                bubbles.T(nodei)[celli]
                              - bubbles.thermo().T()[celli]
                            )
                        );
                }

                continue;
            }

            if (b < 1e-6)
            {
                continue;
            }

            e.nCompared++;

            scalar mass = 0;
            scalar massT = 0;
            scalar volume = 0;

            forAll(masses, i)
            {
                const label nodei = nodeOf(celli, i);

                if (nodei == -1)
                {
                    e.found = false;
                    continue;
                }

                const scalar rhoi =
                    rhoAt(pFactor*p0, temperatures[i], masses[i]);

                const scalar Vi = masses[i]/rhoi;

                // The relative excess of the density of the node over that
                // of the gas at p, zero without the Laplace pressure
                e.laplaceShare =
                    max
                    (
                        e.laplaceShare,
                        rhoi*Rgas*temperatures[i]/(pFactor*p0) - 1
                    );
                const scalar di = Foam::cbrt(6.0*Vi/constant::mathematical::pi);

                e.T =
                    max
                    (
                        e.T,
                        mag(bubbles.T(nodei)[celli] - temperatures[i])
                       /temperatures[i]
                    );

                e.rho =
                    max
                    (
                        e.rho,
                        mag(bubbles.rho(nodei)[celli] - rhoi)/rhoi
                    );

                e.alpha =
                    max
                    (
                        e.alpha,
                        mag(bubbles.alpha(nodei)[celli] - b*numbers[i]*Vi)
                       /(b*numbers[i]*Vi)
                    );

                e.d = max(e.d, mag(bubbles.d(nodei)[celli] - di)/di);

                e.mass =
                    max
                    (
                        e.mass,
                        mag
                        (
                            bubbles.alpha(nodei)[celli]
                           *bubbles.rho(nodei)[celli]
                          - b*numbers[i]*masses[i]
                        )/(b*numbers[i]*masses[i])
                    );

                mass += b*numbers[i]*masses[i];
                massT += b*numbers[i]*masses[i]*temperatures[i];
                volume += b*numbers[i]*Vi;
            }

            const scalar Tmean = massT/mass;

            e.Tphase =
                max
                (
                    e.Tphase,
                    mag(bubbles.thermo().T()[celli] - Tmean)/Tmean
                );

            // The density of the phase is the mass of the nodes over their
            // volume; without the Laplace pressure every node is at p, and
            // it is also the density of the gas at the mean temperature
            e.rhoPhase =
                max
                (
                    e.rhoPhase,
                    max
                    (
                        mag(bubbles.rho()[celli] - mass/volume),
                        laplace
                      ? 0
                      : mag(bubbles.rho()[celli] - pFactor*p0/(Rgas*Tmean))
                    )/(mass/volume)
                );
        }

        return e;
    };

    Info<< nl << "The nodes and the phase at " << p0 << " Pa" << endl;

    {
        const errors e(measure(1));

        Info<< "    " << e.nCompared << " cells with bubbles, " << e.nEmpty
            << " without; largest relative errors: temperature " << e.T
            << ", density " << e.rho << ", volume fraction " << e.alpha
            << ", diameter " << e.d << nl
            << "    of the phase: temperature " << e.Tphase << ", density "
            << e.rhoPhase << "; nodes of the empty cells off the temperature "
            << "of the phase by " << e.empty << " K" << endl;

        Info<< "    the Laplace pressure makes the nodes denser than the gas "
            << "at p by up to " << e.laplaceShare << endl;

        check(e.found && e.nCompared > 0, "the nodes are recovered");
        check(e.T < 1e-10, "every node has the temperature of its enthalpy");
        check
        (
            e.rho < 1e-10,
            laplace
          ? "every node has the density of the gas at its temperature and "
            "the pressure inside its bubbles, p + 4 sigma/d of its mass at "
            "that density"
          : "every node has the density of the gas at its temperature and p"
        );
        check
        (
            laplace ? e.laplaceShare > 2e-3 : e.laplaceShare == 0,
            laplace
          ? "the Laplace pressure of the 1 mm bubbles, 280 Pa, makes them "
            "denser than the gas at p by 2.8e-3"
          : "no Laplace pressure: every node has the density of the gas at p"
        );
        check
        (
            max(e.alpha, e.d) < 1e-10,
            "the volume fraction and the diameter of every node are those of "
            "its mass at its density"
        );
        check
        (
            e.Tphase < 1e-10,
            "the temperature of the phase is the mean of the nodes over their "
            "mass"
        );
        check
        (
            e.rhoPhase < 1e-10,
            laplace
          ? "the density of the phase is the mass of the nodes over their "
            "volume"
          : "the density of the phase is the mass of the nodes over their "
            "volume, the density of the gas at that temperature"
        );
        check
        (
            e.nEmpty > 0 && e.empty == 0,
            "where there are no bubbles the nodes have the temperature of the "
            "phase"
        );
    }

    Info<< nl << "The same bubbles at a pressure higher by a fifth" << endl;

    {
        p *= 1.2;
        bubbles.correct();

        const errors e(measure(1.2));

        Info<< "    largest relative errors: temperature " << e.T
            << ", density " << e.rho << ", volume fraction " << e.alpha
            << ", mass " << e.mass << endl;

        check
        (
            e.rho < 1e-10 && e.alpha < 1e-10,
            laplace
          ? "every node has the density of the pressure inside its bubbles "
            "at the higher pressure and the volume of its mass at it"
          : "every node is denser by a fifth and smaller in volume by as much"
        );
        check
        (
            e.mass < 1e-10 && e.T < 1e-10,
            "the mass and the temperature of every node are as they were"
        );

        p /= 1.2;
    }

    // * * * * * * * * * * * The sources of the enthalpy * * * * * * * * * * //

    const scalar deltaT = runTime.deltaTValue();

    // The velocity of every node set to its velocity abscissa, the one the
    // moments carry; the liquid fills the volume the nodes leave
    forAll(quadrature.nodes(), nodei)
    {
        bubbles.U(nodei) = bubbles.UT(nodei);
    }

    liquid.setAlpha(bubbles);

    // The energy of the liquid and of the bubbles in the column [J]
    auto energy = [&]()
    {
        scalar E = 0;

        forAll(mesh.C(), celli)
        {
            scalar e = liquid.alphaRho()[celli]*liquid.thermo().he()[celli];

            forAll(quadrature.nodes(), nodei)
            {
                const volVelocityNode& node = quadrature.nodes()[nodei];

                e +=
                    node.weight()[celli]*node.abscissae()[0][celli]
                   *node.abscissae()[1][celli];
            }

            E += e*mesh.V()[celli];
        }

        return E;
    };

    // The largest energy density of the liquid times the volume of the
    // column: the scale of the round-off of the energy of the column
    auto energyScale = [&]()
    {
        return
            gMax
            (
                mag
                (
                    liquid.primitiveField()*liquid.rho().primitiveField()
                   *liquid.thermo().he().primitiveField()
                )
            )*gSum(mesh.V());
    };

    Info<< nl << "The heat from the liquid" << endl;

    {
        const scalar TLiquid = 350;
        const scalar rate = 100;

        volScalarField& TL = liquid.thermo().T();
        TL == dimensionedScalar(dimTemperature, TLiquid);
        liquid.thermo().he() =
            liquid.thermo().he(liquid.thermo().p(), TL);
        liquid.thermo().correct();

        // The coefficient of every node, rate w m Cp [W/m^3/K], so that every
        // node relaxes to the liquid at the rate given
        PtrList<volScalarField> Ks(quadrature.nodes().size());

        forAll(Ks, nodei)
        {
            const volVelocityNode& node = quadrature.nodes()[nodei];

            Ks.set
            (
                nodei,
                new volScalarField
                (
                    IOobject::groupName("K", Foam::name(nodei)),
                    dimensionedScalar(inv(dimTime), rate)
                   *node.weight()*node.abscissae()[0]*bubbles.Cp(nodei)
                )
            );
        }

        scalarList before(quadrature.nodes().size());

        runTime++;

        const scalar E0 = energy();

        List<scalarField> T0(quadrature.nodes().size());

        forAll(T0, nodei)
        {
            T0[nodei] = bubbles.T(nodei).primitiveField();
        }

        // The order of the solver: the work of the pressure (zero here), the
        // liquid with the exchange implicit, then the nodes relaxing to it
        bubbles.integratePressureWork();

        // The nodes now hold a change their moments do not, and an
        // operation that inverts the moments would discard it: it is
        // refused until the exchange of heat rebuilds them
        {
            const bool oldThrowing = FatalError.throwing(true);
            bool refused = false;

            try
            {
                bubbles.advect();
            }
            catch (const Foam::error&)
            {
                refused = true;
            }

            FatalError.throwing(oldThrowing);

            check
            (
                refused,
                "the transport is refused before the moments are rebuilt"
            );
        }

        // The bubbles of the case carry no composition: the evaporation
        // of a solvent into them is refused
        {
            const volScalarField cvStar("cvStar", 0*bubbles.thermo().rho());
            volScalarField enthalpy
            (
                IOobject("enthalpy", runTime.timeName(), mesh),
                mesh,
                dimensionedScalar(dimPower/dimVolume, Zero)
            );

            PtrList<volScalarField> blendWeights(quadrature.nodes().size());

            forAll(blendWeights, nodei)
            {
                blendWeights.set
                (
                    nodei,
                    volScalarField::New
                    (
                        "blendWeight",
                        mesh,
                        dimensionedScalar(dimless, 1)
                    )
                );
            }

            const bool oldThrowing = FatalError.throwing(true);
            bool refused = false;

            try
            {
                bubbles.evaporate
                (
                    0,
                    cvStar,
                    TL,
                    blendWeights,
                    2,
                    1,
                    0,
                    enthalpy
                );
            }
            catch (const Foam::error&)
            {
                refused = true;
            }

            FatalError.throwing(oldThrowing);

            check
            (
                refused,
                "the evaporation is refused for bubbles without a composition"
            );
        }

        const PtrList<volScalarField> Keffs
        (
            bubbles.heatExchangeCoefficients(Ks)
        );

        volScalarField KSum(0*Keffs[0]);
        volScalarField KTSum(0*Keffs[0]*TL);

        forAll(Keffs, nodei)
        {
            KSum += Keffs[nodei];
            KTSum += Keffs[nodei]*bubbles.T(nodei);
        }

        liquid.solveEnergy(KSum, KTSum);

        const scalarField TL1(TL.primitiveField());

        // The share by which every node relaxes over the step is
        // 1 - exp(-K dt/(w m Cp)), w m Cp the heat capacity of the node per
        // unit volume; it never exceeds one
        const PtrList<volScalarField> shares(bubbles.heatExchangeShares(Keffs));

        scalar shareError = 0;

        forAll(shares, nodei)
        {
            const volVelocityNode& node = quadrature.nodes()[nodei];
            const scalarField& w = node.weight().primitiveField();
            const scalarField& m = node.abscissae()[0].primitiveField();
            const scalarField Cpi(bubbles.Cp(nodei)().primitiveField());

            forAll(w, celli)
            {
                const scalar massCp = w[celli]*m[celli]*Cpi[celli];

                if (massCp > VSMALL && Ks[nodei][celli] > 0)
                {
                    shareError =
                        max
                        (
                            shareError,
                            mag
                            (
                                shares[nodei][celli]
                              + std::expm1(-Ks[nodei][celli]*deltaT/massCp)
                            )
                        );
                }

                shareError =
                    max(shareError, shares[nodei][celli] - scalar(1));
            }
        }

        check
        (
            shareError < 1e-12,
            "every node relaxes by 1 - exp(-K dt/(m Cp)), at most one"
        );

        const volScalarField Q(bubbles.exchangeHeat(shares, TL));

        const scalar E1 = energy();

        scalar TError = 0;

        forAll(mesh.C(), celli)
        {
            if (bumpOf(celli) < 1e-6)
            {
                continue;
            }

            forAll(T0, nodei)
            {
                const scalar expected =
                    TL1[celli]
                  + (T0[nodei][celli] - TL1[celli])*Foam::exp(-rate*deltaT);

                TError =
                    max
                    (
                        TError,
                        mag(bubbles.T(nodei)[celli] - expected)
                       /mag(T0[nodei][celli] - TL1[celli])
                    );
            }
        }

        const scalar EError = mag(E1 - E0)/energyScale();

        Info<< "    over a step of " << deltaT << " s at a rate of " << rate
            << " 1/s: largest error of the change of the temperature of a "
            << "node " << TError << nl
            << "    the heat the nodes received, " << gSum(Q.primitiveField()*mesh.V().field())
            << " W, the liquid gave up: the energy of the column changes by "
            << EError << " of its scale" << endl;

        check
        (
            TError < 1e-10,
            "every node relaxes to the temperature the liquid ends the step "
            "at by the share its rate gives it, 1 - exp(-rate dt)"
        );

        check
        (
            EError < 1e-13,
            "the heat the nodes receive is what the liquid gives up"
        );
    }

    Info<< nl << "The work of the pressure along the paths of the nodes"
        << endl;

    {
        PtrList<volScalarField> noHeat(quadrature.nodes().size());

        forAll(noHeat, nodei)
        {
            noHeat.set
            (
                nodei,
                volScalarField::New
                (
                    IOobject::groupName("K0", Foam::name(nodei)),
                    mesh,
                    dimensionedScalar(dimPower/dimVolume/dimTemperature, 0)
                )
            );
        }

        const volScalarField& TL = liquid.thermo().T();

        // A hydrostatic liquid column, steady, then raised by dp over a
        // step: the enthalpy of every node changes by
        // dt (dp/dt + U & grad(p))/rho, rho the density at the start
        const scalar g = 9.81;
        const scalar rhoL = liquid.rho()[0];

        auto measure = [&](const scalar dp, const word& what)
        {
            List<scalarField> h0(quadrature.nodes().size());
            List<scalarField> rho0(quadrature.nodes().size());

            forAll(h0, nodei)
            {
                h0[nodei] = bubbles.h(nodei).primitiveField();
                rho0[nodei] = bubbles.rho(nodei).primitiveField();
            }

            runTime++;

            if (dp != 0)
            {
                p == p + dimensionedScalar(dimPressure, dp);
            }

            bubbles.integratePressureWork();

            scalar error = 0;

            forAll(mesh.C(), celli)
            {
                if (bumpOf(celli) < 1e-6)
                {
                    continue;
                }

                forAll(h0, nodei)
                {
                    const scalar expected =
                        deltaT
                       *(
                           dp/deltaT
                         - rhoL*g*bubbles.U(nodei)[celli].y()
                        )/rho0[nodei][celli];

                    error =
                        max
                        (
                            error,
                            mag
                            (
                                bubbles.h(nodei)[celli] - h0[nodei][celli]
                              - expected
                            )/mag(expected)
                        );
                }
            }

            Info<< "    " << what.c_str() << ": largest relative error of "
                << "the change of the enthalpy of a node " << error << endl;

            return error;
        };

        forAll(p, celli)
        {
            p[celli] = p0 + rhoL*g*(yMax - mesh.C()[celli].y());
        }

        p.correctBoundaryConditions();
        bubbles.correct();

        const scalar errorRising = measure(0, "rising through the column");
        const scalar errorRaised = measure(1e3, "with the pressure raised");

        check
        (
            errorRising < 1e-10,
            "a node that rises through the column cools by the expansion of "
            "its gas, dh = dt U & grad(p)/rho"
        );

        check
        (
            errorRaised < 1e-10,
            "a pressure raised over the step adds dp/rho to it"
        );
    }

    Info<< nl << "The volume the work of the pressure gives a node" << endl;

    {
        // The change of volume fraction of a node per unit change of the
        // pressure through the heat dh = dp/rho of the pressure work,
        // alpha beta/(rho Cp): against the central difference of the volume
        // fraction in the enthalpy, with steps of 1e-5 Cp T, over rho, which
        // holds with the Laplace pressure as without it, and against
        // alpha/(rho Cp T), its value for the perfect gas at p
        bubbles.correct();

        const label nNodes = quadrature.nodes().size();
        const scalar eps = 1e-5;

        PtrList<volScalarField> V(nNodes);
        List<scalarField> dh(nNodes);
        List<scalarField> h0(nNodes);
        List<scalarField> rho0(nNodes);
        List<scalarField> perfect(nNodes);

        forAll(V, nodei)
        {
            V.set(nodei, bubbles.pressureWorkVolume(nodei));

            const scalarField Cpi(bubbles.Cp(nodei)().primitiveField());
            const scalarField& Ti = bubbles.T(nodei).primitiveField();

            h0[nodei] = bubbles.h(nodei).primitiveField();
            rho0[nodei] = bubbles.rho(nodei).primitiveField();
            dh[nodei] = eps*Cpi*Ti;
            perfect[nodei] =
                bubbles.alpha(nodei).primitiveField()
               /(rho0[nodei]*Cpi*Ti);
        }

        // The volume fractions of the nodes with every enthalpy moved by
        // share times dh
        auto alphasAt = [&](const scalar share)
        {
            forAll(V, nodei)
            {
                quadrature.nodes()[nodei].abscissae()[1].primitiveFieldRef() =
                    h0[nodei] + share*dh[nodei];
            }

            bubbles.correct();

            List<scalarField> alphas(nNodes);

            forAll(V, nodei)
            {
                alphas[nodei] = bubbles.alpha(nodei).primitiveField();
            }

            return alphas;
        };

        const List<scalarField> alphaPlus(alphasAt(1));
        const List<scalarField> alphaMinus(alphasAt(-1));
        alphasAt(0);

        scalar perfectError = 0;
        scalar differenceError = 0;

        forAll(mesh.C(), celli)
        {
            if (bumpOf(celli) < 1e-6)
            {
                continue;
            }

            forAll(V, nodei)
            {
                const scalar Vi = V[nodei][celli];

                const scalar difference =
                    (alphaPlus[nodei][celli] - alphaMinus[nodei][celli])
                   /(2*dh[nodei][celli]*rho0[nodei][celli]);

                perfectError =
                    max(perfectError, mag(Vi/perfect[nodei][celli] - 1));
                differenceError =
                    max(differenceError, mag(Vi/difference - 1));
            }
        }

        Info<< "    largest relative difference to alpha/(rho Cp T) "
            << perfectError << ", to the difference of the volume fraction "
            << differenceError << endl;

        check
        (
            differenceError < 1e-6,
            "the volume the work of the pressure gives a node is the change "
            "of its volume fraction with its enthalpy over its density"
        );

        check
        (
            laplace ? perfectError > 1e-6 : perfectError < 1e-8,
            laplace
          ? "with the Laplace pressure it is not that of the gas at p"
          : "for the perfect gas at p it is alpha/(rho Cp T)"
        );
    }

    Info<< nl << "The temperature range of the thermo of the gas" << endl;

    {
        // The range of the case, 100 to 5000 K where it gives none
        const dictionary& gasDict = phaseProperties.subDict(bubbles.name());
        const scalar TMin = gasDict.getOrDefault<scalar>("TMin", 100);
        const scalar TMax = gasDict.getOrDefault<scalar>("TMax", 5000);

        // A node of the cell of the most bubbles
        label celli = 0;

        forAll(mesh.C(), cellj)
        {
            if (bumpOf(cellj) > bumpOf(celli))
            {
                celli = cellj;
            }
        }

        const label nodei = 0;
        scalarField& h =
            quadrature.nodes()[nodei].abscissae()[1].primitiveFieldRef();
        const scalar h0 = h[celli];

        // The enthalpy of the gas at T and the pressure of the cell
        auto hAt = [&](const scalar T)
        {
            return
                bubbles.thermo().he
                (
                    scalarField(1, p[celli]),
                    scalarField(1, T),
                    labelList(1, celli)
                )()[0];
        };

        // Whether the node stops the run with the message of the range at
        // the enthalpy given, which it is then given back; the messages that
        // name the entries are counted, and the first is kept to be printed
        OStringStream firstMessage;
        label nStops = 0;
        label nNamed = 0;

        auto stops = [&](const scalar hNode)
        {
            h[celli] = hNode;

            const bool oldThrowing = FatalError.throwing(true);
            bool stopped = false;

            try
            {
                bubbles.correct();
            }
            catch (const Foam::error& err)
            {
                const string message(err.message());

                stopped =
                    message.find
                    (
                        "outside the temperature range of the thermo of the "
                        "gas"
                    ) != string::npos;

                if (stopped)
                {
                    nStops++;

                    if
                    (
                        message.find("TMin and TMax are entries of phase")
                     != string::npos
                    )
                    {
                        nNamed++;
                    }
                }

                if (firstMessage.str().empty())
                {
                    firstMessage << err;
                }
            }

            FatalError.throwing(oldThrowing);

            h[celli] = h0;
            bubbles.correct();

            return stopped;
        };

        const scalar hMin = hAt(TMin);
        const scalar hMax = hAt(TMax);
        const scalar dh = 1e-6*(hMax - hMin);

        Info<< "    TMin = " << TMin << " K, TMax = " << TMax << " K; "
            << "enthalpy of the gas at TMin " << hMin << " J/kg, at TMax "
            << hMax << " J/kg, at 283.15 K " << hAt(283.15) << " J/kg"
            << endl;

        check
        (
            !stops(hAt(283.15)),
            "a node at 283.15 K passes"
        );

        check
        (
            !stops(hMin + dh) && !stops(hMax - dh),
            "a node within the enthalpies of the gas at TMin and TMax passes"
        );

        check
        (
            stops(hMin - dh),
            "a node below the enthalpy of the gas at TMin stops the run"
        );

        check
        (
            stops(hMax + dh),
            "a node above the enthalpy of the gas at TMax stops the run"
        );

        check
        (
            nStops > 0 && nNamed == nStops,
            "the message names TMin and TMax as the entries"
        );

        Info<< "    the first message:" << nl << firstMessage.str().c_str()
            << endl;
    }

    Info<< nl << nTested - nFailed << " of " << nTested << " checks passed"
        << nl << endl;

    return nFailed ? 1 : 0;
}


// ************************************************************************* //
