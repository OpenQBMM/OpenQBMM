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
    Test-BubbleComposition

Description
    Checks the dispersed phase of kineticBubbleFoam when it transports
    the composition of the bubbles as well as their enthalpy, both
    conditioned on their mass: every quadrature node has the temperature,
    density, heat capacity and transport of its own composition, and the
    phase the mass-weighted mean composition of its nodes.

    The gas is a mixture of carbon dioxide and nitrogen, perfect gases of
    constant heat capacity, so that the enthalpy of a node is
    sum_j Y_j Cp_j (T - 298.15) and its density p/(R T sum_j Y_j/W_j), in
    closed form. Three nodes of 1, 2 and 3 mm, of pure carbon dioxide, half
    and half, and a tenth of it, at 290, 330 and 360 K, have number
    densities that are a cosine bump along a column of cells. The fields
    agree with the closed form to a relative 1e-10, the round-off of the
    inversion, unless another tolerance is given.

    - Every node has the temperature its enthalpy and composition were built
      from, and the density of the mixture at that temperature.
    - The volume fraction and the diameter of every node are those of its
      mass at its density; its mass fractions sum to one (to 1e-12).
    - The composition of the phase is the mass-weighted mean of those of the
      nodes (to 1e-12); its temperature is that of the mean enthalpy at that
      composition, the mean of the temperatures of the nodes weighted by
      their heat capacities; its density is the mass of the nodes over their
      volume.
    - With nodeTransport, the viscosity, kinematic viscosity and
      conductivity of every node are those of its composition and
      temperature, mixed as the thermo of the case mixes its species (to
      1e-14): constant transport (case), viscosity and Prandtl number by
      mass and conductivity Cp mu/Pr; or Sutherland's (caseSutherland),
      coefficients by mass and Eucken's conductivity. They differ from those
      of the phase by more than 1e-2. The thermo of the phase, in which the
      nodes are evaluated, is given back its state exactly, old times
      included.
    - Heat exchange with the liquid at 350 K, relaxing every node at
      100 1/s, in the order of the solver: the difference between the
      temperature of every node and the final one of the liquid falls by
      exp(-100 dt), on the heat capacity of its composition, and the energy
      of the column is conserved to 1e-13 of its scale.
    - The temperature range of the thermo of the gas, TMin and TMax of the
      dictionary of the gas: 100 and 5000 K where it gives none (case), the
      range of the JANAF coefficients, 200 and 3000 K, in caseSutherland.
      Every node passes within the enthalpies of its own composition at
      TMin and TMax and stops the run below or above them, by 1e-6 of their
      difference; at an enthalpy midway between those of carbon dioxide and
      nitrogen at TMin the node of carbon dioxide stops and the node of a
      tenth of it passes; in caseSutherland a node at 150 K, or at 4000 K,
      stops.

    Run from the directory of either case.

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

    Info<< nl << "The bubbles carry their composition" << endl;

    check
    (
        bubbles.energy() && bubbles.species()
     && bubbles.composition().species().size() == 2,
        "the scalars besides the size are the enthalpy and the mass "
        "fractions of the two species of the thermo"
    );

    // The species of the case, in the order of the thermo: CO2, N2
    const scalarList W({44.01, 28.0134});
    const scalarList Cps({846, 1040});
    const scalar Tstd = 298.15;
    const scalar RR = constant::thermodynamic::RR;

    volScalarField& p = bubbles.thermo().p();
    const scalar p0 = p[0];

    const scalarList diameters({1e-3, 2e-3, 3e-3});
    const scalarList alphas({0.033, 0.034, 0.033});
    const scalarList temperatures({290, 330, 360});
    const scalarList YCO2({1.0, 0.5, 0.1});
    const List<vector> velocities
    ({
        vector(0.01, 0.15, -0.02),
        vector(-0.01, 0.25, 0),
        vector(0.02, 0.3, 0.01)
    });

    // The mixture of a node: its molar mass, heat capacity and enthalpy
    auto WOf = [&](const scalar Y1)
    {
        return 1/(Y1/W[0] + (1 - Y1)/W[1]);
    };

    auto CpOf = [&](const scalar Y1)
    {
        return Y1*Cps[0] + (1 - Y1)*Cps[1];
    };

    auto rhoOf = [&](const scalar Y1, const scalar pi, const scalar T)
    {
        return pi*WOf(Y1)/(RR*T);
    };

    scalarList masses(3);
    scalarList numbers(3);
    scalarList enthalpies(3);

    forAll(diameters, nodei)
    {
        const scalar V = constant::mathematical::pi/6.0*pow3(diameters[nodei]);

        masses[nodei] = rhoOf(YCO2[nodei], p0, temperatures[nodei])*V;
        numbers[nodei] = alphas[nodei]/V;
        enthalpies[nodei] = CpOf(YCO2[nodei])*(temperatures[nodei] - Tstd);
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

    // The moments: the orders of the mass, the enthalpy, the mass fractions
    // of CO2 and N2, and the three components of the velocity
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
                   *pow(enthalpies[nodei], order[1])
                   *pow(YCO2[nodei], order[2])
                   *pow(1 - YCO2[nodei], order[3]);

                for (label cmpt = 0; cmpt < 3; cmpt++)
                {
                    mi2 *= pow(velocities[nodei][cmpt], order[cmpt + 4]);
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

    Info<< nl << "The nodes and the phase" << endl;

    {
        scalar TError = 0;
        scalar rhoError = 0;
        scalar alphaError = 0;
        scalar dError = 0;
        scalar sumError = 0;
        scalar YPhaseError = 0;
        scalar TPhaseError = 0;
        scalar rhoPhaseError = 0;
        label nCompared = 0;
        bool found = true;

        const volScalarField& YCO2Phase = bubbles.composition().Y(0);

        forAll(mesh.C(), celli)
        {
            const scalar b = bumpOf(celli);

            if (b < 1e-6)
            {
                continue;
            }

            nCompared++;

            scalar mass = 0;
            scalar massY = 0;
            scalar massCp = 0;
            scalar massCpT = 0;
            scalar volume = 0;

            forAll(masses, i)
            {
                const label nodei = nodeOf(celli, i);

                if (nodei == -1)
                {
                    found = false;
                    continue;
                }

                const scalar rhoi = rhoOf(YCO2[i], p0, temperatures[i]);
                const scalar Vi = masses[i]/rhoi;
                const scalar di = Foam::cbrt(6.0*Vi/constant::mathematical::pi);

                TError =
                    max
                    (
                        TError,
                        mag(bubbles.T(nodei)[celli] - temperatures[i])
                       /temperatures[i]
                    );

                rhoError =
                    max(rhoError, mag(bubbles.rho(nodei)[celli] - rhoi)/rhoi);

                alphaError =
                    max
                    (
                        alphaError,
                        mag(bubbles.alpha(nodei)[celli] - b*numbers[i]*Vi)
                       /(b*numbers[i]*Vi)
                    );

                dError = max(dError, mag(bubbles.d(nodei)[celli] - di)/di);

                sumError =
                    max
                    (
                        sumError,
                        mag
                        (
                            bubbles.Y(nodei, 0)[celli]
                          + bubbles.Y(nodei, 1)[celli]
                          - 1
                        )
                    );

                const scalar mi = b*numbers[i]*masses[i];

                mass += mi;
                massY += mi*YCO2[i];
                massCp += mi*CpOf(YCO2[i]);
                massCpT += mi*CpOf(YCO2[i])*temperatures[i];
                volume += b*numbers[i]*Vi;
            }

            YPhaseError = max(YPhaseError, mag(YCO2Phase[celli] - massY/mass));

            TPhaseError =
                max
                (
                    TPhaseError,
                    mag(bubbles.thermo().T()[celli] - massCpT/massCp)
                   /(massCpT/massCp)
                );

            rhoPhaseError =
                max
                (
                    rhoPhaseError,
                    mag(bubbles.rho()[celli] - mass/volume)/(mass/volume)
                );
        }

        Info<< "    " << nCompared << " cells with bubbles; largest relative "
            << "errors: temperature " << TError << ", density " << rhoError
            << ", volume fraction " << alphaError << ", diameter " << dError
            << nl << "    sum of the mass fractions of a node off one by "
            << sumError << "; of the phase: CO2 " << YPhaseError
            << ", temperature " << TPhaseError << ", density "
            << rhoPhaseError << endl;

        check(found && nCompared > 0, "the nodes are recovered");
        check
        (
            TError < 1e-10,
            "every node has the temperature of its enthalpy on its own "
            "composition"
        );
        check
        (
            rhoError < 1e-10,
            "every node has the density of its mixture of perfect gases"
        );
        check
        (
            max(alphaError, dError) < 1e-10,
            "the volume fraction and the diameter of every node are those of "
            "its mass at its density"
        );
        check(sumError < 1e-12, "the mass fractions of every node sum to one");
        check
        (
            YPhaseError < 1e-12,
            "the composition of the phase is the mean of the nodes over their "
            "mass"
        );
        check
        (
            TPhaseError < 1e-10,
            "the temperature of the phase is that of the mean enthalpy on the "
            "mean composition"
        );
        check
        (
            rhoPhaseError < 1e-10,
            "the density of the phase is the mass of the nodes over their "
            "volume"
        );
    }

    Info<< nl << "The transport of every node" << endl;

    {
        // The transport of a node, mixed as the thermo of the case mixes
        // its species: constant, the viscosity and the Prandtl number by
        // mass and the conductivity Cp mu/Pr of the mixture; or Sutherland's,
        // its coefficients by mass, mu = As T^1/2/(1 + Ts/T), and Eucken's
        // conductivity mu Cv (1.32 + 1.77 R/Cv), at the temperature of the
        // node
        const IOdictionary thermoDict
        (
            IOobject
            (
                "thermophysicalProperties.air",
                runTime.constant(),
                mesh,
                IOobject::MUST_READ,
                IOobject::NO_WRITE,
                IOobject::NO_REGISTER
            )
        );

        const word transport
        (
            thermoDict.subDict("thermoType").get<word>("transport")
        );

        const bool sutherland = (transport == "sutherland");

        auto transportOf = [&](const word& species, const word& key)
        {
            return
                thermoDict.subDict(species).subDict("transport")
               .get<scalar>(key);
        };

        const scalarList mus
        (
            sutherland
          ? scalarList({0, 0})
          : scalarList({transportOf("CO2", "mu"), transportOf("N2", "mu")})
        );

        const scalarList Prs
        (
            sutherland
          ? scalarList({0, 0})
          : scalarList({transportOf("CO2", "Pr"), transportOf("N2", "Pr")})
        );

        const scalarList As
        (
            sutherland
          ? scalarList({transportOf("CO2", "As"), transportOf("N2", "As")})
          : scalarList({0, 0})
        );

        const scalarList Ts
        (
            sutherland
          ? scalarList({transportOf("CO2", "Ts"), transportOf("N2", "Ts")})
          : scalarList({0, 0})
        );

        auto muOf = [&](const scalar Y1, const scalar T)
        {
            if (sutherland)
            {
                const scalar A = Y1*As[0] + (1 - Y1)*As[1];
                const scalar S = Y1*Ts[0] + (1 - Y1)*Ts[1];

                return A*Foam::sqrt(T)/(1 + S/T);
            }

            return Y1*mus[0] + (1 - Y1)*mus[1];
        };

        auto kappaOf = [&](const scalar Y1, const scalar T)
        {
            if (sutherland)
            {
                const scalar R = RR/WOf(Y1);
                const scalar Cv = CpOf(Y1) - R;

                return muOf(Y1, T)*Cv*(1.32 + 1.77*R/Cv);
            }

            return CpOf(Y1)*muOf(Y1, T)/(Y1*Prs[0] + (1 - Y1)*Prs[1]);
        };

        Info<< "    the transport of the case: " << transport << endl;

        // The state of the thermo of the phase before the nodes are
        // evaluated in it, which they must leave unchanged
        rhoThermo& thermo = bubbles.thermo();

        const scalarField T0(thermo.T().primitiveField());
        const scalarField he0(thermo.he().primitiveField());
        const scalarField rho0(thermo.rho().primitiveField());
        const scalarField rhoOld0(thermo.rho().oldTime().primitiveField());
        const scalarField psi0(thermo.psi().primitiveField());
        const scalarField mu0(thermo.mu()().primitiveField());
        const scalarField alpha0(thermo.alpha().primitiveField());
        const scalarField Y00(bubbles.composition().Y(0).primitiveField());
        const scalarField TPatch0(thermo.T().boundaryField()[0]);

        bubbles.correctNodeTransport();

        scalar muError = 0;
        scalar nuError = 0;
        scalar kappaError = 0;
        scalar spread = 0;
        label nCompared = 0;

        forAll(mesh.C(), celli)
        {
            if (bumpOf(celli) < 1e-6)
            {
                continue;
            }

            forAll(masses, i)
            {
                const label nodei = nodeOf(celli, i);

                if (nodei < 0)
                {
                    continue;
                }

                nCompared++;

                const scalar mu = bubbles.mu(nodei)()[celli];
                const scalar nu = bubbles.nu(nodei)()[celli];
                const scalar kappa = bubbles.kappa(nodei)()[celli];

                const scalar Ti = bubbles.T(nodei)[celli];
                const scalar muExpected = muOf(YCO2[i], Ti);
                const scalar kappaExpected = kappaOf(YCO2[i], Ti);

                muError = max(muError, mag(mu - muExpected)/muExpected);
                kappaError =
                    max(kappaError, mag(kappa - kappaExpected)/kappaExpected);
                nuError =
                    max
                    (
                        nuError,
                        mag(nu - muExpected/bubbles.rho(nodei)[celli])
                       /(muExpected/bubbles.rho(nodei)[celli])
                    );

                spread =
                    max
                    (
                        spread,
                        mag(kappa - thermo.kappa()()[celli])/kappaExpected
                    );
            }
        }

        auto largest = [](const scalarField& a, const scalarField& b)
        {
            return gMax(mag(a - b));
        };

        const scalar untouched =
            max
            (
                max
                (
                    max
                    (
                        largest(thermo.T().primitiveField(), T0),
                        largest(thermo.he().primitiveField(), he0)
                    ),
                    max
                    (
                        largest(thermo.rho().primitiveField(), rho0),
                        largest
                        (
                            thermo.rho().oldTime().primitiveField(),
                            rhoOld0
                        )
                    )
                ),
                max
                (
                    max
                    (
                        largest(thermo.psi().primitiveField(), psi0),
                        largest(thermo.mu()().primitiveField(), mu0)
                    ),
                    max
                    (
                        largest(thermo.alpha().primitiveField(), alpha0),
                        max
                        (
                            largest
                            (
                                bubbles.composition().Y(0).primitiveField(),
                                Y00
                            ),
                            largest(thermo.T().boundaryField()[0], TPatch0)
                        )
                    )
                )
            );

        Info<< "    largest relative errors over " << nCompared
            << " nodes: viscosity " << muError << ", kinematic " << nuError
            << ", conductivity " << kappaError << "; the conductivity of a "
            << "node differs from that of the phase by up to " << spread
            << "; largest change of the thermo of the phase " << untouched
            << endl;

        check
        (
            bubbles.nodeTransport() && nCompared > 0,
            "the nodes have a transport of their own"
        );

        check
        (
            muError < 1e-14 && nuError < 1e-14 && kappaError < 1e-14,
            "the viscosity and the conductivity of every node are those of "
            "its composition and temperature, mixed as the thermo mixes its "
            "species"
        );

        check
        (
            spread > 1e-2,
            "the conductivities of the nodes differ from that of the phase"
        );

        check
        (
            untouched == 0,
            "the thermo of the phase is given back its state, old times "
            "included"
        );
    }

    Info<< nl << "The heat from the liquid" << endl;

    {
        const scalar deltaT = runTime.deltaTValue();
        const scalar TLiquid = 350;
        const scalar rate = 100;

        forAll(quadrature.nodes(), nodei)
        {
            bubbles.U(nodei) = bubbles.UT(nodei);
        }

        liquid.setAlpha(bubbles);

        volScalarField& TL = liquid.thermo().T();
        TL == dimensionedScalar(dimTemperature, TLiquid);
        liquid.thermo().he() = liquid.thermo().he(liquid.thermo().p(), TL);
        liquid.thermo().correct();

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

        auto energy = [&]()
        {
            scalar E = 0;

            forAll(mesh.C(), celli)
            {
                scalar e =
                    liquid.alphaRho()[celli]*liquid.thermo().he()[celli];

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

        const scalar scale =
            gMax
            (
                mag
                (
                    liquid.primitiveField()*liquid.rho().primitiveField()
                   *liquid.thermo().he().primitiveField()
                )
            )*gSum(mesh.V());

        runTime++;

        const scalar E0 = energy();

        List<scalarField> T0(quadrature.nodes().size());

        forAll(T0, nodei)
        {
            T0[nodei] = bubbles.T(nodei).primitiveField();
        }

        bubbles.integratePressureWork();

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

        bubbles.exchangeHeat(bubbles.heatExchangeShares(Keffs), TL);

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

        const scalar EError = mag(E1 - E0)/scale;

        Info<< "    largest error of the change of the temperature of a node "
            << TError << "; the energy of the column changes by " << EError
            << " of its scale" << endl;

        check
        (
            TError < 1e-10,
            "every node relaxes to the liquid by 1 - exp(-rate dt) on the heat "
            "capacity of its composition"
        );

        check
        (
            EError < 1e-13,
            "the heat the nodes receive is what the liquid gives up"
        );
    }

    Info<< nl << "The temperature range of the thermo of the gas" << endl;

    {
        // The range of the case, 100 to 5000 K where it gives none
        const dictionary& gasDict = phaseProperties.subDict(bubbles.name());
        const scalar TMin = gasDict.getOrDefault<scalar>("TMin", 100);
        const scalar TMax = gasDict.getOrDefault<scalar>("TMax", 5000);

        Info<< "    TMin = " << TMin << " K, TMax = " << TMax << " K" << endl;

        // The cell of the most bubbles
        label celli = 0;

        forAll(mesh.C(), cellj)
        {
            if (bumpOf(cellj) > bumpOf(celli))
            {
                celli = cellj;
            }
        }

        // Whether node nodei stops the run with the message of the range at
        // the enthalpy given, which it is then given back
        auto stops = [&](const label nodei, const scalar hNode)
        {
            scalarField& h =
                quadrature.nodes()[nodei].abscissae()[1].primitiveFieldRef();

            const scalar h0 = h[celli];
            h[celli] = hNode;

            const bool oldThrowing = FatalError.throwing(true);
            bool stopped = false;

            try
            {
                bubbles.correct();
            }
            catch (const Foam::error& err)
            {
                stopped =
                    err.message().find
                    (
                        "outside the temperature range of the thermo of the "
                        "gas"
                    ) != string::npos;
            }

            FatalError.throwing(oldThrowing);

            h[celli] = h0;
            bubbles.correct();

            return stopped;
        };

        // The enthalpy of the composition of node i of the construction at T
        auto hOf = [&](const label i, const scalar T)
        {
            return CpOf(YCO2[i])*(T - Tstd);
        };

        bool found = true;
        bool inside = true;
        bool outside = true;

        forAll(masses, i)
        {
            const label nodei = nodeOf(celli, i);

            if (nodei == -1)
            {
                found = false;
                continue;
            }

            const scalar hMin = hOf(i, TMin);
            const scalar hMax = hOf(i, TMax);
            const scalar dh = 1e-6*(hMax - hMin);

            inside =
                inside && !stops(nodei, hMin + dh) && !stops(nodei, hMax - dh);

            outside =
                outside && stops(nodei, hMin - dh) && stops(nodei, hMax + dh);
        }

        check
        (
            found && inside,
            "every node within the enthalpies of its composition at TMin and "
            "TMax passes"
        );

        check
        (
            found && outside,
            "every node below the enthalpy of its composition at TMin, or "
            "above that at TMax, stops the run"
        );

        // At an enthalpy midway between those of carbon dioxide and
        // nitrogen at TMin, the node of carbon dioxide is below its range
        // and the node of a tenth of it within its own
        {
            const label nodeCO2 = nodeOf(celli, 0);
            const label nodeN2 = nodeOf(celli, 2);
            const scalar hMid = 0.5*(Cps[0] + Cps[1])*(TMin - Tstd);

            check
            (
                nodeCO2 != -1 && nodeN2 != -1
             && stops(nodeCO2, hMid) && !stops(nodeN2, hMid),
                "the range of the enthalpy of a node is that of its own "
                "composition"
            );
        }

        // A range given by the case holds in place of 100 to 5000 K: a node
        // within that and outside the given one stops the run
        if (gasDict.found("TMin") || gasDict.found("TMax"))
        {
            const label nodei = nodeOf(celli, 1);
            bool given = nodei != -1;

            if (given && TMin > 100)
            {
                given = stops(nodei, hOf(1, 0.5*(100 + TMin)));
            }

            if (given && TMax < 5000)
            {
                given = stops(nodei, hOf(1, 0.5*(5000 + TMax)));
            }

            check
            (
                given,
                "the TMin and TMax of the case hold in place of 100 and "
                "5000 K"
            );
        }
    }

    Info<< nl << nTested - nFailed << " of " << nTested << " checks passed"
        << nl << endl;

    return nFailed ? 1 : 0;
}


// ************************************************************************* //
