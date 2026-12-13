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
    Test-BubbleBoiling

Description
    Checks the thermal phase change of the bubbles of kineticBubbleFoam
    (dispersedPhase::evaporateThermal): the interface of every node is at
    the temperature T_i that balances the heat of the two sides against the
    latent heat,
    \f[
        K_L (T_L - T_i) + K_G (T_G - T_i) = \dot{m} L(T_i),
        \qquad L(T) = \Delta H_c + (C_{p,v} - C_{p,L})(T - T_{std}),
    \f]
    the vapour crossing the gas by the Stefan flow of its diffusion; a node
    of pure vapour has its interface at saturation and the heat alone gives
    its rate. The coefficients are bounded over the step by the heat
    capacity C of their side, K dt becoming C (1 - exp(-K dt/C)), the
    liquid's together over the nodes of a cell.

    - The saturation temperature of the Antoine model inverts its vapour
      pressure, in closed form (to 1e-12) and by the bisection of the base
      class (to 1e-9), and is 373.22 K for water at 1e5 Pa.
    - Three nodes of nitrogen and water vapour in every cell, of pure vapour
      at saturation, half vapour at 330 K and a fiftieth at 360 K, over one
      step: in cell 0 a liquid superheated by 5 K, in cell 1 subcooled by
      5 K, in cell 2 no heat transfer, in cell 3 subcooled with a liquid-side
      coefficient so large that the heat capacity of the liquid bounds it.
      - The node of pure vapour boils in cell 0 and condenses in cell 1 by
        (K_L (T_L - T_sat) + K_G (T_G - T_sat)) dt/L(T_sat), with the
        bounded coefficients (to 1e-10).
      - The derivative of the mass rate of the cell with respect to the
        pressure, dmdtdp, is (K_L + K_G) dT_sat/dp/L(T_sat) of the node of
        pure vapour (to 1e-10).
      - The vapour a node of a mixture gains is the Stefan flow at the root
        of the balance, found here by an independent bisection (to 1e-7).
      - The liquid receives the mass the nodes lose (to 1e-12), and the
        energy of every cell is conserved, the latent heat included (to
        1e-10 of the latent heat of the vapour that changed phase).
      - With no heat transfer nothing changes, to 1e-9, the round-off of the
        root of the balance at the dew point.
      - The node of pure vapour that condensation takes below a bubble of
        minD in cell 3 is removed, its vapour to the liquid, exactly.
    - Heat of a wall to the vapour (heatNodes), 1e6 W/m^3 into cell 0: with
      a wall at 2000 K all of it goes into the enthalpy of the nodes of the
      cell, the same per unit mass, nothing elsewhere and nothing returned
      (to 1e-10); with a wall 1 K above the hottest node no node is heated
      above the wall and the heat the nodes do not take is returned (the
      balance to 1e-10).
    - The share of a heat Cp dT given a node before the exchange that its
      gas keeps through it (keptShares), against a central difference in
      dT = 0.01 K of the enthalpy of the node after the exchange less what
      the mass that crossed carries. The share is exact for the node of
      pure vapour, whose interface stays at saturation (to 1e-6, the
      truncation error of the difference). For a node of a mixture the
      interface follows the temperature of the node, and the heat the gas
      side gives back as it does, which the shares leave out, is added to
      the share before the comparison (to 1e-4 of the heat given).

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "continuousPhase.H"
#include "dispersedPhase.H"
#include "basicSpecieMixture.H"
#include "vapourPressureModel.H"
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

    auto relative = [](const scalar a, const scalar b)
    {
        return mag(a - b)/max(mag(b), VSMALL);
    };

    const scalar pi = constant::mathematical::pi;
    const scalar RR = constant::thermodynamic::RR;


    Info<< nl << "The saturation temperature" << endl;

    const scalar A = 9.6543;
    const scalar B = 1435.264;
    const scalar C = -64.848;

    dictionary antoineDict;
    antoineDict.add("type", "Antoine");
    antoineDict.add("A", A);
    antoineDict.add("B", B);
    antoineDict.add("C", C);

    autoPtr<interfacialTransfer::vapourPressureModel> antoine
    (
        interfacialTransfer::vapourPressureModel::New(antoineDict)
    );

    {
        scalar closedForm = 0;
        scalar bisection = 0;

        for (const scalar p : {1e3, 1e4, 1e5, 5e5})
        {
            const scalar T = antoine->TSat(p);

            closedForm = max(closedForm, relative(antoine->pSat(T), p));

            bisection =
                max
                (
                    bisection,
                    relative
                    (
                        antoine->interfacialTransfer::vapourPressureModel::TSat
                        (
                            p
                        ),
                        T
                    )
                );
        }

        Info<< "    the vapour pressure at the saturation temperature, "
            << "relative error " << closedForm << "; the bisection of the "
            << "base class against the closed form " << bisection << "; "
            << antoine->TSat(1e5) << " K at 1e5 Pa" << endl;

        check
        (
            closedForm < 1e-12 && bisection < 1e-9
         && mag(antoine->TSat(1e5) - 373.22) < 0.01,
            "the saturation temperature inverts the vapour pressure, in "
            "closed form for Antoine and by bisection in the base class, "
            "373.22 K for water at 1e5 Pa"
        );
    }


    Info<< nl << "Boiling and condensation" << endl;

    // The bubbles: nitrogen and water vapour
    const scalarList W({28.0134, 18.015});
    const scalarList Cps({1040, 1864});
    const scalar CpL = 4180;
    const scalar Tstd = 298.15;
    const scalar p0 = bubbles.thermo().p()[0];
    const scalar Tsat = antoine->TSat(p0);
    const scalar dHc = 2.442e6;
    const scalar deltaT = runTime.deltaTValue();
    const label jv = 1;
    const label jnc = 0;

    const scalarList diameters({1e-3, 2e-3, 3e-3});
    const scalarList alphas({0.033, 0.034, 0.033});
    const scalarList temperatures({Tsat, 330, 360});
    const scalarList Yv({1.0, 0.5, 0.02});

    velocityQuadratureApproximation& quadrature =
        mesh.lookupObjectRef<velocityQuadratureApproximation>
        (
            IOobject::groupName("quadratureProperties", bubbles.name())
        );

    volVelocityMomentFieldSet& moments = quadrature.moments();
    const labelListList& orders = quadrature.momentOrders();

    scalarList masses(3);

    forAll(diameters, nodei)
    {
        const scalar V = pi/6.0*pow3(diameters[nodei]);
        const scalar Y2 = Yv[nodei];

        masses[nodei] =
            p0/(RR*temperatures[nodei]*((1 - Y2)/W[0] + Y2/W[1]))*V;
    }

    forAll(moments, mi)
    {
        const labelList& order = orders[mi];
        scalar m = 0;

        forAll(diameters, nodei)
        {
            const scalar V = pi/6.0*pow3(diameters[nodei]);
            const scalar Y2 = Yv[nodei];
            const scalar h =
                ((1 - Y2)*Cps[0] + Y2*Cps[1])*(temperatures[nodei] - Tstd);

            scalar term =
                alphas[nodei]/V
               *Foam::pow(masses[nodei], order[0])
               *Foam::pow(h, order[1])
               *Foam::pow(1 - Y2, order[2])
               *Foam::pow(Y2, order[3]);

            for (label cmpt = 0; cmpt < 3; cmpt++)
            {
                term *= order[cmpt + 4] > 0 ? 0 : 1;
            }

            m += term;
        }

        moments[mi].primitiveFieldRef() = m;
        moments[mi].correctBoundaryConditions();
    }

    quadrature.updateQuadrature();
    bubbles.correct();

    // The checks below read node i as the node built i-th: the inversion
    // returns the nodes in that order, by mass, in every cell
    {
        bool ordered = quadrature.nodes().size() == masses.size();

        forAll(masses, nodei)
        {
            const scalarField& m =
                quadrature.nodes()[nodei].abscissae()[0].primitiveField();

            forAll(m, celli)
            {
                ordered =
                    ordered
                 && mag(m[celli] - masses[nodei]) < 1e-6*masses[nodei];
            }
        }

        check
        (
            ordered,
            "the inversion returns the nodes in the order they were built"
        );
    }

    // The liquid in the four cells: superheated, subcooled, without heat
    // transfer, and subcooled with a liquid side bounded by its heat
    // capacity; the heat transfer coefficients of the two sides of every
    // node [W/m^3/K]
    const label nCells = 4;
    const scalarList TLs({Tsat + 5, Tsat - 5, Tsat + 5, Tsat - 5});
    const scalarList KLs({1e4, 1e4, 0, 1e12});
    const scalarList KGs({1e3, 1e3, 0, 1e3});
    const scalar CLvalue = 3.8e6;
    const scalar Sh = 6.58;
    const scalar Sc = 0.6;

    volScalarField TL
    (
        volScalarField::New
        (
            "TL",
            mesh,
            dimensionedScalar(dimTemperature, Tsat)
        )
    );

    const volScalarField xs
    (
        volScalarField::New("xs", mesh, dimensionedScalar(dimless, 1))
    );

    const volScalarField CL
    (
        volScalarField::New
        (
            "CL",
            mesh,
            dimensionedScalar(dimEnergy/dimVolume/dimTemperature, CLvalue)
        )
    );

    // A mass of liquid [kg/m^3] far larger than what the nodes can take
    const volScalarField ML
    (
        volScalarField::New("ML", mesh, dimensionedScalar(dimDensity, 900))
    );

    const label nNodes = quadrature.nodes().size();
    PtrList<volScalarField> KL(nNodes);
    PtrList<volScalarField> KG(nNodes);

    forAll(KL, nodei)
    {
        KL.set
        (
            nodei,
            volScalarField::New
            (
                "KL",
                mesh,
                dimensionedScalar(dimPower/dimVolume/dimTemperature, 0)
            )
        );

        KG.set
        (
            nodei,
            volScalarField::New
            (
                "KG",
                mesh,
                dimensionedScalar(dimPower/dimVolume/dimTemperature, 0)
            )
        );
    }

    for (label celli = 0; celli < nCells; celli++)
    {
        TL[celli] = TLs[celli];

        forAll(KL, nodei)
        {
            KL[nodei][celli] = KLs[celli];
            KG[nodei][celli] = KGs[celli];
        }
    }

    // The state of every node before the step, in every cell
    List<scalarList> massBefore(nCells, scalarList(nNodes));
    List<scalarList> vapourBefore(nCells, scalarList(nNodes));
    List<scalarList> energyBefore(nCells, scalarList(nNodes));
    List<scalarList> Tbefore(nCells, scalarList(nNodes));
    List<scalarList> rhoBefore(nCells, scalarList(nNodes));
    List<scalarList> dBefore(nCells, scalarList(nNodes));
    List<scalarList> alphaBefore(nCells, scalarList(nNodes));
    List<scalarList> wBefore(nCells, scalarList(nNodes));
    List<scalarList> muBefore(nCells, scalarList(nNodes));
    List<scalarList> CpBefore(nCells, scalarList(nNodes));

    for (label celli = 0; celli < nCells; celli++)
    {
        forAll(quadrature.nodes(), nodei)
        {
            const volVelocityNode& node = quadrature.nodes()[nodei];
            const scalar w = node.weight()[celli];
            const scalar m = node.abscissae()[0][celli];

            wBefore[celli][nodei] = w;
            massBefore[celli][nodei] = w*m;
            vapourBefore[celli][nodei] = w*m*bubbles.Y(nodei, jv)[celli];
            energyBefore[celli][nodei] = w*m*bubbles.h(nodei)[celli];
            Tbefore[celli][nodei] = bubbles.T(nodei)[celli];
            rhoBefore[celli][nodei] = bubbles.rho(nodei)[celli];
            dBefore[celli][nodei] = bubbles.d(nodei)[celli];
            alphaBefore[celli][nodei] = bubbles.alpha(nodei)[celli];
            muBefore[celli][nodei] = bubbles.mu(nodei)()[celli];
            CpBefore[celli][nodei] = bubbles.Cp(nodei)()[celli];
        }
    }

    volScalarField H
    (
        volScalarField::New("H", mesh, dimensionedScalar(dimPower/dimVolume, 0))
    );

    volScalarField dmdtdp
    (
        volScalarField::New
        (
            "dmdtdp",
            mesh,
            dimensionedScalar(dimDensity/dimTime/dimPressure, 0)
        )
    );

    volScalarField Ti
    (
        volScalarField::New("Ti", mesh, dimensionedScalar(dimTemperature, 0))
    );

    const interfacialTransfer::vapourPressureModel& vp = antoine();

    // The share of a change of its enthalpy that every node keeps through
    // the exchange, which the solver gives its pressure equation
    PtrList<volScalarField> keptShares;

    const volScalarField Gamma
    (
        bubbles.evaporateThermal
        (
            jv,
            [&vp](const scalar T) { return vp.pSat(T); },
            [&vp](const scalar p) { return vp.TSat(p); },
            xs,
            TL,
            CL,
            ML,
            KL,
            KG,
            Sh,
            Sc,
            liquid.composition(),
            liquid.inertIndex(),
            dHc,
            H,
            dmdtdp,
            Ti,
            keptShares
        )
    );

    // The latent heat L(T) and the bounded coefficient
    // C (1 - exp(-K dt/C))/dt of a side of heat capacity C [J/m^3/K]
    auto latentHeat = [&](const scalar T)
    {
        return dHc + (Cps[1] - CpL)*(T - Tstd);
    };

    auto bounded = [&](const scalar K, const scalar Cap)
    {
        return
            Cap > VSMALL && K > 0
          ? -Cap*std::expm1(-K/Cap*deltaT)/deltaT
          : 0;
    };

    scalar pureError = 0;
    scalar responseError = 0;
    scalar mixtureError = 0;
    scalar massError = 0;
    scalar energyError = 0;
    scalar unchanged = 0;
    scalar floorError = 0;
    label nBoiling = 0;
    label nCondensing = 0;

    for (label celli = 0; celli < nCells; celli++)
    {
        const scalar Tl = TLs[celli];
        scalar gained = 0;
        scalar energyGained = 0;
        scalar changed = 0;

        // The liquid-side coefficients of the nodes, bounded one by one by
        // the heat capacity of the liquid, then scaled so that together
        // they do not take more than it
        scalarList KeffL(nNodes);
        scalar KeffLSum = 0;

        forAll(KeffL, nodei)
        {
            KeffL[nodei] = bounded(KLs[celli], CLvalue);
            KeffLSum += KeffL[nodei];
        }

        if (KeffLSum*deltaT > CLvalue)
        {
            forAll(KeffL, nodei)
            {
                KeffL[nodei] *= CLvalue/(KeffLSum*deltaT);
            }
        }

        forAll(quadrature.nodes(), nodei)
        {
            const volVelocityNode& node = quadrature.nodes()[nodei];
            const scalar w = node.weight()[celli];
            const scalar m = node.abscissae()[0][celli];
            const scalar mass = w*m;
            const scalar dM = mass - massBefore[celli][nodei];
            const scalar dMv =
                mass*bubbles.Y(nodei, jv)[celli] - vapourBefore[celli][nodei];

            gained += dM;
            energyGained += mass*bubbles.h(nodei)[celli]
              - energyBefore[celli][nodei];
            changed += dMv;

            const scalar Tg = Tbefore[celli][nodei];
            const scalar KeffG =
                bounded
                (
                    KGs[celli],
                    massBefore[celli][nodei]*CpBefore[celli][nodei]
                );

            if (celli == 2)
            {
                unchanged = max(unchanged, mag(dM) + mag(dMv));
                continue;
            }

            if (nodei == 0)
            {
                // Pure vapour: the heat of both sides over the latent heat
                // at saturation
                scalar expected =
                    (KeffL[nodei]*(Tl - Tsat) + KeffG*(Tg - Tsat))
                   /latentHeat(Tsat)*deltaT;

                if (celli == 3)
                {
                    // Condensed below a bubble of minD, the node is removed
                    floorError = max(floorError, mag(mass) + mag(w));
                    expected = -massBefore[celli][nodei];
                }

                pureError = max(pureError, relative(dM, expected));

                // The derivative of the mass rate of the cell with respect
                // to the pressure is that of the node of pure vapour alone,
                // dT_sat/dp by a forward difference; cell 3, where the node
                // is removed, is left out
                if (celli != 3)
                {
                    const scalar dTsatdp =
                        (antoine->TSat(p0*(1 + 1e-6)) - Tsat)/(p0*1e-6);

                    responseError =
                        max
                        (
                            responseError,
                            relative
                            (
                                dmdtdp[celli],
                                (KeffL[nodei] + KeffG)*dTsatdp/latentHeat(Tsat)
                            )
                        );
                }

                if (expected > 0)
                {
                    nBoiling++;
                }
                else
                {
                    nCondensing++;
                }
            }
            else
            {
                // A mixture: the Stefan flow at the root of the balance,
                // found here by a bisection of its own
                const scalar Yb =
                    vapourBefore[celli][nodei]/massBefore[celli][nodei];
                const scalar xb = (Yb/W[1])/((1 - Yb)/W[0] + Yb/W[1]);
                const scalar D =
                    muBefore[celli][nodei]/(rhoBefore[celli][nodei]*Sc);
                const scalar kG = Sh*D/dBefore[celli][nodei];
                const scalar kGrho =
                    6*alphaBefore[celli][nodei]/dBefore[celli][nodei]
                   *kG*rhoBefore[celli][nodei];

                auto Yi = [&](const scalar T)
                {
                    const scalar xi = min(antoine->pSat(T)/p0, 1 - 1e-12);
                    return xi*W[1]/(xi*W[1] + (1 - xi)*W[0]);
                };

                auto mdotOf = [&](const scalar T)
                {
                    return kGrho*Foam::log((1 - Yb)/(1 - Yi(T)));
                };

                auto balance = [&](const scalar T)
                {
                    return
                        KeffL[nodei]*(Tl - T) + KeffG*(Tg - T)
                      - latentHeat(T)*mdotOf(T);
                };

                scalar a = min(Tl, Tg) - 1;

                if (xb > 0)
                {
                    a = min(a, antoine->TSat(xb*p0) - 1);
                }

                scalar b = Tsat*(1 - 1e-9);
                scalar expected = 0;

                if (balance(b) >= 0)
                {
                    expected =
                        (KeffL[nodei]*(Tl - Tsat) + KeffG*(Tg - Tsat))
                       /latentHeat(Tsat)*deltaT;
                }
                else
                {
                    while (balance(a) < 0 && a > 50)
                    {
                        a -= 50;
                    }

                    for (label iter = 0; iter < 100; iter++)
                    {
                        const scalar T = 0.5*(a + b);

                        if (balance(T) > 0)
                        {
                            a = T;
                        }
                        else
                        {
                            b = T;
                        }

                        if (b - a < 1e-10*b)
                        {
                            break;
                        }
                    }

                    expected = mdotOf(0.5*(a + b))*deltaT;
                }

                if (celli == 3)
                {
                    // A node of a mixture loses at most its vapour
                    expected = max(expected, -vapourBefore[celli][nodei]);
                }

                mixtureError = max(mixtureError, relative(dMv, expected));
            }
        }

        if (celli != 2)
        {
            massError =
                max(massError, mag(gained + Gamma[celli]*deltaT)/mag(gained));

            energyError =
                max
                (
                    energyError,
                    mag(energyGained + H[celli]*deltaT + dHc*changed)
                   /(dHc*mag(changed))
                );
        }

        Info<< "    cell " << celli << ": liquid at " << Tl << " K, "
            << "interface of the last node " << Ti[celli] << " K, the liquid "
            << "receives " << Gamma[celli]*deltaT << " kg/m^3 and "
            << H[celli]*deltaT << " J/m^3" << endl;
    }

    Info<< "    " << nBoiling << " nodes of pure vapour boiling, "
        << nCondensing << " condensing: the largest relative error of their "
        << "mass " << pureError << "; of their response to the pressure "
        << responseError << "; of the vapour of the nodes of a mixture "
        << mixtureError << "; of the mass the liquid receives " << massError
        << "; of the energy, relative to the latent heat of what changed, "
        << energyError << "; the change with no heat transfer " << unchanged
        << "; what is left of the node of vapour taken below the smallest "
        << "bubble " << floorError << endl;

    check
    (
        nBoiling > 0 && nCondensing > 0 && pureError < 1e-10,
        "a node of pure vapour boils and condenses by the heat of the two "
        "sides over the latent heat, the coefficients bounded over the step"
    );

    check
    (
        responseError < 1e-10,
        "the mass the liquid receives from a node at saturation grows with "
        "the pressure by (K_L + K_G) dT_sat/dp over the latent heat"
    );

    check
    (
        mixtureError < 1e-7,
        "a node of a mixture takes the Stefan flow of the vapour at the "
        "interface temperature that balances the heat against the latent "
        "heat"
    );

    check
    (
        massError < 1e-12,
        "the liquid receives what the nodes lose"
    );

    check
    (
        energyError < 1e-10,
        "the energy is conserved in every cell, the latent heat included"
    );

    check
    (
        unchanged < 1e-9,
        "with no heat transfer nothing changes, to the round-off of the "
        "root of the balance at the dew point"
    );

    check
    (
        floorError == 0,
        "a node of vapour condensation takes below a bubble of minD is gone"
    );

    Info<< nl << "The heat of a wall the vapour takes" << endl;

    {
        // A heat of 1e6 W/m^3 into cell 0 over the step
        volScalarField Q
        (
            volScalarField::New
            (
                "Q",
                mesh,
                dimensionedScalar(dimPower/dimVolume, 0)
            )
        );

        const scalar Qvalue = 1e6;
        Q[0] = Qvalue;

        // A wall far hotter than the heat can bring the nodes to: all the
        // heat goes to the nodes
        volScalarField Twall
        (
            volScalarField::New
            (
                "Twall",
                mesh,
                dimensionedScalar(dimTemperature, 2000)
            )
        );

        scalar energyBefore = 0;
        scalar massTotal = 0;
        scalarList hBefore(nNodes);
        scalarList hNextBefore(nNodes);

        forAll(quadrature.nodes(), nodei)
        {
            const volVelocityNode& node = quadrature.nodes()[nodei];
            const scalar mass = node.weight()[0]*node.abscissae()[0][0];

            hBefore[nodei] = bubbles.h(nodei)[0];
            hNextBefore[nodei] = bubbles.h(nodei)[1];
            energyBefore += mass*hBefore[nodei];
            massTotal += mass;
        }

        const volScalarField QLeft(bubbles.heatNodes(Q, Twall));

        scalar energyAfter = 0;
        scalar unevenness = 0;
        scalar elsewhere = 0;

        forAll(quadrature.nodes(), nodei)
        {
            const volVelocityNode& node = quadrature.nodes()[nodei];
            const scalar mass = node.weight()[0]*node.abscissae()[0][0];
            const scalar dh = bubbles.h(nodei)[0] - hBefore[nodei];

            energyAfter += mass*bubbles.h(nodei)[0];

            if (mass > 0)
            {
                unevenness =
                    max(unevenness, relative(dh, Qvalue*deltaT/massTotal));
            }

            elsewhere =
                max(elsewhere, mag(bubbles.h(nodei)[1] - hNextBefore[nodei]));
        }

        const scalar heatError =
            relative(energyAfter - energyBefore, Qvalue*deltaT);

        Info<< "    the nodes gained " << energyAfter - energyBefore
            << " J/m^3 for " << Qvalue*deltaT << " given, relative error "
            << heatError << ", the same per unit mass to " << unevenness
            << endl;

        check
        (
            heatError < 1e-10 && unevenness < 1e-10 && elsewhere == 0
         && max(mag(QLeft)).value() == 0,
            "the heat a wall gives the vapour goes into the enthalpy of the "
            "nodes of its cell, the same per unit mass, and nowhere else"
        );

        // A wall 1 K above the hottest node: the nodes take the heat that
        // brings that node to the wall, the rest is returned
        scalar THot = 0;
        scalar energyCapped = 0;

        forAll(quadrature.nodes(), nodei)
        {
            const volVelocityNode& node = quadrature.nodes()[nodei];

            if (node.weight()[0]*node.abscissae()[0][0] > 0)
            {
                THot = max(THot, bubbles.T(nodei)[0]);
            }
        }

        Twall = dimensionedScalar(dimTemperature, THot + 1);

        scalarList hCapBefore(nNodes);

        forAll(quadrature.nodes(), nodei)
        {
            const volVelocityNode& node = quadrature.nodes()[nodei];
            const scalar mass = node.weight()[0]*node.abscissae()[0][0];

            hCapBefore[nodei] = bubbles.h(nodei)[0];
            energyCapped -= mass*hCapBefore[nodei];
        }

        const volScalarField QLeftCapped(bubbles.heatNodes(Q, Twall));

        scalar TMaxAfter = 0;
        scalar dhCapped = 0;

        forAll(quadrature.nodes(), nodei)
        {
            const volVelocityNode& node = quadrature.nodes()[nodei];
            const scalar mass = node.weight()[0]*node.abscissae()[0][0];

            energyCapped += mass*bubbles.h(nodei)[0];

            if (mass > 0)
            {
                TMaxAfter = max(TMaxAfter, bubbles.T(nodei)[0]);
                dhCapped = bubbles.h(nodei)[0] - hCapBefore[nodei];
            }
        }

        const scalar cappedError =
            relative(energyCapped + QLeftCapped[0]*deltaT, Qvalue*deltaT);

        Info<< "    a wall at " << THot + 1 << " K: the nodes gained "
            << dhCapped << " J/kg, the hottest is at " << TMaxAfter
            << " K, " << QLeftCapped[0]*deltaT << " J/m^3 of "
            << Qvalue*deltaT << " left, the balance to " << cappedError
            << endl;

        check
        (
            dhCapped > 0
         && TMaxAfter <= THot + 1 + 1e-6 && QLeftCapped[0] > 0
         && cappedError < 1e-10,
            "no node is heated above the wall, and the heat the nodes do "
            "not take is returned"
        );
    }

    Info<< nl << "The share of a heat given the nodes that their gas keeps "
        << "through the exchange" << endl;

    {
        // The nodes of the start of the step with their enthalpies raised
        // by their heat capacity times dT, their masses as they were
        auto setNodes = [&](const scalar dT)
        {
            forAll(moments, mi)
            {
                const labelList& order = orders[mi];
                scalar m = 0;

                forAll(diameters, nodei)
                {
                    const scalar V = pi/6.0*pow3(diameters[nodei]);
                    const scalar Y2 = Yv[nodei];
                    const scalar h =
                        ((1 - Y2)*Cps[0] + Y2*Cps[1])
                       *(temperatures[nodei] + dT - Tstd);

                    scalar term =
                        alphas[nodei]/V
                       *Foam::pow(masses[nodei], order[0])
                       *Foam::pow(h, order[1])
                       *Foam::pow(1 - Y2, order[2])
                       *Foam::pow(Y2, order[3]);

                    for (label cmpt = 0; cmpt < 3; cmpt++)
                    {
                        term *= order[cmpt + 4] > 0 ? 0 : 1;
                    }

                    m += term;
                }

                moments[mi].primitiveFieldRef() = m;
                moments[mi].correctBoundaryConditions();
            }

            quadrature.updateQuadrature();
            bubbles.correct();
        };

        // A step of the exchange from those nodes: the mass and the
        // enthalpy of every node after it, per unit volume, the interface
        // temperature of every cell (that of its last node), and the shares
        auto exchangeFrom = [&]
        (
            const scalar dT,
            List<scalarList>& M,
            List<scalarList>& E,
            scalarList& TiCells,
            PtrList<volScalarField>& kept
        )
        {
            setNodes(dT);

            volScalarField H2(0*H);
            volScalarField dmdtdp2(0*dmdtdp);
            volScalarField Ti2(0*Ti);

            bubbles.evaporateThermal
            (
                jv,
                [&vp](const scalar T) { return vp.pSat(T); },
                [&vp](const scalar p) { return vp.TSat(p); },
                xs,
                TL,
                CL,
                ML,
                KL,
                KG,
                Sh,
                Sc,
                liquid.composition(),
                liquid.inertIndex(),
                dHc,
                H2,
                dmdtdp2,
                Ti2,
                kept
            );

            M.setSize(nCells, scalarList(nNodes));
            E.setSize(nCells, scalarList(nNodes));
            TiCells.setSize(nCells);

            for (label celli = 0; celli < nCells; celli++)
            {
                forAll(quadrature.nodes(), nodei)
                {
                    const volVelocityNode& node = quadrature.nodes()[nodei];

                    M[celli][nodei] =
                        node.weight()[celli]*node.abscissae()[0][celli];
                    E[celli][nodei] =
                        M[celli][nodei]*bubbles.h(nodei)[celli];
                }

                TiCells[celli] = Ti2[celli];
            }
        };

        // The masses of the nodes before the step
        setNodes(0);

        List<scalarList> M0(nCells, scalarList(nNodes));

        for (label celli = 0; celli < nCells; celli++)
        {
            forAll(quadrature.nodes(), nodei)
            {
                const volVelocityNode& node = quadrature.nodes()[nodei];

                M0[celli][nodei] =
                    node.weight()[celli]*node.abscissae()[0][celli];
            }
        }

        const scalar dT = 1e-2;

        List<scalarList> M, E, Mp, Ep, Mm, Em;
        scalarList TiBase, TiPlus, TiMinus;
        PtrList<volScalarField> kept, keptPlus, keptMinus;

        exchangeFrom(0, M, E, TiBase, kept);
        exchangeFrom(dT, Mp, Ep, TiPlus, keptPlus);
        exchangeFrom(-dT, Mm, Em, TiMinus, keptMinus);

        // The share of the heat Cp dT per unit mass, given a node before the
        // exchange, that its gas keeps, by a central difference: the change
        // of its enthalpy after the exchange less what the mass that crossed
        // carries, the vapour entering at the interface temperature or
        // leaving at the enthalpy of the node. Where the interface follows
        // the temperature of the node (a mixture), the gas side gives back
        // the share aG of the change of the interface temperature, which the
        // kept shares do not count and the comparison adds
        scalar saturatedError = 0;
        scalar mixtureError = 0;
        scalar interfaceShare = 0;

        for (label celli = 0; celli < 2; celli++)
        {
            for (const label nodei : {0, 2})
            {
                const scalar Y2 = Yv[nodei];
                const scalar Cp = (1 - Y2)*Cps[0] + Y2*Cps[1];
                const scalar mass = M0[celli][nodei];
                const scalar dM = M[celli][nodei] - mass;
                const scalar hNew = E[celli][nodei]/M[celli][nodei];

                const scalar dE = 0.5*(Ep[celli][nodei] - Em[celli][nodei]);
                const scalar dMass =
                    0.5*(Mp[celli][nodei] - Mm[celli][nodei]);

                // The interface of the pure vapour is at saturation; Ti
                // reports that of the last node of the cell, node 2
                const scalar Tinterface = nodei == 0 ? Tsat : TiBase[celli];
                const scalar dTinterface =
                    nodei == 0 ? 0 : 0.5*(TiPlus[celli] - TiMinus[celli]);

                const scalar hv = Cps[1]*(Tinterface - Tstd);

                const scalar heatGiven = mass*Cp*dT;

                const scalar keptMeasured =
                    dM > 0
                  ? (dE - dMass*hv - dM*Cps[1]*dTinterface)/heatGiven
                  : (dE - dMass*hNew)/heatGiven;

                // The share the gas side gives back as the interface follows
                // the temperature of the node
                const scalar aG =
                    bounded(KGs[celli], mass*Cp)*deltaT/(mass*Cp);
                const scalar interface =
                    aG*Cp*dTinterface/(Cp*dT)
                   *(dM > 0 ? scalar(1) : M[celli][nodei]/mass);

                const scalar share = kept[nodei][celli];

                Info<< "    cell " << celli << ", node " << nodei << ": "
                    << (dM > 0 ? "evaporating" : "condensing")
                    << ", kept share " << share << ", by the difference "
                    << keptMeasured << ", of which the interface "
                    << interface << endl;

                if (nodei == 0)
                {
                    saturatedError =
                        max(saturatedError, mag(keptMeasured - share));
                }
                else
                {
                    mixtureError =
                        max
                        (
                            mixtureError,
                            mag(keptMeasured - share - interface)
                        );
                    interfaceShare = max(interfaceShare, mag(interface));
                }
            }
        }

        Info<< "    largest difference of the kept share of the node of pure "
            << "vapour " << saturatedError << ", of a mixture with its "
            << "interface " << mixtureError << "; the interface takes back "
            << interfaceShare << " of the heat at most" << endl;

        check
        (
            saturatedError < 1e-6,
            "a node of vapour at saturation keeps the share of a heat the "
            "exchange gives: the gas side takes its share to the interface, "
            "vapour that condenses takes its own share of the rest"
        );

        check
        (
            mixtureError < 1e-4,
            "a node of a mixture keeps that share and what the gas side "
            "gives back as its interface follows its temperature"
        );
    }

    Info<< nl << nTested - nFailed << " of " << nTested << " checks passed"
        << nl << endl;

    return nFailed ? 1 : 0;
}


// ************************************************************************* //
