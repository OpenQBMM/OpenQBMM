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
    Test-BubbleEvaporation

Description
    Checks the evaporation of the solvent of a liquid into the bubbles of
    kineticBubbleFoam and its condensation from them
    (dispersedPhase::evaporate).

    - The vapour pressure of the Antoine model is 10^(A - B/(C + T)) (to
      1e-14), 3554 Pa for water at 300 K.
    - Three nodes of nitrogen and water vapour of 1, 2 and 3 mm, one dry at
      290 K, one half vapour at 330 K and one a tenth at 360 K, next to a
      liquid at 300 K whose interface holds the vapour at 0.02 kg/m^3. Over
      a step the vapour of every node relaxes towards alpha_i c_v*, the one
      in equilibrium with the interface, by the share 1 - exp(-6 kG dt/d) of
      the difference, kG = Sh D/d and D = mu/(rho Sc) (to 1e-10): the dry
      node takes vapour, the others give it up.
    - The liquid receives the mass the nodes lose (to 1e-12), and the energy
      is conserved, the latent heat included: the sensible enthalpy the
      nodes and the liquid gain is what the enthalpies of formation lose,
      dHc per kilogram evaporated (to 1e-10 of the latent heat of the vapour
      that changed phase).
    - A node that condenses keeps its temperature (to 1e-12).
    - The rate takes the weight of the bubbles dispersed in the water in the
      linear blend of the mass transfer, 1 - f1, of thresholds 0.7 and 0.9
      of the gas fraction, on the same nodes at gas fractions of 0.1, 0.8,
      0.95 and one. At 0.1 the weight is one, and the mass and the enthalpy
      the water receives, the vapour entering at the temperature of the
      water and leaving at that of the node, are those of the share
      1 - exp(-6 kG dt/d) (to 1e-12). At 0.8 the weight is its closed form,
      1 - (alpha_G - 0.7)/0.2, and the share 1 - exp(-(1 - f1) 6 kG dt/d)
      (to 1e-12). At 0.95 and in gas alone the weight is zero and nothing is
      exchanged: the mass and the enthalpy are exactly zero, the nodes
      unchanged.

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "continuousPhase.H"
#include "dispersedPhase.H"
#include "basicSpecieMixture.H"
#include "vapourPressureModel.H"
#include "blendedInterfacialModels.H"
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


    Info<< nl << "The vapour pressure of Antoine's equation" << endl;

    {
        const scalar A = 9.6543;
        const scalar B = 1435.264;
        const scalar C = -64.848;

        dictionary dict;
        dict.add("type", "Antoine");
        dict.add("A", A);
        dict.add("B", B);
        dict.add("C", C);

        autoPtr<interfacialTransfer::vapourPressureModel> model
        (
            interfacialTransfer::vapourPressureModel::New(dict)
        );

        scalar largest = 0;

        for (const scalar T : {280.0, 300.0, 330.0, 360.0})
        {
            largest =
                max
                (
                    largest,
                    relative(model->pSat(T), Foam::pow(10.0, A - B/(C + T)))
                );
        }

        Info<< "    largest relative error " << largest << "; "
            << model->pSat(300) << " Pa at 300 K" << endl;

        check
        (
            largest < 1e-14 && mag(model->pSat(300) - 3554.2) < 1,
            "the vapour pressure is 10^(A - B/(C + T)), 3554 Pa for water at "
            "300 K"
        );
    }


    Info<< nl << "Evaporation and condensation" << endl;

    // The bubbles: nitrogen and water vapour
    const scalarList W({28.0134, 18.015});
    const scalarList Cps({1040, 1864});
    const scalar Tstd = 298.15;
    const scalar RR = constant::thermodynamic::RR;
    const scalar p0 = bubbles.thermo().p()[0];

    const scalarList diameters({1e-3, 2e-3, 3e-3});
    const scalarList alphas({0.033, 0.034, 0.033});
    const scalarList temperatures({290, 330, 360});
    const scalarList Yv({0.0, 0.5, 0.1});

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

    // The number of the bubbles of every cell, in units of the fractions
    // above: a gas fraction of 0.1 in the first cell and beyond the fourth,
    // below the thresholds of the blend; 0.8 in the second, between them;
    // 0.95 in the third, above them; one in the fourth, gas alone. In the
    // last two the inversion clips a mass fraction of the dry node, zero or
    // one, to its support at round-off, and warns of it
    scalarField scale(mesh.nCells(), 1.0);
    scale[1] = 8;
    scale[2] = 9.5;
    scale[3] = 10;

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

        moments[mi].primitiveFieldRef() = m*scale;
        moments[mi].correctBoundaryConditions();
    }

    quadrature.updateQuadrature();
    bubbles.correct();

    // The weight of every node dispersed in the water in the blend of the
    // mass transfer, 1 - f1, as the solver gives it to the evaporation
    const interfacialTransfer::blendedMassTransfer massTransfer
    (
        phaseProperties,
        "massTransfer",
        phases
    );

    const volScalarField nuL(liquid.nu());

    const interfacialTransfer::phaseState liquidState
    (
        liquid.name(),
        liquid,
        liquid,
        bubbles.d(),
        liquid.U(),
        liquid.rho(),
        nuL,
        liquid.residualAlpha(),
        1
    );

    PtrList<volScalarField> blendWeights(quadrature.nodes().size());

    forAll(blendWeights, nodei)
    {
        const volScalarField nuG(bubbles.nu(nodei));

        const interfacialTransfer::phaseState nodeState
        (
            bubbles.name(),
            bubbles.alpha(nodei),
            bubbles,
            bubbles.d(nodei),
            bubbles.U(nodei),
            bubbles.rho(nodei),
            nuG,
            bubbles.residualAlpha(),
            quadrature.nodes().size()
        );

        blendWeights.set
        (
            nodei,
            massTransfer.share1In2(nodeState, liquidState)
        );
    }

    // The interface at 300 K, holding the vapour at 0.02 kg/m^3; the latent
    // heat is the enthalpy of formation of the vapour, that of the liquid
    // being zero
    const scalar TL = 300;
    const scalar cv = 0.02;
    const scalar Sh = 6.58;
    const scalar Sc = 0.6;
    const scalar dHc = 2.442e6;
    const scalar deltaT = runTime.deltaTValue();
    const label jv = 1;

    const volScalarField cvStar
    (
        volScalarField::New("cvStar", mesh, dimensionedScalar(dimDensity, cv))
    );

    const volScalarField Tliquid
    (
        volScalarField::New
        (
            "TL",
            mesh,
            dimensionedScalar(dimTemperature, TL)
        )
    );

    // The state of every node in the first cell before the step, and the
    // change of its vapour the relaxation gives
    const label celli = 0;
    const scalar muG = bubbles.thermo().mu()()[celli];
    const label nNodes = quadrature.nodes().size();

    scalarList vapourBefore(nNodes);
    scalarList expectedChange(nNodes);
    scalarList energyBefore(nNodes);
    scalarList massBefore(nNodes);
    scalarList Tbefore(nNodes);

    forAll(quadrature.nodes(), nodei)
    {
        const volVelocityNode& node = quadrature.nodes()[nodei];
        const scalar w = node.weight()[celli];
        const scalar m = node.abscissae()[0][celli];
        const scalar d = bubbles.d(nodei)[celli];
        const scalar rho = bubbles.rho(nodei)[celli];
        const scalar alpha = bubbles.alpha(nodei)[celli];

        massBefore[nodei] = w*m;
        vapourBefore[nodei] = w*m*bubbles.Y(nodei, jv)[celli];
        energyBefore[nodei] = w*m*bubbles.h(nodei)[celli];
        Tbefore[nodei] = bubbles.T(nodei)[celli];

        const scalar kG = Sh*muG/(rho*Sc)/d;
        const scalar share = 1 - Foam::exp(-6*kG*deltaT/d);

        expectedChange[nodei] = share*(alpha*cv - vapourBefore[nodei]);
    }

    // The same in the four cells of the blend, with the weight of the
    // linear blend in closed form, 1 - (alpha_G - 0.7)/(0.9 - 0.7) between
    // zero and one; the mass and the enthalpy the water receives, the
    // vapour entering at the temperature of the water and leaving at that
    // of the node
    const labelList blendCells({0, 1, 2, 3});
    const label nBlendCells = blendCells.size();

    scalarList alphaG(nBlendCells);
    scalarList closedWeight(nBlendCells);
    scalarList closedGamma(nBlendCells, Zero);
    scalarList closedH(nBlendCells, Zero);
    List<scalarList> closedChange(nBlendCells, scalarList(nNodes));
    List<scalarList> vapour0(nBlendCells, scalarList(nNodes));
    List<scalarList> h0(nBlendCells, scalarList(nNodes));

    forAll(blendCells, ci)
    {
        const label c = blendCells[ci];

        alphaG[ci] = bubbles[c];
        closedWeight[ci] =
            1
          - min
            (
                max((alphaG[ci] - 0.7)/(0.9 - 0.7), scalar(0)),
                scalar(1)
            );

        const scalar muGc = bubbles.thermo().mu()()[c];

        forAll(quadrature.nodes(), nodei)
        {
            const volVelocityNode& node = quadrature.nodes()[nodei];
            const scalar w = node.weight()[c];
            const scalar m = node.abscissae()[0][c];
            const scalar d = bubbles.d(nodei)[c];
            const scalar rho = bubbles.rho(nodei)[c];
            const scalar alpha = bubbles.alpha(nodei)[c];
            const scalar Ti = bubbles.T(nodei)[c];

            vapour0[ci][nodei] = w*m*bubbles.Y(nodei, jv)[c];
            h0[ci][nodei] = bubbles.h(nodei)[c];

            const scalar kG = Sh*muGc/(rho*Sc)/d;
            const scalar share =
                -std::expm1(-closedWeight[ci]*6*kG*deltaT/d);
            const scalar dM = share*(alpha*cv - vapour0[ci][nodei]);

            const scalar hv = Cps[1]*((dM > 0 ? TL : Ti) - Tstd);

            closedChange[ci][nodei] = dM;
            closedGamma[ci] -= dM/deltaT;
            closedH[ci] -= dM*(hv + dHc)/deltaT;
        }
    }

    volScalarField H
    (
        volScalarField::New("H", mesh, dimensionedScalar(dimPower/dimVolume, 0))
    );

    const volScalarField Gamma
    (
        bubbles.evaporate(jv, cvStar, Tliquid, blendWeights, Sh, Sc, dHc, H)
    );

    scalar relaxationError = 0;
    scalar gained = 0;
    scalar energyGained = 0;
    scalar changed = 0;
    scalar condensedTError = 0;
    label nEvaporating = 0;
    label nCondensing = 0;

    forAll(quadrature.nodes(), nodei)
    {
        const volVelocityNode& node = quadrature.nodes()[nodei];
        const scalar w = node.weight()[celli];
        const scalar m = node.abscissae()[0][celli];

        const scalar dM = w*m*bubbles.Y(nodei, jv)[celli] - vapourBefore[nodei];

        relaxationError =
            max
            (
                relaxationError,
                mag(dM - expectedChange[nodei])
               /max(mag(expectedChange[nodei]), VSMALL)
            );

        gained += w*m - massBefore[nodei];
        energyGained += w*m*bubbles.h(nodei)[celli] - energyBefore[nodei];
        changed += dM;

        if (expectedChange[nodei] > 0)
        {
            nEvaporating++;
        }
        else
        {
            nCondensing++;

            condensedTError =
                max
                (
                    condensedTError,
                    relative(bubbles.T(nodei)[celli], Tbefore[nodei])
                );
        }
    }

    const scalar massError =
        mag(gained + Gamma[celli]*deltaT)/mag(gained);

    // The sensible enthalpy the nodes and the liquid gain is what the
    // enthalpies of formation lose, dHc for every kilogram evaporated
    const scalar energyError =
        mag(energyGained + H[celli]*deltaT + dHc*changed)
       /(dHc*mag(changed));

    Info<< "    " << nEvaporating << " nodes evaporating, " << nCondensing
        << " condensing: the largest relative error of the change of their "
        << "vapour " << relaxationError << "; of the mass the liquid "
        << "receives " << massError << "; of the energy, relative to the "
        << "latent heat of what changed, " << energyError << "; of the "
        << "temperature of a node that condenses " << condensedTError << endl;

    check
    (
        nEvaporating > 0 && nCondensing > 0 && relaxationError < 1e-10,
        "the vapour of every node relaxes towards the equilibrium with the "
        "interface by 1 - exp(-6 kG dt/d) of the difference, both ways"
    );

    check
    (
        massError < 1e-12,
        "the liquid receives what the nodes lose"
    );

    check
    (
        energyError < 1e-10,
        "the energy is conserved, the latent heat included"
    );

    check
    (
        condensedTError < 1e-12,
        "a node that condenses keeps its temperature"
    );


    Info<< nl << "Evaporation on the weight of the blend" << endl;

    // The weight of the blend, its closed form, the change of the vapour of
    // every node, the mass and the enthalpy the water receives, in every
    // cell of the blend
    scalarList weightError(nBlendCells, Zero);
    scalarList changeError(nBlendCells, Zero);
    scalarList GammaError(nBlendCells, Zero);
    scalarList HError(nBlendCells, Zero);
    boolList untouched(nBlendCells, true);

    forAll(blendCells, ci)
    {
        const label c = blendCells[ci];

        forAll(quadrature.nodes(), nodei)
        {
            const volVelocityNode& node = quadrature.nodes()[nodei];
            const scalar w = node.weight()[c];
            const scalar m = node.abscissae()[0][c];

            const scalar vapour = w*m*bubbles.Y(nodei, jv)[c];
            const scalar dM = vapour - vapour0[ci][nodei];

            weightError[ci] =
                max
                (
                    weightError[ci],
                    mag(blendWeights[nodei][c] - closedWeight[ci])
                );

            changeError[ci] =
                max
                (
                    changeError[ci],
                    relative(dM, closedChange[ci][nodei])
                );

            untouched[ci] =
                untouched[ci]
             && vapour == vapour0[ci][nodei]
             && bubbles.h(nodei)[c] == h0[ci][nodei];
        }

        GammaError[ci] = relative(Gamma[c], closedGamma[ci]);
        HError[ci] = relative(H[c], closedH[ci]);

        Info<< "    gas fraction " << alphaG[ci] << ": weight "
            << blendWeights[0][c] << ", closed form " << closedWeight[ci]
            << " (largest difference " << weightError[ci] << "); mass to "
            << "the water " << Gamma[c] << " kg/m^3/s, enthalpy "
            << H[c] << " W/m^3; the largest relative error of the change "
            << "of the vapour " << changeError[ci] << ", of the mass "
            << GammaError[ci] << ", of the enthalpy " << HError[ci] << endl;
    }

    // The closed form of the weight is exactly one below the thresholds and
    // exactly zero above them, so that a difference of zero is the weight
    // itself
    check
    (
        closedWeight[0] == 1 && weightError[0] == 0
     && changeError[0] < 1e-12 && GammaError[0] < 1e-12 && HError[0] < 1e-12,
        "where the bubbles are dispersed in the water the weight is one and "
        "the mass and the enthalpy the water receives are those of the share "
        "1 - exp(-6 kG dt/d)"
    );

    check
    (
        closedWeight[1] > 0.4 && closedWeight[1] < 0.6
     && weightError[1] < 1e-12
     && changeError[1] < 1e-12 && GammaError[1] < 1e-12 && HError[1] < 1e-12,
        "between the thresholds of the blend the share is "
        "1 - exp(-(1 - f1) 6 kG dt/d), and the mass and the enthalpy the "
        "water receives follow"
    );

    {
        bool dry = true;

        for (const label ci : {2, 3})
        {
            const label c = blendCells[ci];

            dry =
                dry
             && closedWeight[ci] == 0 && weightError[ci] == 0
             && Gamma[c] == 0 && H[c] == 0 && untouched[ci];
        }

        check
        (
            dry,
            "above the thresholds of the blend and in gas alone the weight is "
            "zero, and nothing is exchanged: the mass and the enthalpy the "
            "water receives are zero, the nodes unchanged"
        );
    }

    Info<< nl << nTested - nFailed << " of " << nTested << " checks passed"
        << nl << endl;

    return nFailed ? 1 : 0;
}


// ************************************************************************* //
