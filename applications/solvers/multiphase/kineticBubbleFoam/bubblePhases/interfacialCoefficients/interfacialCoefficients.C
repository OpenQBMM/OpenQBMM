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

\*---------------------------------------------------------------------------*/

#include "interfacialCoefficients.H"
#include "syncTools.H"
#include "noBubblePressure.H"
#include "PhaseCompressibleTurbulenceModel.H"
#include "zeroGradientFvPatchFields.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialCoefficients::interfacialCoefficients
(
    const dictionary& phaseProperties,
    const wordList& phaseNames,
    const dispersedPhase& bubbles,
    continuousPhase& liquid,
    const volScalarField& dLiquid
)
:
    bubbles_(bubbles),
    liquid_(liquid),
    dLiquid_(dLiquid),
    drag_(phaseProperties, "drag", phaseNames),
    virtualMass_(phaseProperties, "virtualMass", phaseNames),
    turbulentDispersion_(phaseProperties, "turbulentDispersion", phaseNames),
    pseudoTurbulence_(phaseProperties, "pseudoTurbulence", phaseNames),
    fluidMediatedStress_(phaseProperties, "fluidMediatedStress", phaseNames),
    lift_(phaseProperties, "lift", phaseNames),
    wallLubrication_(phaseProperties, "wallLubrication", phaseNames),
    bubblePressureModel_(phaseProperties, "bubblePressure", phaseNames),
    Kds_(bubbles.nNodes()),
    KdLs_(bubbles.nNodes()),
    Kts_(bubbles.nNodes()),
    Vms_(bubbles.nNodes()),
    Ds_(bubbles.nNodes()),
    Spfp_
    (
        IOobject
        (
            IOobject::groupName("Spfp", bubbles.name()),
            bubbles.mesh().time().timeName(),
            bubbles.mesh()
        ),
        bubbles.mesh(),
        dimensionedScalar
        (
            interfacialTransfer::fluidMediatedStressModel::dimK, 0
        ),
        zeroGradientFvPatchScalarField::typeName
    ),
    GAlpha_
    (
        IOobject
        (
            IOobject::groupName("GAlpha", bubbles.name()),
            bubbles.mesh().time().timeName(),
            bubbles.mesh()
        ),
        bubbles.mesh(),
        dimensionedScalar(dimless, 0)
    ),
    dGAlpha_
    (
        IOobject
        (
            IOobject::groupName("dGAlpha", bubbles.name()),
            bubbles.mesh().time().timeName(),
            bubbles.mesh()
        ),
        bubbles.mesh(),
        dimensionedScalar(dimless, 0)
    ),
    stressShare_
    (
        IOobject
        (
            IOobject::groupName("shareStress", bubbles.name()),
            bubbles.mesh().time().timeName(),
            bubbles.mesh()
        ),
        bubbles.mesh(),
        dimensionedScalar(dimless, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    closureShare_
    (
        IOobject
        (
            IOobject::groupName("shareClosure", bubbles.name()),
            bubbles.mesh().time().timeName(),
            bubbles.mesh()
        ),
        bubbles.mesh(),
        dimensionedScalar(dimless, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    surfaceCut_
    (
        IOobject
        (
            IOobject::groupName("surfaceCut", bubbles.name()),
            bubbles.mesh().time().timeName(),
            bubbles.mesh()
        ),
        bubbles.mesh(),
        dimensionedScalar(dimless, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    alphaBubblySide_
    (
        IOobject
        (
            IOobject::groupName("alphaBubblySide", bubbles.name()),
            bubbles.mesh().time().timeName(),
            bubbles.mesh()
        ),
        bubbles.mesh(),
        dimensionedScalar(dimless, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    Fs_(bubbles.nNodes()),
    KdSum_
    (
        IOobject("KdSum", bubbles.mesh().time().timeName(), bubbles.mesh()),
        bubbles.mesh(),
        dimensionedScalar(interfacialTransfer::dragModel::dimK, 0)
    ),
    KdLSum_
    (
        IOobject("KdLSum", bubbles.mesh().time().timeName(), bubbles.mesh()),
        bubbles.mesh(),
        dimensionedScalar(interfacialTransfer::dragModel::dimK, 0)
    ),
    VmSum_
    (
        IOobject("VmSum", bubbles.mesh().time().timeName(), bubbles.mesh()),
        bubbles.mesh(),
        dimensionedScalar(interfacialTransfer::virtualMassModel::dimK, 0)
    ),
    FSum_
    (
        IOobject("FSum", bubbles.mesh().time().timeName(), bubbles.mesh()),
        bubbles.mesh(),
        dimensionedVector(interfacialTransfer::liftModel::dimK, Zero)
    ),
    kPT_
    (
        IOobject
        (
            IOobject::groupName("kPT", liquid.name()),
            bubbles.mesh().time().timeName(),
            bubbles.mesh(),
            IOobject::NO_READ,
            pseudoTurbulence_.phase1Dispersed()
          ? IOobject::AUTO_WRITE
          : IOobject::NO_WRITE
        ),
        bubbles.mesh(),
        dimensionedScalar(interfacialTransfer::pseudoTurbulenceModel::dimK, 0)
    ),
    RPT_
    (
        IOobject
        (
            IOobject::groupName("RPT", liquid.name()),
            bubbles.mesh().time().timeName(),
            bubbles.mesh(),
            IOobject::NO_READ,
            pseudoTurbulence_.phase1Dispersed()
          ? IOobject::AUTO_WRITE
          : IOobject::NO_WRITE
        ),
        bubbles.mesh(),
        dimensionedSymmTensor
        (
            interfacialTransfer::pseudoTurbulenceModel::dimK,
            Zero
        )
    ),
    bubblePressure_
    (
        IOobject
        (
            IOobject::groupName("Pb", bubbles.name()),
            bubbles.mesh().time().timeName(),
            bubbles.mesh(),
            IOobject::NO_READ,
            hasBubblePressure() ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
        ),
        bubbles.mesh(),
        dimensionedScalar(interfacialTransfer::bubblePressureModel::dimP, 0)
    ),
    bubblePressureG_
    (
        IOobject
        (
            IOobject::groupName("GPb", bubbles.name()),
            bubbles.mesh().time().timeName(),
            bubbles.mesh()
        ),
        bubbles.mesh(),
        dimensionedScalar(dimless, 0)
    ),
    bubblePressureDG_
    (
        IOobject
        (
            IOobject::groupName("dGPb", bubbles.name()),
            bubbles.mesh().time().timeName(),
            bubbles.mesh()
        ),
        bubbles.mesh(),
        dimensionedScalar(dimless, 0)
    ),
    bubblePressureS_
    (
        IOobject
        (
            IOobject::groupName("SPb", bubbles.name()),
            bubbles.mesh().time().timeName(),
            bubbles.mesh()
        ),
        bubbles.mesh(),
        dimensionedScalar(interfacialTransfer::bubblePressureModel::dimP, 0),
        zeroGradientFvPatchScalarField::typeName
    ),
    bubblePressureShare_
    (
        IOobject
        (
            IOobject::groupName("sharePb", bubbles.name()),
            bubbles.mesh().time().timeName(),
            bubbles.mesh()
        ),
        bubbles.mesh(),
        dimensionedScalar(dimless, 0),
        zeroGradientFvPatchScalarField::typeName
    )
{
    // The pseudo-turbulence of the gas around the drops of the liquid is
    // not carried, the gas having no momentum equation of its own as a
    // phase
    if
    (
        pseudoTurbulence_.phase2Dispersed()
     || pseudoTurbulence_.continuousGiven()
    )
    {
        FatalIOErrorInFunction(phaseProperties)
            << "The pseudo-turbulence is carried for the " << liquid.name()
            << " around the nodes of " << bubbles.name() << " alone: give its "
            << "model for (" << bubbles.name() << " in " << liquid.name()
            << ") only." << nl << exit(FatalIOError);
    }

    // The bubble pressure is a pressure of the bubbles in the liquid
    if
    (
        bubblePressureModel_.phase2Dispersed()
     || bubblePressureModel_.continuousGiven()
    )
    {
        FatalIOErrorInFunction(phaseProperties)
            << "The bubble pressure is given for (" << bubbles.name()
            << " in " << liquid.name() << ") only." << nl
            << exit(FatalIOError);
    }

    // The stress is that of the bubbles dispersed in the liquid: its share
    // of the blend multiplies it on a face, which a model of another pair
    // has no part in
    if
    (
        fluidMediatedStress_.phase2Dispersed()
     || fluidMediatedStress_.continuousGiven()
    )
    {
        FatalIOErrorInFunction(phaseProperties)
            << "The fluid-mediated stress is given for (" << bubbles.name()
            << " in " << liquid.name() << ") only." << nl
            << exit(FatalIOError);
    }

    // A case of bubbles in a liquid gives a model of the stress they exert
    // on one another through it, or asks for none by name
    if (!fluidMediatedStress_.phase1Dispersed())
    {
        FatalIOErrorInFunction(phaseProperties)
            << "No model is given for (" << bubbles.name() << " in "
            << liquid.name() << ") in the fluidMediatedStress list. Give "
            << "one, as" << nl << nl
            << "    fluidMediatedStress" << nl
            << "    (" << nl
            << "        (" << bubbles.name() << " in " << liquid.name() << ")"
            << nl
            << "        {" << nl
            << "            type    Panicker;" << nl
            << "        }" << nl
            << "    );" << nl << nl
            << "or type none to run without one." << nl
            << exit(FatalIOError);
    }

    // The virtual mass of the bubbles is what gives them inertia against
    // the pressure and the liquid: without it the nodes respond to the
    // pressure at once, and the flow of bubbles is not well posed
    if (!virtualMass_.active())
    {
        FatalIOErrorInFunction(phaseProperties)
            << "No virtual mass model is given for the bubbles: bubbly flows "
            << "need one, as (" << bubbles.name() << " in " << liquid.name()
            << ") with type constantCoefficient and Cvm 0.5." << nl
            << exit(FatalIOError);
    }
}


// * * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

bool Foam::interfacialCoefficients::liquidDispersed() const
{
    return
        drag_.phase2Dispersed()
     || virtualMass_.phase2Dispersed()
     || turbulentDispersion_.phase2Dispersed()
     || lift_.phase2Dispersed()
     || wallLubrication_.phase2Dispersed();
}


bool Foam::interfacialCoefficients::hasBubblePressure() const
{
    return
        bubblePressureModel_.phase1Dispersed()
     && !isA<interfacialTransfer::bubblePressureModels::noBubblePressure>
        (
            bubblePressureModel_.model1In2()
        );
}


bool Foam::interfacialCoefficients::packingRegime() const
{
    return
        hasBubblePressure()
     && bubblePressureModel_.model1In2().alphaMax() <= 1;
}


void Foam::interfacialCoefficients::correctClosureShare()
{
    if (!packingRegime())
    {
        return;
    }

    // The fluid-mediated stress and the bubble pressure are those of
    // bubbles in the liquid. At or above the packing limit of the bubble
    // pressure a cell holds no bubbles: its gas is the phase itself. A
    // cell below the limit with such a cell around one of its points is
    // cut by the surface between the two, and its volume fraction, a mean
    // over the bubbles below and the gas above, is no state of the
    // bubbles. Neither is given a share.
    const fvMesh& mesh = bubbles_.mesh();
    const scalar alphaMax = bubblePressureModel_.model1In2().alphaMax();
    const scalarField& alpha = bubbles_.primitiveField();
    const labelListList& cellPoints = mesh.cellPoints();

    scalarField pointMax(mesh.nPoints(), -GREAT);
    scalarField pointMin(mesh.nPoints(), GREAT);

    forAll(cellPoints, celli)
    {
        for (const label pointi : cellPoints[celli])
        {
            pointMax[pointi] = max(pointMax[pointi], alpha[celli]);
            pointMin[pointi] = min(pointMin[pointi], alpha[celli]);
        }
    }

    syncTools::syncPointList(mesh, pointMax, maxEqOp<scalar>(), -GREAT);
    syncTools::syncPointList(mesh, pointMin, minEqOp<scalar>(), GREAT);

    scalarField& share = closureShare_.primitiveFieldRef();
    scalarField& cut = surfaceCut_.primitiveFieldRef();
    scalarField& bubblySide = alphaBubblySide_.primitiveFieldRef();

    forAll(cellPoints, celli)
    {
        scalar around = -GREAT;
        scalar least = GREAT;

        for (const label pointi : cellPoints[celli])
        {
            around = max(around, pointMax[pointi]);
            least = min(least, pointMin[pointi]);
        }

        share[celli] = around < alphaMax ? 1 : 0;
        cut[celli] = (alpha[celli] < alphaMax && around >= alphaMax) ? 1 : 0;
        bubblySide[celli] = least;
    }

    closureShare_.correctBoundaryConditions();
    surfaceCut_.correctBoundaryConditions();
    alphaBubblySide_.correctBoundaryConditions();
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialCoefficients::bubblyAlpha() const
{
    // A cell the surface cuts holds the bubbles of the liquid below and
    // the gas above: the models of the bubbles in the liquid read the
    // fraction of the bubbles on the side of the liquid there, and the
    // cell's own everywhere else
    tmp<volScalarField> talpha
    (
        new volScalarField("bubblyAlpha", bubbles_)
    );

    if (packingRegime())
    {
        scalarField& alpha = talpha.ref().primitiveFieldRef();

        forAll(alpha, celli)
        {
            if (surfaceCut_[celli] > 0)
            {
                alpha[celli] = alphaBubblySide_[celli];
            }
        }

        talpha.ref().correctBoundaryConditions();
    }

    return talpha;
}


void Foam::interfacialCoefficients::correct()
{
    const fvMesh& mesh = bubbles_.mesh();
    const Time& runTime = mesh.time();
    const dispersedPhase& bubbles = bubbles_;
    continuousPhase& liquid = liquid_;
    const label nNodes = bubbles.nNodes();

    const volScalarField nuLiquid(liquid.thermo().nu());
    const volScalarField nutLiquid(liquid.turbulence().nut());

    // The forces read the liquid that is there, its transported mass at
    // its density; the regime of the blend reads the fraction the gas
    // leaves. In a cell of gas with a trace of liquid the derived fraction
    // is the gas's shortfall of the cell, or zero where the gas overfills
    // it, and the drag of the mist on the gas would switch with the clip
    const volScalarField alphaLiquid(liquid.alphaFromMass());


    // The fraction of the bubbles their drag model reads
    const volScalarField alphaBubbly(bubblyAlpha());

    interfacialTransfer::phaseState liquidState
    (
        liquid.name(),
        alphaLiquid,
        liquid,
        dLiquid_,
        liquid.U(),
        liquid.rho(),
        nuLiquid,
        liquid.residualAlpha(),
        1
    );

    // The turbulence of the liquid, for the models of turbulent dispersion
    liquidState.setTurbulentViscosity(nutLiquid);

    KdSum_ = dimensionedScalar(KdSum_.dimensions(), 0);
    KdLSum_ = dimensionedScalar(KdLSum_.dimensions(), 0);
    VmSum_ = dimensionedScalar(VmSum_.dimensions(), 0);
    FSum_ = dimensionedVector(FSum_.dimensions(), Zero);
    Spfp_ = dimensionedScalar(Spfp_.dimensions(), 0);
    GAlpha_ = dimensionedScalar(dimless, 0);
    dGAlpha_ = dimensionedScalar(dimless, 0);
    stressShare_ = dimensionedScalar(dimless, 0);

    // The pseudo-turbulence of the liquid, summed over the nodes: its
    // energy and its stress, and the diffusivities of the energy of the
    // liquid, on its molecular thermal diffusivity, and of its species, on
    // their molecular one, where the liquid has them
    kPT_ = dimensionedScalar(kPT_.dimensions(), 0);
    RPT_ = dimensionedSymmTensor(RPT_.dimensions(), Zero);

    volSymmTensorField alphaPTL
    (
        IOobject("alphaPTL", runTime.timeName(), mesh),
        mesh,
        dimensionedSymmTensor(dimViscosity, Zero)
    );

    volSymmTensorField DPTL
    (
        IOobject("DPTL", runTime.timeName(), mesh),
        mesh,
        dimensionedSymmTensor(dimViscosity, Zero)
    );

    tmp<volScalarField> alphaMolecularL;
    tmp<volScalarField> DMolecularL;

    if (pseudoTurbulence_.phase1Dispersed())
    {
        if (bubbles.energy())
        {
            alphaMolecularL =
                liquid.thermo().kappa()/(liquid.rho()*liquid.thermo().Cp());
        }

        if (liquid.inertIndex() >= 0)
        {
            DMolecularL = nuLiquid/liquid.Sc();
        }
    }

    // The drag coefficient of the row of a node at a state of the node: the
    // floor of a drag coefficient at a residual fraction belongs to the row
    // of the phase it floors, the force on the other phase being on the
    // fraction that is there, so the row of the node takes the node
    // dispersed floored and the liquid dispersed unfloored. The tangent of
    // the drag is taken on the same coefficient at a stepped slip
    auto nodeRowDrag = [&]
    (
        const interfacialTransfer::phaseState& state
    ) -> tmp<volScalarField>
    {
        tmp<volScalarField> tK
        (
            volScalarField::New
            (
                "Kd",
                mesh,
                dimensionedScalar(interfacialTransfer::dragModel::dimK, Zero)
            )
        );
        volScalarField& K = tK.ref();

        if (drag_.continuousGiven())
        {
            K +=
                drag_.shareContinuous(state, liquidState)
               *drag_.continuousModel().K
                (
                    interfacialTransfer::orderedPair(state, liquidState)
                );
        }

        if (drag_.phase1Dispersed())
        {
            // The drag model of the bubbles in the liquid, its swarm
            // correction above all, on the fraction of the bubbles: not
            // on the mean of a cell the surface cuts
            const interfacialTransfer::phaseState bubblyState
            (
                state.name(),
                state.alpha(),
                alphaBubbly,
                state.d(),
                state.U(),
                state.rho(),
                state.nu(),
                bubbles.residualAlpha(),
                nNodes
            );

            K +=
                drag_.share1In2(state, liquidState)
               *drag_.model1In2().K
                (
                    interfacialTransfer::orderedPair(bubblyState, liquidState)
                );
        }

        if (drag_.phase2Dispersed())
        {
            const interfacialTransfer::orderedPair liquidInGas
            (
                liquidState, state
            );

            K +=
                drag_.share2In1(state, liquidState)
               *liquidInGas.alpha()*drag_.model2In1().Ki(liquidInGas);
        }

        return tK;
    };

    forAll(Kds_, nodei)
    {
        // The viscosity of the node, its own with nodeTransport
        const volScalarField nuBubbles(bubbles.nu(nodei));

        const interfacialTransfer::phaseState nodeState
        (
            bubbles.name(),
            bubbles.alpha(nodei),
            bubbles,
            bubbles.d(nodei),
            bubbles.U(nodei),
            bubbles.rho(nodei),
            nuBubbles,
            bubbles.residualAlpha(),
            nNodes
        );

        Kds_.set(nodei, nodeRowDrag(nodeState));

        // The drag coefficient of the row of the liquid, the opposite of
        // the node's: the liquid dispersed floored and the node dispersed
        // unfloored
        {
            const interfacialTransfer::orderedPair gasInLiquid
            (
                nodeState, liquidState
            );
            const interfacialTransfer::orderedPair liquidInGas
            (
                liquidState, nodeState
            );

            volScalarField KL(0*Kds_[nodei]);

            if (drag_.continuousGiven())
            {
                const volScalarField K
                (
                    drag_.shareContinuous(nodeState, liquidState)
                   *drag_.continuousModel().K(gasInLiquid)
                );
                KL += K;
            }

            if (drag_.phase1Dispersed())
            {
                const volScalarField s(drag_.share1In2(nodeState, liquidState));
                const interfacialTransfer::dragModel& m = drag_.model1In2();

                const interfacialTransfer::phaseState bubblyState
                (
                    nodeState.name(),
                    nodeState.alpha(),
                    alphaBubbly,
                    nodeState.d(),
                    nodeState.U(),
                    nodeState.rho(),
                    nodeState.nu(),
                    bubbles.residualAlpha(),
                    nNodes
                );
                const interfacialTransfer::orderedPair bubblesInLiquid
                (
                    bubblyState, liquidState
                );

                KL += s*bubblesInLiquid.alpha()*m.Ki(bubblesInLiquid);
            }

            if (drag_.phase2Dispersed())
            {
                const volScalarField s(drag_.share2In1(nodeState, liquidState));
                const interfacialTransfer::dragModel& m = drag_.model2In1();
                KL += s*m.K(liquidInGas);
            }

            KdLs_.set(nodei, new volScalarField(KL));
        }
        Vms_.set(nodei, virtualMass_.K(nodeState, liquidState));

        if (pseudoTurbulence_.phase1Dispersed())
        {
            const interfacialTransfer::orderedPair pairPT
            (
                nodeState,
                liquidState
            );
            const interfacialTransfer::pseudoTurbulenceModel& modelPT =
                pseudoTurbulence_.model1In2();
            const volScalarField sharePT
            (
                pseudoTurbulence_.share1In2(nodeState, liquidState)
            );

            kPT_ += sharePT*modelPT.k(pairPT);
            RPT_ += sharePT*modelPT.K(pairPT);

            if (alphaMolecularL.valid())
            {
                alphaPTL += sharePT*modelPT.alphaPT(pairPT, alphaMolecularL());
            }

            if (DMolecularL.valid())
            {
                DPTL += sharePT*modelPT.alphaPT(pairPT, DMolecularL());
            }
        }

        Ds_.set(nodei, turbulentDispersion_.K(nodeState, liquidState));

        // The node's share of the fluid-mediated stress per unit of
        // G(alpha_G), on its own slip, by its fraction among the bubbles
        // (the threshold of the model is on 0.001 of them, so below it the
        // share divides nothing by nothing). Its gradient on a face is
        // taken with S from the side holding more of the bubbles
        // (bubbleSystem::nodeMomenta), so a cell of few bubbles next to a
        // dense layer is pushed at the layer's slip, not at its own. The
        // stress has no flux through a boundary: its normal gradient is
        // zero there. S is that of the model of the bubbles in the liquid:
        // the share of the blend multiplies the stress on a face and is
        // not differentiated with it (bubbleSystem::nodeMomenta).
        if (fluidMediatedStress_.phase1Dispersed())
        {
            Spfp_ +=
                bubbles.alpha(nodei)/max(bubbles, scalar(0.001))
               *fluidMediatedStress_.model1In2().K
                (
                    interfacialTransfer::orderedPair(nodeState, liquidState)
                );

            // The share of the blend where the bubbles are dispersed, the
            // same for every node
            if (nodei == 0)
            {
                if (packingRegime())
                {
                    stressShare_ = closureShare_;
                }
                else
                {
                    stressShare_ =
                        fluidMediatedStress_.share1In2
                        (
                            nodeState,
                            liquidState
                        );
                }
            }
        }

        // The explicit forces: the bubble pressure is not one of them, but
        // a face term of the node fluxes (bubbleSystem::nodeMomenta)
        Fs_.set
        (
            nodei,
            new volVectorField
            (
                IOobject
                (
                    IOobject::groupName
                    (
                        "F",
                        IOobject::groupName(bubbles.name(), Foam::name(nodei))
                    ),
                    runTime.timeName(),
                    mesh
                ),
                lift_.K(nodeState, liquidState)
              + wallLubrication_.K(nodeState, liquidState)
            )
        );

        // The tangent of the drag in the velocity of the node: the drag
        // coefficient grows with the slip, and taken at the slip of the
        // last iteration it overshoots it, all the more for a node whose
        // inertia is that of its gas alone. The drag is linearised about
        // the slip of the iteration, Kt = Kd (1 + dln Kd/dln |U_r|), the
        // logarithmic derivative a difference of the coefficient of the row
        // of the node at a slip larger by slipStep, in which the fractions
        // and their floors cancel, floored at zero.
        const scalar slipStep = 0.01;

        const volVectorField Ustep
        (
            liquid.U() + (1 + slipStep)*(bubbles.U(nodei) - liquid.U())
        );

        const interfacialTransfer::phaseState stepState
        (
            bubbles.name(),
            bubbles.alpha(nodei),
            bubbles,
            bubbles.d(nodei),
            Ustep,
            bubbles.rho(nodei),
            nuBubbles,
            bubbles.residualAlpha(),
            nNodes
        );

        const volScalarField Kstep(nodeRowDrag(stepState));

        const dimensionedScalar KSmall(Kds_[nodei].dimensions(), VSMALL);

        Kts_.set
        (
            nodei,
            Kds_[nodei]
           *(
                1
              + max
                (
                    log(max(Kstep, KSmall)/max(Kds_[nodei], KSmall))
                   /Foam::log(1 + slipStep),
                    scalar(0)
                )
            )
        );

        KdSum_ += Kds_[nodei];
        KdLSum_ += KdLs_[nodei];
        VmSum_ += Vms_[nodei];
        FSum_ += Fs_[nodei];
    }

    // G and G' of the model of the bubbles in the liquid on the fraction of
    // all the bubbles of the cell
    if (fluidMediatedStress_.phase1Dispersed())
    {
        const interfacialTransfer::fluidMediatedStressModel& model =
            fluidMediatedStress_.model1In2();

        GAlpha_ = model.G(bubbles);
        dGAlpha_ = model.dGdAlpha(bubbles);
    }

    Spfp_.correctBoundaryConditions();
    stressShare_.correctBoundaryConditions();

    if (pseudoTurbulence_.phase1Dispersed())
    {
        liquid.setPseudoTurbulentDiffusivities(alphaPTL, DPTL);
    }

    // The bubble pressure on the holdup of the latest transport
    correctBubblePressure();
}


void Foam::interfacialCoefficients::correctBubblePressure()
{
    if (!hasBubblePressure())
    {
        return;
    }

    const dispersedPhase& bubbles = bubbles_;
    const continuousPhase& liquid = liquid_;

    const volScalarField nuBubbles(bubbles.thermo().nu());
    const volScalarField nuLiquid(liquid.thermo().nu());
    const volScalarField alphaLiquid(liquid.alphaFromMass());

    // The phase as a whole, as one node: its volume fraction, its mean
    // diameter and its mean velocity
    const interfacialTransfer::phaseState bubblesState
    (
        bubbles.name(),
        bubbles,
        bubbles,
        bubbles.d(),
        bubbles.U(),
        bubbles.rho(),
        nuBubbles,
        bubbles.residualAlpha(),
        1
    );

    const interfacialTransfer::phaseState liquidState
    (
        liquid.name(),
        alphaLiquid,
        liquid,
        dLiquid_,
        liquid.U(),
        liquid.rho(),
        nuLiquid,
        liquid.residualAlpha(),
        1
    );

    const interfacialTransfer::orderedPair pair(bubblesState, liquidState);

    const interfacialTransfer::bubblePressureModel& model =
        bubblePressureModel_.model1In2();

    // The share of the blend the bubbles dispersed in the liquid get: nil
    // where the gas is the phase itself, in the headspace above a surface
    // and in the surface row that fills with gas, where the model, on the
    // fraction and the slip of the gas against a liquid below its residual
    // fraction, is not nil on its own (FoxBatchelorSingleBubble grows
    // through close packing). With a packing limit the share is closureShare, set
    // on the fractions of the start of the step: one in the region of the
    // bubbles, nil at and above the limit, where G diverges, and in the
    // cells next to such a cell
    const volScalarField share
    (
        packingRegime()
      ? tmp<volScalarField>(new volScalarField("share", closureShare_))
      : bubblePressureModel_.share1In2(bubblesState, liquidState)
    );

    // The velocity scale of the model, S: the slip of the phase, or the
    // terminal slip of the bubbles under the drag model of the pair
    const interfacialTransfer::dragModel& drag = drag_.model1In2();

    bubblePressureG_ = share*model.G(bubbles);
    bubblePressureDG_ = share*model.dGdAlpha(bubbles);
    bubblePressureS_ = model.S(pair, drag);
    bubblePressureS_.correctBoundaryConditions();

    // The pressure from the relation that defines G, alpha P = G S, on the
    // scale found once: a model whose scale is a terminal slip solves a
    // fixed point for it
    bubblePressure_ =
        bubblePressureG_*bubblePressureS_
       /max(bubbles, dimensionedScalar(dimless, VSMALL));
    bubblePressureShare_ = share;
    bubblePressureShare_.correctBoundaryConditions();
}


// ************************************************************************* //
