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

#include "bubbleSources.H"
#include "bubbleSystem.H"
#include "wallBoilingFvPatchScalarField.H"
#include "heatFluxPartitionModel.H"
#include "basicSpecieMixture.H"
#include "fvcVolumeIntegrate.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::bubbleSources::checkDropDiameter() const
{
    if
    (
        (
            heat_.model().phase2Dispersed()
         || species_.model().phase2Dispersed()
        )
     && gMin(dLiquidTransfer_.primitiveField()) <= 0
    )
    {
        FatalIOErrorInFunction(fluid_)
            << "A model of the heat or the mass of " << fluid_.liquid().name()
            << " dispersed in " << fluid_.bubbles().name() << " is given, "
            << "which needs the diameter dTransfer, or d, of "
            << fluid_.liquid().name() << " in its dictionary." << nl
            << exit(FatalIOError);
    }
}


void Foam::bubbleSources::solventMoleFraction(stepState& state) const
{
    const continuousPhase& liquid = fluid_.liquid();
    volScalarField& xs = state.xs;

    if (liquid.species())
    {
        const basicSpecieMixture& compositionL = liquid.composition();
        const label s = liquid.inertIndex();

        forAll(xs, celli)
        {
            scalar moles = 0;

            forAll(compositionL.Y(), j)
            {
                moles +=
                    max(compositionL.Y(j)[celli], scalar(0))
                   /compositionL.W(j);
            }

            if (moles > 0)
            {
                xs[celli] =
                    max(compositionL.Y(s)[celli], scalar(0))
                   /compositionL.W(s)/moles;
            }
        }
    }
}


void Foam::bubbleSources::coefficients(stepState& state) const
{
    const dispersedPhase& bubbles = fluid_.bubbles();
    const label nNodes = fluid_.nNodes();

    state.Khs.setSize(nNodes);
    state.Kms.setSize(nNodes);

    forAll(state.Khs, nodei)
    {
        const volScalarField Cpi(bubbles.Cp(nodei));
        const volScalarField nuGi(bubbles.nu(nodei));
        const volScalarField kappaGi(bubbles.kappa(nodei));

        const interfacialTransfer::phaseState nodeThermalState
        (
            bubbles.name(),
            bubbles.alpha(nodei),
            bubbles,
            bubbles.d(nodei),
            bubbles.U(nodei),
            bubbles.rho(nodei),
            nuGi,
            kappaGi,
            Cpi,
            nuGi,
            bubbles.residualAlpha(),
            nNodes
        );

        state.Khs.set
        (
            nodei,
            heat_.model().K(nodeThermalState, state.liquidThermalState)
        );

        if (species_.solubilityValid())
        {
            state.Kms.set
            (
                nodei,
                species_.model().K(nodeThermalState, state.liquidThermalState)
            );
        }
    }
}


Foam::bubbleSources::wallBoilingSources Foam::bubbleSources::boilAtWalls
(
    const stepState& state,
    const volScalarField& liquidLeft
)
{
    const fvMesh& mesh = fluid_.mesh();
    continuousPhase& liquid = fluid_.liquid();
    dispersedPhase& bubbles = fluid_.bubbles();
    const label vapourSpecies = evaporation_.vapourSpecies();

    wallBoilingSources boiling
    (
        mesh,
        wallBoiling()
      ? bubbles.composition().species()[vapourSpecies]
      : word::null
    );

    if (!wallBoiling())
    {
        return boiling;
    }

    const Time& runTime = mesh.time();
    const scalarList& dHc = species_.dHc();

    volScalarField& Nw = boiling.bubbles.N;
    volScalarField& mw = boiling.bubbles.m;
    volScalarField& hw = boiling.bubbles.h;
    volScalarField& Gw = boiling.bubbles.G;
    volScalarField& Qwall = boiling.Q;

    // The heat of the walls the vapour takes, the convection of their
    // dry share
    volScalarField Qvapour
    (
        IOobject("Qvapour", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(dimPower/dimVolume, 0)
    );

    // The temperature of the wall of every cell next to it, the hottest
    // of its faces, above which the vapour takes none of its heat
    volScalarField TwallCell
    (
        IOobject("TwallCell", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(dimTemperature, 0)
    );

    scalar qVapourTotal = 0;

    scalar qWallTotal = 0;
    scalar qEvaporationTotal = 0;
    scalar superheatMax = 0;
    label nBoilingFaces = 0;

    // The share of every wall the liquid wets, by its fraction next to it
    const volScalarField fLiquid
    (
        interfacialTransfer::heatFluxPartitionModel::wettedShare(liquid)
    );

    volScalarField::Boundary& TLBf = liquid.thermo().T().boundaryFieldRef();

    forAll(wallBoilingPatches_, i)
    {
        const label patchi = wallBoilingPatches_[i];
        const labelUList& faceCells = mesh.boundary()[patchi].faceCells();

        wallBoilingFvPatchScalarField& wall =
            refCast<wallBoilingFvPatchScalarField>(TLBf[patchi]);

        wall.correct
        (
            evaporation_.vapourPressure(),
            vapourSpecies,
            dHc[vapourSpecies],
            state.xs,
            state.CpL,
            fLiquid,
            liquidLeft
        );

        forAll(faceCells, facei)
        {
            const label celli = faceCells[facei];

            qWallTotal += wall.qWall()[facei];
            Qwall[celli] += wall.qLiquid()[facei];
            Qvapour[celli] += wall.qVapour()[facei];
            qVapourTotal += wall.qVapourFace()[facei];
            TwallCell[celli] = max(TwallCell[celli], wall.Tw()[facei]);

            if (wall.N()[facei] > 0)
            {
                Nw[celli] += wall.N()[facei];
                Gw[celli] += wall.G()[facei];
                mw[celli] = wall.m()[facei];
                hw[celli] = wall.h()[facei];

                qEvaporationTotal += wall.qEvaporation()[facei];
                superheatMax = max(superheatMax, wall.superheat()[facei]);
                nBoilingFaces++;
            }
        }
    }

    const volScalarField QvapourLeft(bubbles.heatNodes(Qvapour, TwallCell));
    Qwall += QvapourLeft;

    reduce(qWallTotal, sumOp<scalar>());
    reduce(qEvaporationTotal, sumOp<scalar>());
    reduce(qVapourTotal, sumOp<scalar>());
    qVapourTotal -= fvc::domainIntegrate(QvapourLeft).value();
    reduce(superheatMax, maxOp<scalar>());
    reduce(nBoilingFaces, sumOp<label>());

    // The heat the walls give, the part of it that evaporates the liquid on
    // the faces that boil and the count of those faces, the heat the
    // vapour takes where the walls are dry, and the largest superheat of
    // the wall above saturation
    Info<< "Wall boiling: wall heat = " << qWallTotal
        << " W, evaporation heat = " << qEvaporationTotal
        << " W, boiling faces = " << nBoilingFaces
        << ", vapour heat = " << qVapourTotal
        << " W, superheat max = " << superheatMax << " K" << endl;

    return boiling;
}


Foam::PtrList<Foam::volScalarField> Foam::bubbleSources::liquidSpeciesSources
(
    const massTransferRates& evaporation,
    const nucleiPopulation& nuclei,
    const wallBoilingSources& boiling
) const
{
    PtrList<volScalarField> sources;

    if
    (
        !evaporation_.valid()
     && !nucleation_.valid()
     && !wallBoiling()
    )
    {
        return sources;
    }

    const fvMesh& mesh = fluid_.mesh();
    const continuousPhase& liquid = fluid_.liquid();
    const label s = liquid.inertIndex();

    sources.setSize(liquid.composition().species().size());

    forAll(sources, j)
    {
        sources.set
        (
            j,
            volScalarField::New
            (
                IOobject::groupName
                (
                    "sources",
                    liquid.composition().species()[j]
                ),
                mesh,
                dimensionedScalar(dimDensity/dimTime, 0)
            )
        );
    }

    // The solvent that evaporates or condenses
    if (evaporation_.valid())
    {
        sources[s] += evaporation.Gamma;
    }

    // The mass the nuclei take from the liquid, of their species
    if (nucleation_.valid())
    {
        sources[nucleation_.liquidSpecies()] -= nuclei.G;
    }

    // And the bubbles of the walls, of the solvent
    if (wallBoiling())
    {
        sources[s] -= boiling.bubbles.G;
    }

    return sources;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::bubbleSources::bubbleSources(bubbleSystem& fluid)
:
    fluid_(fluid),
    dLiquidTransfer_
    (
        IOobject
        (
            IOobject::groupName("dTransfer", fluid.liquid().name()),
            fluid.mesh().time().timeName(),
            fluid.mesh(),
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        fluid.mesh(),
        dimensionedScalar
        (
            "dTransfer",
            dimLength,
            fluid.subDict(fluid.liquid().name()).getOrDefault<scalar>
            (
                "dTransfer",
                fluid.subDict(fluid.liquid().name()).getOrDefault<scalar>
                (
                    "d",
                    0
                )
            )
        )
    ),
    heat_(fluid),
    species_(fluid),
    evaporation_(fluid, species_.dHc(), heat_.model(), species_.model()),
    nucleation_(fluid, species_, evaporation_),
    wallBoilingPatches_
    (
        wallBoilingFvPatchScalarField::patches(fluid.liquid().thermo().T())
    )
{
    const fvMesh& mesh = fluid.mesh();

    checkDropDiameter();

    // The boiling at the walls needs the thermal phase change, which
    // condenses the bubbles where the liquid is subcooled, and forms the
    // bubbles of the vapour, so no other nucleation
    if (wallBoiling())
    {
        if (!evaporation_.thermal())
        {
            FatalErrorInFunction
                << "The boiling at the walls needs the thermal phase change: "
                << "give evaporation its type thermal." << nl
                << exit(FatalError);
        }

        if (nucleation_.valid() && !nucleation_.boiling())
        {
            FatalErrorInFunction
                << "The boiling at the walls forms bubbles of the vapour, and "
                << "the nucleation forms bubbles of "
                << nucleation_.model().species()
                << ": the two cannot be given together." << nl
                << exit(FatalError);
        }

        // The patches where the liquid boils, whose bubbles enter the cells
        // next to them
        Info<< "Wall boiling: patches =";

        forAll(wallBoilingPatches_, i)
        {
            Info<< " " << mesh.boundary()[wallBoilingPatches_[i]].name();
        }

        Info<< nl << endl;
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::bubbleSources::correct()
{
    continuousPhase& liquid = fluid_.liquid();
    dispersedPhase& bubbles = fluid_.bubbles();
    const fvMesh& mesh = fluid_.mesh();

    if (!bubbles.energy())
    {
        if (liquid.species())
        {
            // Isothermal bubbles exchange no mass: the species of the
            // liquid, and its reactions, alone
            liquid.solveSpecies();
        }

        return;
    }

    // The viscosity and the conductivity of every node at its temperature
    // and composition, where the phase gives every node its own
    bubbles.correctNodeTransport();

    stepState state(liquid, dLiquidTransfer_);

    // The heat and mass transfer coefficients of every node
    coefficients(state);

    bubbles.integratePressureWork();

    // The reactions of the gas of every node, where it reacts: before the
    // exchanges with the liquid, which see the temperature and composition
    // the reactions leave
    bubbles.react();

    // The solvent of the liquid that evaporates into every node, or
    // condenses from it, towards the vapour Raoult's law gives at the
    // interface, at the temperature of the liquid: the mass the liquid
    // receives and the enthalpy with it, the latent heat included, and the
    // derivative of the mass with respect to the pressure
    solventMoleFraction(state);

    const massTransferRates evaporation(evaporation_.correct(state));

    // The solubility of every species at the temperature of the liquid,
    // the one of the interface
    species_.solubilities(state);

    // The nuclei the liquid forms over the step and the bubbles of the
    // heated walls; the walls boil no more of the liquid of a cell than its
    // transported mass above the residual fraction less what the
    // evaporation and the nuclei of the step take, so that the phase
    // changes of a step together leave it some
    const nucleiPopulation nuclei(nucleation_.correct(state));

    volScalarField liquidLeft
    (
        max
        (
            liquid.alphaRho() - liquid.residualAlpha()*liquid.rho()
          + evaporation.Gamma*fluid_.mesh().time().deltaT(),
            dimensionedScalar(dimDensity, 0)
        )
    );

    if (nucleation_.valid())
    {
        liquidLeft =
            max
            (
                liquidLeft - nuclei.G*fluid_.mesh().time().deltaT(),
                dimensionedScalar(dimDensity, 0)
            );
    }

    const wallBoilingSources boiling(boilAtWalls(state, liquidLeft));

    // The species of the liquid with every source of the step, and the
    // exchange of mass with the nodes
    const massTransferRates exchange
    (
        species_.solve
        (
            state,
            liquidSpeciesSources(evaporation, nuclei, boiling)
        )
    );

    const scalarList& dHc = species_.dHc();

    // What the liquid receives over the step, every contribution summed:
    // the mass per unit volume and time, the enthalpy with it and the
    // derivative of the mass with respect to the pressure, of the exchange
    // with the nodes and of the solvent, less what every population of
    // bubbles takes, its enthalpy with that of formation of its species
    // less the liquid's
    volScalarField Gamma("Gamma", exchange.Gamma);
    volScalarField HGamma("HGamma", exchange.HGamma);
    volScalarField dmdtdp("dmdtdp", exchange.dmdtdp);

    Gamma += evaporation.Gamma;
    HGamma += evaporation.HGamma;
    dmdtdp += evaporation.dmdtdp;

    // The liquid gives the nuclei their mass and its enthalpy
    if (nucleation_.valid())
    {
        Gamma -= nuclei.G;
        HGamma -= nuclei.enthalpyRate(dHc[nucleation_.gasSpecies()]);
        dmdtdp -= nuclei.dGdp;
    }

    // And the bubbles of the walls theirs, at saturation
    if (wallBoiling())
    {
        Gamma -= boiling.bubbles.G;
        HGamma -=
            boiling.bubbles.enthalpyRate(dHc[evaporation_.vapourSpecies()]);
        dmdtdp -= boiling.bubbles.dGdp;
    }

    // The heat of the boiling walls the liquid takes, zero without them
    HGamma += boiling.Q;

    // The energy of the liquid and of the nodes, and the share of a heat
    // given every node before the exchange that it keeps through it
    PtrList<volScalarField> heatKeptShares;

    // The effective heat coefficients of the nodes on the masses the
    // exchange of heat acts on, those left by the exchange of mass (a node
    // removed has none): the share a node relaxes by is then
    // 1 - exp(-K dt/(m Cp)) exactly, and the heat the liquid gives is the
    // heat the node receives
    state.Keffs = bubbles.heatExchangeCoefficients(state.Khs);

    const volScalarField Qbubbles(heat_.solve(state, HGamma, heatKeptShares));

    // The populations of the step join the bubbles, at the temperature of
    // the liquid they formed in: the heat exchange of the step is of the
    // bubbles there were
    if (nucleation_.valid())
    {
        bubbles.nucleate
        (
            nuclei.N,
            nuclei.m,
            nuclei.species(),
            nuclei.h,
            liquid.U()
        );
    }

    if (wallBoiling())
    {
        bubbles.nucleate
        (
            boiling.bubbles.N,
            boiling.bubbles.m,
            boiling.bubbles.species(),
            boiling.bubbles.h,
            liquid.U()
        );
    }

    // The nodes of the patches whose moments follow the cells are those of
    // the cells now, every exchange of the step done, and the phase on them
    // what those nodes give
    bubbles.refreshBoundaryNodes();

    // For the pressure equation of the next step
    fluid_.dmdt() = Gamma;
    fluid_.dmdtdp() = dmdtdp;

    // And the share of a heat given every node before the exchanges that
    // its gas kept through them: what the gas side of the thermal
    // evaporation and then the exchange of heat with the liquid did not
    // take to the interface and the liquid. The pressure equation of the
    // next step takes it, a step behind, as the share of the heating by the
    // work of the pressure of that step the node will keep
    PtrList<volScalarField>& workShares = fluid_.pressureWorkShares();

    forAll(workShares, nodei)
    {
        volScalarField& kept = workShares[nodei];

        kept.primitiveFieldRef() = heatKeptShares[nodei].primitiveField();

        if (evaporation.keptShares.size())
        {
            kept.primitiveFieldRef() *=
                evaporation.keptShares[nodei].primitiveField();
        }
    }

    if (species_.solubilityValid())
    {
        // The mass the liquid receives per unit time over the mesh, every
        // exchange of the step summed
        Info<< liquid.name() << ": mass source = "
            << gSum(Gamma.primitiveField()*mesh.V())
            << " kg/s" << endl;
    }

    // The range of the temperature of either phase, and the heat the
    // bubbles receive from the liquid per unit time over the mesh
    Info<< liquid.name() << ": T min = " << gMin(liquid.thermo().T())
        << ", max = " << gMax(liquid.thermo().T()) << " K" << endl;

    Info<< bubbles.name() << ": T min = " << gMin(bubbles.thermo().T())
        << ", max = " << gMax(bubbles.thermo().T()) << " K, heat = "
        << gSum(Qbubbles.primitiveField()*mesh.V().field()) << " W" << endl;
}


// ************************************************************************* //
