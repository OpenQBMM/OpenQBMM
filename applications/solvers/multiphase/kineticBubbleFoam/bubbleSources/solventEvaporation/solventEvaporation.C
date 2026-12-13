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

#include "solventEvaporation.H"
#include "bubbleSystem.H"
#include "pairInfo.H"
#include "basicSpecieMixture.H"
#include "fvcVolumeIntegrate.H"
#include "thermodynamicConstants.H"

// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::solventEvaporation::checkBlend
(
    const dictionary& phaseProperties
) const
{
    const fvMesh& mesh = fluid_.mesh();
    const continuousPhase& liquid = fluid_.liquid();
    const dispersedPhase& bubbles = fluid_.bubbles();

    // The two phases at a gas fraction of one; only the names and the
    // fractions enter a blend
    const volScalarField alphaGas
    (
        volScalarField::New("alphaGas", mesh, dimensionedScalar(dimless, 1))
    );
    const volScalarField alphaLiquid
    (
        volScalarField::New("alphaLiquid", mesh, dimensionedScalar(dimless, 0))
    );
    const volScalarField nuG(bubbles.thermo().nu());
    const volScalarField nuL(liquid.nu());

    const interfacialTransfer::phaseState gasState
    (
        bubbles.name(),
        alphaGas,
        alphaGas,
        bubbles.d(),
        bubbles.U(),
        bubbles.rho(),
        nuG,
        bubbles.residualAlpha(),
        fluid_.nNodes()
    );

    const interfacialTransfer::phaseState liquidState
    (
        liquid.name(),
        alphaLiquid,
        alphaLiquid,
        bubbles.d(),
        liquid.U(),
        liquid.rho(),
        nuL,
        liquid.residualAlpha(),
        1
    );

    const volScalarField weight
    (
        massTransfer_.share1In2(gasState, liquidState)
    );

    const scalar wDry = gMax(mag(weight.primitiveField()));

    if (wDry != 0)
    {
        // The blending of the mass transfer, or the default one
        const dictionary& blendingDicts = phaseProperties.subDict("blending");
        const dictionary& blendingDict =
            blendingDicts.found("massTransfer")
          ? blendingDicts.subDict("massTransfer")
          : blendingDicts.subDict("default");

        FatalIOErrorInFunction(blendingDict)
            << "The diffusion form of the evaporation takes the weight of ("
            << bubbles.name() << " in " << liquid.name() << ") in the "
            << "blending " << blendingDict.dictName() << ", of type "
            << blendingDict.get<word>("type") << ", which is " << wDry
            << " at a gas fraction of one, where it has to be zero." << nl
            << "    Give the blending of the mass transfer a method whose "
            << "weight of the bubbles vanishes without liquid, as linear."
            << nl << exit(FatalIOError);
    }
}


Foam::PtrList<Foam::volScalarField>
Foam::solventEvaporation::blendWeights(const stepState& state) const
{
    const dispersedPhase& bubbles = fluid_.bubbles();
    const label nNodes = fluid_.nNodes();

    PtrList<volScalarField> weights(nNodes);

    forAll(weights, nodei)
    {
        const volScalarField nuGi(bubbles.nu(nodei));

        const interfacialTransfer::phaseState nodeState
        (
            bubbles.name(),
            bubbles.alpha(nodei),
            bubbles,
            bubbles.d(nodei),
            bubbles.U(nodei),
            bubbles.rho(nodei),
            nuGi,
            bubbles.residualAlpha(),
            nNodes
        );

        weights.set
        (
            nodei,
            massTransfer_.share1In2(nodeState, state.liquidThermalState)
        );
    }

    return weights;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::solventEvaporation::solventEvaporation
(
    bubbleSystem& fluid,
    const scalarList& dHc,
    const interfacialTransfer::blendedHeatTransfer& heatTransfer,
    const interfacialTransfer::blendedMassTransfer& massTransfer
)
:
    fluid_(fluid),
    dHc_(dHc),
    massTransfer_(massTransfer),
    vapourPressure_(nullptr),
    vapourSpecies_(-1),
    Sh_(6.58),
    Sc_(1),
    thermal_(false),
    liquidSide_(nullptr),
    gasSide_(nullptr)
{
    const IOdictionary& phaseProperties = fluid;
    const continuousPhase& liquid = fluid.liquid();
    const dispersedPhase& bubbles = fluid.bubbles();

    if (!phaseProperties.found("evaporation"))
    {
        return;
    }

    const dictionary& evaporationDict = phaseProperties.subDict("evaporation");

    if (!bubbles.species() || !liquid.species())
    {
        FatalIOErrorInFunction(evaporationDict)
            << "evaporation is given and the bubbles or the liquid carry no "
            << "species." << nl
            << "    Give the gas the vapour among its species, the liquid a "
            << "rhoReactionThermo with its solvent as inertSpecie." << nl
            << exit(FatalIOError);
    }

    const word& solvent =
        liquid.composition().species()[liquid.inertIndex()];

    vapourSpecies_ = bubbles.composition().species().find(solvent);

    if (vapourSpecies_ == -1)
    {
        FatalIOErrorInFunction(evaporationDict)
            << "The gas has no species " << solvent << ", the solvent of the "
            << "liquid its vapour is: its species are "
            << bubbles.composition().species() << "." << nl
            << exit(FatalIOError);
    }

    vapourPressure_ =
        interfacialTransfer::vapourPressureModel::New
        (
            evaporationDict.subDict("vapourPressure")
        );

    Sh_ = evaporationDict.getOrDefault<scalar>("Sh", 6.58);
    // The Schmidt number of the vapour in the gas: that of the evaporation,
    // or the one of the species in the dictionary of the gas
    Sc_ =
        evaporationDict.found("Sc")
      ? evaporationDict.get<scalar>("Sc")
      : bubbles.Sc(solvent);

    const word evaporationType
    (
        evaporationDict.getOrDefault<word>("type", "diffusion")
    );

    if (evaporationType == "thermal")
    {
        thermal_ = true;

        if (!bubbles.energy())
        {
            FatalIOErrorInFunction(evaporationDict)
                << "The thermal phase change needs the energy of the "
                << "bubbles: give the quadrature its enthalpy (nScalars)."
                << nl << exit(FatalIOError);
        }

        // The thermal form takes the rate of the start of the step over the
        // step, which the vapour of a node of the vapour and another gas does
        // not bound: the gas is the vapour alone, every node pure vapour
        if (bubbles.composition().species().size() != 1)
        {
            FatalIOErrorInFunction(evaporationDict)
                << "The thermal phase change (type thermal) takes bubbles of "
                << "the vapour of the solvent alone, and the gas of phase "
                << bubbles.name() << " has the species "
                << bubbles.composition().species() << "." << nl
                << "    Give the gas the species (" << solvent << ") alone, "
                << "or the evaporation the type diffusion." << nl
                << exit(FatalIOError);
        }

        if (heatTransfer.phase1Dispersed())
        {
            FatalIOErrorInFunction(evaporationDict)
                << "The thermal phase change takes the heat of both sides "
                << "from its liquidSide and gasSide models: give no ("
                << bubbles.name() << " in " << liquid.name()
                << ") model in the heatTransfer list." << nl
                << exit(FatalIOError);
        }

        const interfacialTransfer::pairInfo bubblesInLiquid
        (
            phaseProperties,
            bubbles.name(),
            "in",
            liquid.name()
        );

        dictionary liquidSideDict(evaporationDict.subDict("liquidSide"));
        liquidSideDict.set("side", "continuous");

        dictionary gasSideDict(evaporationDict.subDict("gasSide"));
        gasSideDict.set("side", "dispersed");

        liquidSide_ =
            interfacialTransfer::heatTransferModel::New
            (
                liquidSideDict,
                bubblesInLiquid
            );

        gasSide_ =
            interfacialTransfer::heatTransferModel::New
            (
                gasSideDict,
                bubblesInLiquid
            );
    }
    else if (evaporationType != "diffusion")
    {
        FatalIOErrorInFunction(evaporationDict)
            << "Unknown evaporation type " << evaporationType
            << ": diffusion or thermal." << nl << exit(FatalIOError);
    }

    // The diffusion form takes its rate on the area of the bubbles
    // surrounded by liquid, of which a cell without liquid has none
    if (!thermal_)
    {
        checkBlend(phaseProperties);
    }

    // The solvent that evaporates into the bubbles and condenses from them;
    // the type of the phase change, at the interface temperature of their
    // energy balance (thermal) or through the gas inside them (diffusion);
    // the latent heat, at 298.15 K from the thermos
    Info<< "Evaporation: solvent = " << solvent << ", type = "
        << (thermal_ ? "thermal" : "diffusion")
        << ", latent heat = " << dHc_[vapourSpecies_] << " J/kg" << nl
        << endl;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::massTransferRates Foam::solventEvaporation::correct
(
    const stepState& state
)
{
    const fvMesh& mesh = fluid_.mesh();

    massTransferRates evaporation("evaporation", mesh);

    if (!valid())
    {
        return evaporation;
    }

    const Time& runTime = mesh.time();
    const continuousPhase& liquid = fluid_.liquid();
    dispersedPhase& bubbles = fluid_.bubbles();
    const label nNodes = fluid_.nNodes();

    const volScalarField& TL = liquid.thermo().T();
    const basicSpecieMixture& compositionL = liquid.composition();
    const label s = liquid.inertIndex();
    const scalar Wv = bubbles.composition().W(vapourSpecies_);
    const volScalarField& xs = state.xs;
    const volScalarField& CpL = state.CpL;

    if (thermal_)
    {
        // The heat transfer coefficients of the two sides of the
        // interface of every node, per unit volume
        PtrList<volScalarField> KLs(nNodes);
        PtrList<volScalarField> KGs(nNodes);

        forAll(KLs, nodei)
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

            const interfacialTransfer::orderedPair pair
            (
                nodeThermalState,
                state.liquidThermalState
            );

            KLs.set(nodei, liquidSide_->K(pair));
            KGs.set(nodei, gasSide_->K(pair));
        }

        // The heat capacity of the liquid per unit volume of the mixture,
        // and its mass above the residual fraction, on its transported
        // mass, which its energy and species are solved on, not on the
        // fraction the gas leaves it, the two differing by the deficit
        const volScalarField CL(liquid.alphaRho()*CpL);
        const volScalarField ML
        (
            max
            (
                liquid.alphaRho() - liquid.residualAlpha()*liquid.rho(),
                dimensionedScalar(dimDensity, 0)
            )
        );

        volScalarField Tinterface
        (
            IOobject("Tinterface", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(dimTemperature, 0)
        );

        const interfacialTransfer::vapourPressureModel& vp = vapourPressure_();

        evaporation.Gamma =
            bubbles.evaporateThermal
            (
                vapourSpecies_,
                [&vp](const scalar T) { return vp.pSat(T); },
                [&vp](const scalar p) { return vp.TSat(p); },
                xs,
                TL,
                CL,
                ML,
                KLs,
                KGs,
                Sh_,
                Sc_,
                compositionL,
                s,
                dHc_[vapourSpecies_],
                evaporation.HGamma,
                evaporation.dmdtdp,
                Tinterface,
                evaporation.keptShares
            );

        scalar TiMin = GREAT;
        scalar TiMax = -GREAT;

        forAll(Tinterface, celli)
        {
            if (Tinterface[celli] > 0)
            {
                TiMin = min(TiMin, Tinterface[celli]);
                TiMax = max(TiMax, Tinterface[celli]);
            }
        }

        reduce(TiMin, minOp<scalar>());
        reduce(TiMax, maxOp<scalar>());

        // The mass of the solvent the bubbles receive per unit time over the
        // mesh, negative for a net condensation, and the range of the
        // interface temperature over the cells that have one
        Info<< "Evaporation: mass rate = "
            << -fvc::domainIntegrate(evaporation.Gamma).value()
            << " kg/s, solvent = " << compositionL.species()[s];

        if (TiMin <= TiMax)
        {
            Info<< ", Tinterface min = " << TiMin << ", max = " << TiMax
                << " K";
        }

        Info<< endl;
    }
    else
    {
        volScalarField cvStar
        (
            IOobject("cvStar", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(dimDensity, 0)
        );

        forAll(cvStar, celli)
        {
            cvStar[celli] =
                xs[celli]*vapourPressure_->pSat(TL[celli])*Wv
               /(constant::thermodynamic::RR*TL[celli]);
        }

        // The rate of every node on the area of the bubbles surrounded by
        // liquid, the weight of the (gas in liquid) models in the blend of
        // the mass transfer
        evaporation.Gamma =
            bubbles.evaporate
            (
                vapourSpecies_,
                cvStar,
                TL,
                blendWeights(state),
                Sh_,
                Sc_,
                dHc_[vapourSpecies_],
                evaporation.HGamma
            );

        // The mass of the solvent the bubbles receive per unit time over the
        // mesh, negative for a net condensation
        Info<< "Evaporation: mass rate = "
            << -fvc::domainIntegrate(evaporation.Gamma).value()
            << " kg/s, solvent = " << compositionL.species()[s] << endl;
    }

    return evaporation;
}


// ************************************************************************* //
