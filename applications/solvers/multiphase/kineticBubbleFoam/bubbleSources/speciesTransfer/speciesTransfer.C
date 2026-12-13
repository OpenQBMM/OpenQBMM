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

#include "speciesTransfer.H"
#include "bubbleSystem.H"
#include "basicSpecieMixture.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::speciesTransfer::speciesTransfer(bubbleSystem& fluid)
:
    fluid_(fluid),
    massTransfer_(fluid, "massTransfer", fluid.phaseNames()),
    solubility_(nullptr),
    gasSpecies_(),
    liquidSpecies_(),
    enhancements_(),
    enhancementReactants_(),
    removedTo_(),
    dHc_()
{
    const IOdictionary& phaseProperties = fluid;
    const continuousPhase& liquid = fluid.liquid();
    const dispersedPhase& bubbles = fluid.bubbles();

    if (phaseProperties.found("interfaceComposition"))
    {
        if (!bubbles.species() || !liquid.species())
        {
            FatalIOErrorInFunction(phaseProperties)
                << "interfaceComposition is given and the bubbles or the "
                << "liquid carry no species." << nl
                << "    Give the bubbles nScalars in their quadrature and a "
                << "rhoReactionThermo, the liquid a rhoReactionThermo." << nl
                << exit(FatalIOError);
        }

        solubility_ =
            interfacialTransfer::interfaceCompositionModel::New
            (
                phaseProperties.subDict("interfaceComposition")
            );

        const wordList& names = solubility_->species();

        gasSpecies_.setSize(names.size());
        liquidSpecies_.setSize(names.size());

        forAll(names, t)
        {
            gasSpecies_[t] = bubbles.composition().species().find(names[t]);
            liquidSpecies_[t] = liquid.composition().species().find(names[t]);

            if (gasSpecies_[t] == -1 || liquidSpecies_[t] == -1)
            {
                FatalIOErrorInFunction(phaseProperties)
                    << "The species " << names[t] << " that dissolves has to "
                    << "be a species of the gas, "
                    << bubbles.composition().species()
                    << ", and of the liquid, "
                    << liquid.composition().species()
                    << "." << nl << exit(FatalIOError);
            }
        }

        if (!massTransfer_.active())
        {
            WarningInFunction
                << "The case gives the solubility of species in the liquid "
                << "and no model of mass transfer: nothing dissolves." << nl
                << endl;
        }

        // The species of the gas that dissolve in the liquid
        Info<< "Species transfer: species = " << names << nl << endl;
    }

    if (solubility_.valid() && phaseProperties.found("enhancement"))
    {
        const dictionary& enhancementDict =
            phaseProperties.subDict("enhancement");
        const wordList& names = solubility_->species();

        enhancements_.setSize(names.size());
        enhancementReactants_.setSize(names.size(), -1);

        forAll(names, t)
        {
            if (!enhancementDict.found(names[t]))
            {
                continue;
            }

            enhancements_.set
            (
                t,
                interfacialTransfer::enhancementModel::New
                (
                    enhancementDict.subDict(names[t])
                )
            );

            enhancementReactants_[t] =
                liquid.composition().species().find
                (
                    enhancements_[t].reactant()
                );

            if (enhancementReactants_[t] == -1)
            {
                FatalIOErrorInFunction(enhancementDict)
                    << "The reactant " << enhancements_[t].reactant()
                    << " of the enhancement of " << names[t] << " is not a "
                    << "species of the liquid, "
                    << liquid.composition().species() << "."
                    << nl << exit(FatalIOError);
            }
        }
    }

    if (bubbles.species() && liquid.species())
    {
        removedTo_.setSize(bubbles.composition().species().size());

        forAll(removedTo_, j)
        {
            removedTo_[j] =
                liquid.composition().species().find
                (
                    bubbles.composition().species()[j]
                );

            if (removedTo_[j] == -1)
            {
                removedTo_[j] = liquid.inertIndex();
            }
        }
    }

    dHc_.setSize(removedTo_.size(), Zero);

    forAll(dHc_, j)
    {
        dHc_[j] =
            bubbles.composition().Hc(j)
          - liquid.composition().Hc(removedTo_[j]);
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::speciesTransfer::solubilities(stepState& state) const
{
    state.solubilities.setSize(gasSpecies_.size());

    if (!solubility_.valid())
    {
        return;
    }

    const fvMesh& mesh = fluid_.mesh();
    const volScalarField& TL = fluid_.liquid().thermo().T();

    forAll(state.solubilities, t)
    {
        state.solubilities.set
        (
            t,
            volScalarField::New
            (
                "k",
                mesh,
                dimensionedScalar(dimless, 0)
            )
        );

        forAll(TL, celli)
        {
            state.solubilities[t][celli] = solubility_->k(t, TL[celli]);
        }
    }
}


Foam::massTransferRates Foam::speciesTransfer::solve
(
    stepState& state,
    const PtrList<volScalarField>& sources
)
{
    const fvMesh& mesh = fluid_.mesh();
    continuousPhase& liquid = fluid_.liquid();
    dispersedPhase& bubbles = fluid_.bubbles();
    const label nNodes = fluid_.nNodes();

    // What the exchange with the nodes gives the liquid, zero where nothing
    // dissolves
    massTransferRates exchange("speciesTransfer", mesh);

    const PtrList<volScalarField>& Kms = state.Kms;
    const volScalarField& DL = state.DL;

    if (solubility_.valid())
    {
        const volScalarField& TL = liquid.thermo().T();

        // The factor of every species on the coefficient of the liquid
        // side of every node, where the species reacts in the film or a
        // model of mass transfer gives the side of the gas. The
        // enhancement is taken by every model of the blend on its own
        // k_L, at the velocity of the reaction in the film,
        // (k_2 c_B D)^(1/2): the rate constant at the temperature of the
        // liquid, the concentration of the reactant in it and the
        // diffusivity of the species there. The side of the gas is in
        // series with that of the liquid, for the solubility of the
        // species, on the diffusivity of the species in the gas, nu/Sc.
        const bool gasSide =
            massTransfer_.anyModel
            (
                [](const interfacialTransfer::massTransferModel& model)
                {
                    return model.gasSide();
                }
            );

        const volScalarField one
        (
            volScalarField::New("E", mesh, dimensionedScalar(dimless, 1))
        );

        List<PtrList<volScalarField>> Es(gasSpecies_.size());

        forAll(gasSpecies_, t)
        {
            const bool enhanced =
                t < enhancements_.size() && enhancements_.set(t);

            if (!enhanced && !gasSide)
            {
                continue;
            }

            volScalarField vReaction
            (
                volScalarField::New
                (
                    "vReaction",
                    mesh,
                    dimensionedScalar(dimVelocity, 0)
                )
            );

            if (enhanced)
            {
                const volScalarField& YB =
                    liquid.composition().Y(enhancementReactants_[t]);

                const scalar WB =
                    liquid.composition().W(enhancementReactants_[t]);

                forAll(vReaction, celli)
                {
                    const scalar cB =
                        liquid.rho()[celli]*max(YB[celli], scalar(0))/WB;

                    vReaction[celli] =
                        Foam::sqrt
                        (
                            max
                            (
                                enhancements_[t].k2(TL[celli])
                               *cB*DL[celli],
                                scalar(0)
                            )
                        );
                }
            }

            const scalar ScG =
                gasSide
              ? bubbles.Sc(bubbles.composition().species()[gasSpecies_[t]])
              : 1.0;

            Es[t].setSize(nNodes);

            forAll(Kms, nodei)
            {
                const volScalarField Cpi(bubbles.Cp(nodei));
                const volScalarField nuGi(bubbles.nu(nodei));
                const volScalarField kappaGi(bubbles.kappa(nodei));
                const volScalarField DG(nuGi/ScG);

                const interfacialTransfer::phaseState nodeSpeciesState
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
                    DG,
                    bubbles.residualAlpha(),
                    nNodes
                );

                const volScalarField Ks
                (
                    enhanced
                  ? massTransfer_.K
                    (
                        nodeSpeciesState,
                        state.liquidThermalState,
                        state.solubilities[t],
                        enhancements_[t],
                        vReaction
                    )
                  : massTransfer_.K
                    (
                        nodeSpeciesState,
                        state.liquidThermalState,
                        state.solubilities[t],
                        one
                    )
                );

                Es[t].set
                (
                    nodei,
                    volScalarField::New
                    (
                        "E",
                        mesh,
                        dimensionedScalar(dimless, 1)
                    )
                );

                const volScalarField& KLi = Kms[nodei];
                volScalarField& F = Es[t][nodei];

                forAll(F, celli)
                {
                    if (KLi[celli] > 0)
                    {
                        F[celli] = Ks[celli]/KLi[celli];
                    }
                }
            }
        }

        PtrList<volScalarField> S;
        PtrList<volScalarField> K;

        bubbles.massTransferShares
        (
            Kms,
            Es,
            state.solubilities,
            gasSpecies_,
            liquid.rho(),
            S,
            K
        );

        // Onto the species of the liquid
        const label nL = liquid.composition().species().size();

        PtrList<volScalarField> SL(nL);
        PtrList<volScalarField> KL(nL);

        forAll(SL, j)
        {
            SL.set(j, 0*S[0]);
            KL.set(j, 0*K[0]);
        }

        forAll(liquidSpecies_, t)
        {
            SL[liquidSpecies_[t]] += S[t];
            KL[liquidSpecies_[t]] += K[t];
        }

        // And what the rest of the step adds
        forAll(sources, j)
        {
            SL[j] += sources[j];
        }

        liquid.solveSpecies(SL, KL);

        PtrList<volScalarField> YL(liquidSpecies_.size());

        forAll(YL, t)
        {
            YL.set
            (
                t,
                new volScalarField(liquid.composition().Y(liquidSpecies_[t]))
            );
        }

        PtrList<volScalarField> removed;

        exchange.Gamma =
            bubbles.exchangeMass
            (
                YL,
                liquid.rho(),
                dHc_,
                exchange.HGamma,
                removed
            );

        // The nodes that are gone, to the liquid
        PtrList<volScalarField> removedL(nL);

        forAll(removedL, j)
        {
            removedL.set(j, 0*exchange.Gamma);
        }

        forAll(removed, j)
        {
            removedL[removedTo_[j]] += removed[j];
        }

        liquid.addSpeciesMass(removedL);
    }
    else if (!sources.empty())
    {
        // The sources of the step alone: the solvent that evaporates and
        // its nuclei, the bubbles of the walls
        PtrList<volScalarField> KL(sources.size());

        forAll(KL, j)
        {
            KL.set
            (
                j,
                volScalarField::New
                (
                    "K",
                    mesh,
                    dimensionedScalar(sources[j].dimensions(), 0)
                )
            );
        }

        liquid.solveSpecies(sources, KL);
    }
    else if (liquid.species())
    {
        liquid.solveSpecies();
    }

    return exchange;
}


// ************************************************************************* //
