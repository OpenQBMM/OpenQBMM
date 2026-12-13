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

#include "bubbleNucleation.H"
#include "speciesTransfer.H"
#include "solventEvaporation.H"
#include "bubbleSystem.H"
#include "basicSpecieMixture.H"
#include "fvcVolumeIntegrate.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::bubbleNucleation::bubbleNucleation
(
    bubbleSystem& fluid,
    const speciesTransfer& species,
    const solventEvaporation& evaporation
)
:
    fluid_(fluid),
    species_(species),
    evaporation_(evaporation),
    nucleation_(nullptr),
    dissolvingSpecies_(-1),
    boiling_(false),
    gasSpecies_(-1),
    liquidSpecies_(-1)
{
    const IOdictionary& phaseProperties = fluid;
    const continuousPhase& liquid = fluid.liquid();

    if
    (
        !phaseProperties.found("nucleation")
     || phaseProperties.subDict("nucleation").get<word>("type") == "none"
    )
    {
        return;
    }

    nucleation_ =
        interfacialTransfer::bubbleNucleationModel::New
        (
            phaseProperties.subDict("nucleation")
        );

    if
    (
        evaporation.valid()
     && nucleation_->species()
     == liquid.composition().species()[liquid.inertIndex()]
    )
    {
        boiling_ = true;
        gasSpecies_ = evaporation.vapourSpecies();
        liquidSpecies_ = liquid.inertIndex();

        // Boiling: the liquid forms bubbles of its vapour where it is
        // superheated
        Info<< "Nucleation: species = " << nucleation_->species()
            << ", mode = superheat" << nl << endl;
    }
    else
    {
        if (!species.solubilityValid())
        {
            FatalIOErrorInFunction(phaseProperties)
                << "The nucleation of " << nucleation_->species()
                << " is given without interfaceComposition, the solubility "
                << "of a gas, or evaporation, the vapour pressure of the "
                << "solvent." << nl << exit(FatalIOError);
        }

        dissolvingSpecies_ =
            species.solubility().species().find(nucleation_->species());

        if (dissolvingSpecies_ == -1)
        {
            FatalIOErrorInFunction(phaseProperties)
                << "The species " << nucleation_->species() << " of the "
                << "nuclei is not one of those that dissolve, "
                << species.solubility().species() << ", nor the solvent of "
                << "the liquid." << nl << exit(FatalIOError);
        }

        gasSpecies_ = species.gasSpecies()[dissolvingSpecies_];
        liquidSpecies_ = species.liquidSpecies()[dissolvingSpecies_];

        // The liquid forms bubbles of a gas that dissolves in it where it is
        // supersaturated in that gas
        Info<< "Nucleation: species = " << nucleation_->species()
            << ", mode = supersaturation" << nl << endl;
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::nucleiPopulation Foam::bubbleNucleation::correct
(
    const stepState& state
)
{
    const fvMesh& mesh = fluid_.mesh();

    nucleiPopulation nuclei
    (
        "nucleation",
        mesh,
        valid() ? nucleation_->species() : word::null
    );

    if (!valid())
    {
        return nuclei;
    }

    const Time& runTime = mesh.time();
    const continuousPhase& liquid = fluid_.liquid();
    const dispersedPhase& bubbles = fluid_.bubbles();
    const interfacialTransfer::bubbleNucleationModel& nucleation =
        nucleation_();
    const scalarList& dHc = species_.dHc();

    volScalarField& Nn = nuclei.N;
    volScalarField& mn = nuclei.m;
    volScalarField& hn = nuclei.h;
    volScalarField& Gn = nuclei.G;
    volScalarField& dGndp = nuclei.dGdp;
    const volScalarField& xs = state.xs;
    const volScalarField& CpL = state.CpL;

    const volScalarField& TL = liquid.thermo().T();
    const volScalarField& pL = liquid.thermo().p();
    const basicSpecieMixture& compositionL = liquid.composition();
    const label jG = gasSpecies_;
    const label jL = liquidSpecies_;

    const volScalarField& YLn = compositionL.Y(jL);

    const scalar deltaT = runTime.deltaTValue();
    const scalar dMin = bubbles.minD().value();
    const scalar dMax = bubbles.maxD().value();
    const scalar alphaMin = liquid.residualAlpha().value();

    // The molar mass of the species in the liquid, for the number of its
    // molecules there
    const scalar Wn = compositionL.W(jL);

    label nClamped = 0;

    forAll(Nn, celli)
    {
        // The volume of the liquid's transported mass, which its species
        // and energy are solved on, not the fraction the gas leaves it,
        // the two differing by the deficit of the cell
        const scalar alphaL = liquid.alphaRho()[celli]/liquid.rho()[celli];

        if (alphaL <= alphaMin)
        {
            continue;
        }

        const scalar cL =
            liquid.rho()[celli]*max(YLn[celli], scalar(0));

        scalar S = 0;
        scalar Tn = TL[celli];
        scalar GMax = GREAT;

        // The supersaturation at the pressure raised by 1e-6 of it, for
        // the response of the rate to the pressure by a finite difference
        const scalar dp = 1e-6*pL[celli];
        scalar Sdp = 0;

        if (boiling_)
        {
            const interfacialTransfer::vapourPressureModel& vapourPressure =
                evaporation_.vapourPressure();

            // The pressure the vapour of the liquid would have over the
            // one it is at; the nuclei at the temperature of the liquid,
            // and no more of them than the heat above saturation pays for
            S = xs[celli]*vapourPressure.pSat(TL[celli])/pL[celli];
            Sdp = S*pL[celli]/(pL[celli] + dp);

            if (S <= 1)
            {
                continue;
            }

            const scalar Tsat =
                vapourPressure.TSat(pL[celli]/max(xs[celli], SMALL));

            const scalar L =
                dHc[jG]
              + bubbles.composition().Hs(jG, pL[celli], TL[celli])
              - compositionL.Hs(jL, pL[celli], TL[celli]);

            GMax =
                alphaL*liquid.rho()[celli]*CpL[celli]
               *max(TL[celli] - Tsat, scalar(0))/(L*deltaT);
        }
        else
        {
            // The concentration of the liquid in equilibrium with the gas
            // of the nuclei: where the bubbles feel their Laplace pressure
            // and the nuclei have a fixed diameter, that of the denser gas
            // inside them, the liquid supersaturated with respect to a
            // bubble of that size, else the nuclei would dissolve as they
            // form; the critical diameter is the one at which a nucleus is
            // in equilibrium with the liquid, p + 4 sigma/d = S p with S
            // its supersaturation over a flat interface, which S stays
            scalar pn = pL[celli];

            if (bubbles.laplacePressure() && !nucleation.critical())
            {
                bool clampedFixed = false;

                pn =
                    bubbles.pressureInside
                    (
                        pL[celli],
                        nucleation.diameter
                        (
                            1, pL[celli], dMin, dMax, clampedFixed
                        )
                    );
            }

            const scalar rhoG =
                bubbles.composition().rho(jG, pn, TL[celli]);

            const scalar cStar =
                state.solubilities[dissolvingSpecies_][celli]*rhoG;

            if (cStar <= 0 || cL <= cStar)
            {
                continue;
            }

            S = cL/cStar;
            Sdp = S*pn/(pn + dp);
            GMax = alphaL*(cL - cStar)/deltaT;
        }

        const scalar J = alphaL*nucleation.J(S, pL[celli], TL[celli], cL, Wn);

        if (J <= 0)
        {
            continue;
        }

        bool clamped = false;

        const scalar d =
            nucleation.diameter(S, pL[celli], dMin, dMax, clamped);

        if (clamped)
        {
            nClamped++;
        }

        // The mass of a nucleus, of the gas at the pressure inside it
        const scalar rhoG =
            bubbles.composition().rho
            (
                jG, bubbles.pressureInside(pL[celli], d), Tn
            );

        const scalar m = rhoG*constant::mathematical::pi/6.0*pow3(d);

        const scalar G = min(J*m, GMax);

        Gn[celli] = G;
        mn[celli] = m;
        Nn[celli] = G/m;
        hn[celli] = bubbles.composition().Hs(jG, pL[celli], Tn);

        // The derivative of the rate with respect to the pressure, which
        // lowers the supersaturation: the rate falls, and the mass the
        // liquid keeps grows, as the pressure rises
        if (G == J*m)
        {
            const scalar Jdp =
                alphaL
               *nucleation.J(Sdp, pL[celli] + dp, TL[celli], cL, Wn);

            dGndp[celli] = (Jdp - J)*m/dp;
        }
    }

    if (returnReduce(nClamped, sumOp<label>()))
    {
        // The cells whose critical diameter of the nuclei falls outside
        // [dMin, dMax] and is limited to it
        Info<< "Nucleation: limited diameter cells = "
            << returnReduce(nClamped, sumOp<label>()) << ", dMin = " << dMin
            << " m, dMax = " << dMax << " m" << endl;
    }

    // The nuclei formed per unit time over the mesh and their mass, of the
    // species of the nuclei
    Info<< "Nucleation: number rate = " << fvc::domainIntegrate(Nn).value()
        << " 1/s, mass rate = " << fvc::domainIntegrate(Gn).value()
        << " kg/s, species = " << nucleation.species() << endl;

    return nuclei;
}


// ************************************************************************* //
