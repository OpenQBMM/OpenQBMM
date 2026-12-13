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
    Test-InterfacialTransfer

Description
    Checks the interfacial transfer models against their formulas, worked
    out here cell by cell in scalars: the drag of Schiller and Naumann in
    both of its regimes and at the floor of a node that carries nothing,
    the drag of the water around a node of the air when the air is
    continuous, the segregated drag of the two continuous, the virtual
    mass, Panicker's dispersion as a fluid-mediated stress, about its
    threshold on the air, linear blending and no blending, a
    list of pairs whose unordered pair is written the other way round,
    the drag of Tomiyama in its three regimes and the correlated one, the
    drag of Ishii and Zuber in its viscous, distorted and cap regimes, its
    viscous drag that of Stokes on the viscosity of the mixture and the
    terminal slip of its distorted swarm their drift velocity,
    the lift of Tomiyama in the three ranges of its coefficient with a
    constant aspect ratio, the aspect ratio rounding towards the wall, the
    lift of Saffman with the correction of Mei
    on both sides of Re = 40 and its absence without slip, the wall
    lubrication of Antal where it acts
    and where it does not, next to the wall on the left of the case, and
    the bubble pressure of Fox and Batchelor on the velocity of a single
    bubble and none, below and above close packing, and the heat transfer: the
    conduction inside a bubble in series with the convection of Ranz and
    Marshall around it, the convection in the air
    around a drop of the water, blended, and the convection alone, which a
    bubble that conducts all but perfectly gives in series with it; the
    mass transfer, the penetration of Higbie around a bubble and the
    diffusion inside a drop of the water, blended, and the convection after
    Frossling; the two sides in series, the gas inside a circulating bubble
    and around a drop, 1/K = 1/(E K_L) + k/K_G, from a gas that hardly
    dissolves to one that dissolves without bound, and E K_L where a model
    gives the liquid side alone; the heat and the mass across the interface
    of the two segregated, on the area of the gradient of the volume
    fraction; the
    solubilities of Henry's law after van 't Hoff; and the enhancement of
    the absorption by a reaction in the film, in the film theory and the
    surface renewal, on the rate constant of carbon dioxide with hydroxide
    ions of Pohorecki and Moniuk, every model of a blend enhanced on its
    own coefficient; and the closures of the boiling at a wall, the sites
    of Lemmert and Chawla, the departure diameter of Tolubinski and
    Kostanchuk, the frequency of Cole and the partition of the heat flux of
    the wall after Kurul and Podowski with the wall temperature its
    bisection finds.

    The air has three nodes and the water one, as a population of bubbles
    in a liquid. Every cell of the first evaluation is a case of its own,
    with volume fractions for which the segregated drag has no weight; the
    second has the same state in every cell, so that the gradient the
    segregated drag is built on is zero and the drag is known in closed
    form, where it is blended with the others.

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "blendedInterfacialModels.H"
#include "aspectRatioModel.H"
#include "interfaceCompositionModel.H"
#include "enhancementModel.H"
#include "fvcCurl.H"
#include "nucleationSiteDensityModel.H"
#include "departureDiameterModel.H"
#include "departureFrequencyModel.H"
#include "heatFluxPartitionModel.H"
#include "mathematicalConstants.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

// The properties of the two phases
const scalar rhoAir = 1.4;
const scalar nuAir = 1.5e-5;
const scalar rhoWater = 1000;
const scalar nuWater = 1e-6;
const scalar residualAir = 1e-3;
const scalar residualWater = 1e-4;
const scalar dWater = 1e-4;
const label nAirNodes = 3;
const scalar kappaAir = 0.026;
const scalar CpAir = 1007;
const scalar kappaWater = 0.6;
const scalar CpWater = 4180;
const scalar DAir = 1.6e-5;
const scalar DWater = 1.9e-9;


//- Drag coefficient times the Reynolds number of Schiller and Naumann, the
//  larger of its two branches
scalar CdRe(const scalar Re)
{
    return max(24*(1 + 0.15*Foam::pow(Re, 0.687)), 0.44*max(Re, 1e-3));
}


//- Eotvos number of a bubble of diameter d in the water
const scalar sigma = 0.07;
const scalar magG = 9.81;

scalar Eo(const scalar d)
{
    return mag(rhoAir - rhoWater)*magG*sqr(d)/sigma;
}


//- The drags of Tomiyama, plain and correlated with A
scalar TomiyamaCdRe(const scalar Re, const scalar Eo)
{
    return
        max
        (
            max(24*(1 + 0.15*Foam::pow(Re, 0.687)), 0.44*Re),
            8*Eo*Re/(3*Eo + 12)
        );
}

scalar TomiyamaCorrelatedCdRe
(
    const scalar Re,
    const scalar Eo,
    const scalar A
)
{
    return
        max(A*min(1 + 0.15*Foam::pow(Re, 0.687), 3.0), 8*Eo*Re/(3*Eo + 12));
}


//- The viscosity of the mixture of Ishii and Zuber, of the volume fraction
//  alpha of the bubbles
scalar IshiiZuberMuMix(const scalar alpha, const scalar mud, const scalar muc)
{
    const scalar muStar = (mud + 0.4*muc)/(mud + muc);

    return muc*Foam::pow(max(1 - alpha, 1e-3), -2.5*muStar);
}


//- The drag of Ishii and Zuber of a swarm of bubbles, of the volume fraction
//  alpha of the phase: the drag coefficient of the paper on the relative
//  velocity, that of a single bubble on the Reynolds number of the mixture
//  in the viscous regime and E^2 times that of a single distorted bubble in
//  the distorted one, times the Reynolds number on the viscosity of the
//  water; regime says which of the viscous (0), distorted (1) and cap (2)
//  regimes gives it
scalar IshiiZuberCdRe
(
    const scalar Re,
    const scalar Eo,
    const scalar alpha,
    const scalar mud,
    const scalar muc,
    label& regime
)
{
    const scalar muMix = IshiiZuberMuMix(alpha, mud, muc);
    const scalar ReM = Re*muc/muMix;

    const scalar viscous =
        ReM <= 1000 ? 24/ReM*(1 + 0.1*Foam::pow(ReM, 0.75)) : 0.44;

    const scalar f = max(muc/muMix*Foam::sqrt(1 - alpha), 1e-3);
    const scalar E = (1 + 17.67*Foam::pow(f, 6.0/7.0))/(18.67*f);
    const scalar distorted = (2.0/3.0)*Foam::sqrt(Eo)*sqr(E);
    const scalar cap = (8.0/3.0)*sqr(1 - alpha);

    if (distorted >= viscous)
    {
        regime = distorted <= cap ? 1 : 2;
        return min(distorted, cap)*Re;
    }

    regime = 0;
    return viscous*Re;
}


//- Tomiyama's lift coefficient on the Eotvos number of the horizontal
//  axis of the bubble
scalar TomiyamaCl(const scalar Re, const scalar EoH)
{
    const scalar f =
        0.0010422*Foam::pow3(EoH) - 0.0159*sqr(EoH) - 0.0204*EoH + 0.474;

    if (EoH < 4)
    {
        return min(0.288*Foam::tanh(0.121*Re), f);
    }
    else if (EoH < 10.7)
    {
        return f;
    }

    return -0.288;
}


//- Linear blending weights of the phase properties of the case
scalar f1(const scalar alphaAir)
{
    return min(max((alphaAir - 0.3)/(0.2 + SMALL), 0.0), 1.0);
}

scalar f2(const scalar alphaWater)
{
    return min(max((0.5 - alphaWater)/(0.2 + SMALL), 0.0), 1.0);
}


//- The state of one cell: the air, one of its nodes and the water
struct cellState
{
    scalar alphaAir;
    scalar alphaNode;
    scalar dNode;
    vector UNode;
    vector UWater;
};


//- The drag of the air node in the water, of the water in the air around
//  the node, and of the two continuous, on a uniform state in a cell of
//  volume V
scalar airInWater(const cellState& s)
{
    const scalar Re = mag(s.UNode - s.UWater)*s.dNode/nuWater;

    return
        max(s.alphaNode, residualAir/nAirNodes)
       *0.75*CdRe(Re)*rhoWater*nuWater/sqr(s.dNode);
}

scalar waterInAir(const cellState& s)
{
    const scalar alphaWater = 1 - s.alphaAir;
    const scalar Re = mag(s.UWater - s.UNode)*dWater/nuAir;

    return
        max
        (
            alphaWater*s.alphaNode/max(s.alphaAir, residualAir),
            residualWater
        )
       *0.75*CdRe(Re)*rhoAir*nuAir/sqr(dWater);
}

//- Panicker's fluid-mediated stress per unit of its function of the air's
//  fraction, on the node's slip, zero where all the air is below its
//  threshold
scalar Panicker(const cellState& s)
{
    const scalar Re = mag(s.UNode - s.UWater)*s.dNode/nuWater;

    return
        0.75*CdRe(Re)*4.544*rhoWater*sqr(nuWater/s.dNode)*Re
       *(s.alphaAir >= 0.001 ? 1 : 0);
}

//- The heat transfer of the air node in the water, conduction inside the
//  bubble in series with the convection of Ranz and Marshall around it
scalar heatAirInWater(const cellState& s, const scalar NuInner)
{
    const scalar Re = mag(s.UNode - s.UWater)*s.dNode/nuWater;
    const scalar Pr = CpWater*rhoWater*nuWater/kappaWater;

    const scalar Hout =
        (2 + 0.6*Foam::sqrt(Re)*Foam::cbrt(Pr))*kappaWater/s.dNode;

    const scalar Hin = NuInner*kappaAir/s.dNode;

    const scalar H = NuInner > 0 ? Hout*Hin/(Hout + Hin) : Hout;

    return s.alphaNode*6*H/s.dNode;
}

//- The heat transfer of the water dispersed in the air around the node, by
//  the convection of Ranz and Marshall in the air, in proportion to the
//  share of the node, with no floor
scalar heatWaterInAir(const cellState& s)
{
    const scalar alphaWater = 1 - s.alphaAir;
    const scalar Re = mag(s.UWater - s.UNode)*dWater/nuAir;
    const scalar Pr = CpAir*rhoAir*nuAir/kappaAir;

    const scalar H = (2 + 0.6*Foam::sqrt(Re)*Foam::cbrt(Pr))*kappaAir/dWater;

    return
        alphaWater*s.alphaNode/max(s.alphaAir, residualAir)*6*H/dWater;
}

//- The mass transfer of the air node in the water, by the penetration of
//  Higbie into the water, and after Frossling
scalar massAirInWater(const cellState& s)
{
    const scalar kL =
        2*Foam::sqrt
        (
            DWater*mag(s.UNode - s.UWater)
           /(constant::mathematical::pi*s.dNode)
        );

    return s.alphaNode*6*kL/s.dNode;
}

scalar massFrossling(const cellState& s)
{
    const scalar Re = mag(s.UNode - s.UWater)*s.dNode/nuWater;
    const scalar Sc = nuWater/DWater;
    const scalar Sh = 2 + 0.552*Foam::sqrt(Re)*Foam::cbrt(Sc);

    return s.alphaNode*6*Sh*DWater/sqr(s.dNode);
}

//- The mass transfer of the water dispersed in the air around the node, by
//  the diffusion inside the drop, in proportion to the share of the node
scalar massWaterInAir(const cellState& s)
{
    const scalar alphaWater = 1 - s.alphaAir;
    const scalar kL = 6.58*DWater/dWater;

    return
        alphaWater*s.alphaNode/max(s.alphaAir, residualAir)*6*kL/dWater;
}

scalar segregated(const cellState& s, const scalar V)
{
    const scalar alpha1 = s.alphaNode;
    const scalar alpha2 = 1 - s.alphaAir;
    const scalar mu1 = rhoAir*nuAir;
    const scalar mu2 = rhoWater*nuWater;
    const scalar residual = residualAir + residualWater;

    const scalar magGradI = residual/Foam::cbrt(V);
    const scalar muI = mu1*mu2/(mu1 + mu2);
    const scalar muAlphaI =
        alpha1*mu1*alpha2*mu2
       /(max(alpha1, residualAir)*mu1 + max(alpha2, residualWater)*mu2);
    const scalar rho = s.alphaAir*rhoAir + alpha2*rhoWater;
    const scalar ReI = rho*mag(s.UNode - s.UWater)/(magGradI*muI);
    const scalar lambda = 0.5*ReI + 8*muAlphaI/muI;

    return lambda*sqr(magGradI)*muI;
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

    const wordList phaseNames(phaseProperties.get<wordList>("phases"));

    const interfacialTransfer::blendedDrag drag
    (
        phaseProperties,
        "drag",
        phaseNames
    );

    const interfacialTransfer::blendedVirtualMass virtualMass
    (
        phaseProperties,
        "virtualMass",
        phaseNames
    );

    const interfacialTransfer::blendedFluidMediatedStress dispersion
    (
        phaseProperties,
        "fluidMediatedStress",
        phaseNames
    );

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

    auto field = [&](const word& name, const dimensionSet& dims)
    {
        return volScalarField::New(name, mesh, dimensionedScalar(dims, 0));
    };

    auto vectorField = [&](const word& name)
    {
        return volVectorField::New
        (
            name,
            mesh,
            dimensionedVector(dimVelocity, Zero)
        );
    };

    tmp<volScalarField> alphaAir(field("alpha.air", dimless));
    tmp<volScalarField> alphaNode(field("alpha.air.0", dimless));
    tmp<volScalarField> alphaWater(field("alpha.water", dimless));
    tmp<volScalarField> dNode(field("d.air.0", dimLength));
    tmp<volScalarField> dW(field("d.water", dimLength));
    tmp<volVectorField> UNode(vectorField("U.air.0"));
    tmp<volVectorField> UWater(vectorField("U.water"));
    tmp<volScalarField> rhoA(field("rho.air", dimDensity));
    tmp<volScalarField> rhoW(field("rho.water", dimDensity));
    tmp<volScalarField> nuA(field("nu.air", dimViscosity));
    tmp<volScalarField> nuW(field("nu.water", dimViscosity));

    rhoA.ref() = dimensionedScalar(dimDensity, rhoAir);
    rhoW.ref() = dimensionedScalar(dimDensity, rhoWater);
    nuA.ref() = dimensionedScalar(dimViscosity, nuAir);
    nuW.ref() = dimensionedScalar(dimViscosity, nuWater);
    dW.ref() = dimensionedScalar(dimLength, dWater);

    const interfacialTransfer::phaseState air
    (
        "air", alphaNode(), alphaAir(), dNode(), UNode(), rhoA(), nuA(),
        dimensionedScalar(dimless, residualAir), nAirNodes
    );

    const interfacialTransfer::phaseState water
    (
        "water", alphaWater(), alphaWater(), dW(), UWater(), rhoW(), nuW(),
        dimensionedScalar(dimless, residualWater), 1
    );

    // The same with their thermal properties, for the heat transfer
    tmp<volScalarField> kappaA(field("kappa.air", dimPower/dimLength/dimTemperature));
    tmp<volScalarField> kappaW(field("kappa.water", dimPower/dimLength/dimTemperature));
    tmp<volScalarField> CpA(field("Cp.air", dimSpecificHeatCapacity));
    tmp<volScalarField> CpW(field("Cp.water", dimSpecificHeatCapacity));

    kappaA.ref() = dimensionedScalar(kappaA().dimensions(), kappaAir);
    kappaW.ref() = dimensionedScalar(kappaW().dimensions(), kappaWater);
    CpA.ref() = dimensionedScalar(dimSpecificHeatCapacity, CpAir);
    CpW.ref() = dimensionedScalar(dimSpecificHeatCapacity, CpWater);

    const interfacialTransfer::phaseState airThermal
    (
        "air", alphaNode(), alphaAir(), dNode(), UNode(), rhoA(), nuA(),
        kappaA(), CpA(), dimensionedScalar(dimless, residualAir), nAirNodes
    );

    const interfacialTransfer::phaseState waterThermal
    (
        "water", alphaWater(), alphaWater(), dW(), UWater(), rhoW(), nuW(),
        kappaW(), CpW(), dimensionedScalar(dimless, residualWater), 1
    );

    tmp<volScalarField> DA(field("D.air", dimViscosity));
    tmp<volScalarField> DW(field("D.water", dimViscosity));

    DA.ref() = dimensionedScalar(dimViscosity, DAir);
    DW.ref() = dimensionedScalar(dimViscosity, DWater);

    const interfacialTransfer::phaseState airMass
    (
        "air", alphaNode(), alphaAir(), dNode(), UNode(), rhoA(), nuA(),
        kappaA(), CpA(), DA(), dimensionedScalar(dimless, residualAir),
        nAirNodes
    );

    const interfacialTransfer::phaseState waterMass
    (
        "water", alphaWater(), alphaWater(), dW(), UWater(), rhoW(), nuW(),
        kappaW(), CpW(), DW(), dimensionedScalar(dimless, residualWater), 1
    );

    const interfacialTransfer::blendedMassTransfer massTransfer
    (
        phaseProperties,
        "massTransfer",
        phaseNames
    );

    const interfacialTransfer::blendedMassTransfer massTransferFrossling
    (
        phaseProperties,
        "massTransferFrossling",
        phaseNames
    );

    const interfacialTransfer::blendedMassTransfer massTransferSegregated
    (
        phaseProperties,
        "massTransferSegregated",
        phaseNames
    );

    const interfacialTransfer::blendedHeatTransfer heatTransfer
    (
        phaseProperties,
        "heatTransfer",
        phaseNames
    );

    const interfacialTransfer::blendedHeatTransfer heatTransferOuter
    (
        phaseProperties,
        "heatTransferOuter",
        phaseNames
    );

    const interfacialTransfer::blendedHeatTransfer heatTransferSegregated
    (
        phaseProperties,
        "heatTransferSegregated",
        phaseNames
    );

    const interfacialTransfer::blendedHeatTransfer heatTransferLimit
    (
        phaseProperties,
        "heatTransferLimit",
        phaseNames
    );

    auto setState = [&](const List<cellState>& states)
    {
        forAll(mesh.C(), celli)
        {
            const cellState& s = states[celli];

            alphaAir.ref()[celli] = s.alphaAir;
            alphaNode.ref()[celli] = s.alphaNode;
            alphaWater.ref()[celli] = 1 - s.alphaAir;
            dNode.ref()[celli] = s.dNode;
            UNode.ref()[celli] = s.UNode;
            UWater.ref()[celli] = s.UWater;
        }

        // The patches carry the values of the cells next to them, which a
        // calculated patch is not given by correcting its boundary
        // conditions
        auto toPatches = [](auto& f)
        {
            auto& bf = f.boundaryFieldRef();

            forAll(bf, patchi)
            {
                bf[patchi] = bf[patchi].patchInternalField();
            }
        };

        toPatches(alphaAir.ref());
        toPatches(alphaNode.ref());
        toPatches(alphaWater.ref());
        toPatches(dNode.ref());
        toPatches(UNode.ref());
        toPatches(UWater.ref());
    };

    auto largestError = [&]
    (
        const volScalarField& K,
        const scalarList& expected
    )
    {
        scalar error = 0;

        forAll(expected, celli)
        {
            error =
                max
                (
                    error,
                    mag(K[celli] - expected[celli])
                   /max(mag(expected[celli]), VSMALL)
                );
        }

        return error;
    };

    if (mesh.nCells() != 6)
    {
        FatalErrorInFunction
            << "The case has " << mesh.nCells() << " cells: it is made "
            << "of six" << exit(FatalError);
    }


    Info<< nl << "A case in every cell" << endl;

    {
        const vector Uw(0.01, -0.02, 0);

        const List<cellState> states
        ({
            // The air dispersed, Re of 100: the viscous regime
            {0.1, 0.05, 1e-3, Uw + vector(0, 0.1, 0), Uw},
            // The air dispersed, Re of 5000: the Newton regime
            {0.1, 0.05, 1e-2, Uw + vector(0, 0.5, 0), Uw},
            // A node that carries nothing, at the floor of its drag
            {0.1, 0, 3e-3, Uw + vector(0, 0.2, 0), Uw},
            // The air dispersed, Re of 995: between the crossing of the
            // two branches and 1000, the Newton regime
            {0.2, 0.1, 5e-3, Uw + vector(0.05, 0.1926, 0), Uw},
            // The water dispersed in the air
            {0.8, 0.3, 4e-3, Uw + vector(0, 0.3, 0.02), Uw},
            // The water dispersed, the node carrying little of the air
            {0.9, 1e-5, 2e-3, Uw + vector(0.01, 0.25, 0), Uw}
        });

        setState(states);

        scalarList expectedDrag(6);
        scalarList expectedVm(6);
        scalarList expectedDispersion(6);

        forAll(states, celli)
        {
            const cellState& s = states[celli];

            expectedDrag[celli] =
                airInWater(s)*(1 - f1(s.alphaAir))
              + waterInAir(s)*f2(1 - s.alphaAir);

            // No blending of the virtual mass, whose only model is the
            // one of the air in the water
            expectedVm[celli] = s.alphaNode*0.5*rhoWater;

            // Of the air in the water alone
            expectedDispersion[celli] = Panicker(s)*(1 - f1(s.alphaAir));
        }

        const scalar dragError =
            largestError(drag.K(air, water)(), expectedDrag);

        const scalar vmError =
            largestError(virtualMass.K(air, water)(), expectedVm);

        Info<< "    largest relative error of the drag " << dragError
            << ", of the virtual mass " << vmError << endl;

        check
        (
            dragError < 1e-12,
            "the drag of Schiller and Naumann in both regimes, at its "
            "floor, and of the water dispersed in the air, blended"
        );

        check
        (
            vmError < 1e-12,
            "the virtual mass of the air in the water, not blended"
        );

        const scalar dispersionError =
            largestError(dispersion.K(air, water)(), expectedDispersion);

        Info<< "    largest relative error of the dispersion "
            << dispersionError << endl;

        check
        (
            dispersionError < 1e-12,
            "Panicker's dispersion on the drag of its pair, blended"
        );

        // Its threshold is on the air, not on the node: a node that
        // carries little of an air above the threshold is dispersed, and
        // one of an air below it is not
        {
            const List<cellState> thresholdStates
            ({
                {5e-4, 3e-4, 1e-3, Uw + vector(0, 0.1, 0), Uw},
                {2e-3, 5e-4, 1e-3, Uw + vector(0, 0.1, 0), Uw},
                {2e-3, 2e-6, 2e-3, Uw + vector(0, 0.2, 0), Uw},
                {9e-4, 9e-4, 3e-3, Uw + vector(0, 0.2, 0), Uw},
                {1.1e-3, 1.1e-3, 3e-3, Uw + vector(0, 0.2, 0), Uw},
                {0.05, 1e-4, 5e-4, Uw + vector(0, 0.05, 0), Uw}
            });

            setState(thresholdStates);

            scalarList expectedThreshold(6);
            label nDispersed = 0;

            forAll(thresholdStates, celli)
            {
                expectedThreshold[celli] = Panicker(thresholdStates[celli]);

                if (expectedThreshold[celli] > 0)
                {
                    nDispersed++;
                }
            }

            const scalar thresholdError =
                largestError
                (
                    dispersion.K(air, water)(),
                    expectedThreshold
                );

            Info<< "    largest relative error of the dispersion about its "
                << "threshold " << thresholdError << ", " << nDispersed
                << " of 6 states dispersed" << endl;

            check
            (
                thresholdError < 1e-12 && nDispersed == 4,
                "Panicker's dispersion of a node that carries little of an "
                "air above the threshold, and none where all the air is "
                "below it"
            );

            setState(states);
        }

        scalarList expectedHeat(6);
        scalarList expectedOuter(6);

        forAll(states, celli)
        {
            const cellState& s = states[celli];

            expectedHeat[celli] =
                heatAirInWater(s, 6.58)*(1 - f1(s.alphaAir))
              + heatWaterInAir(s)*f2(1 - s.alphaAir);

            expectedOuter[celli] =
                heatAirInWater(s, 0)*(1 - f1(s.alphaAir));
        }

        const volScalarField KHeat(heatTransfer.K(airThermal, waterThermal));
        const volScalarField KOuter
        (
            heatTransferOuter.K(airThermal, waterThermal)
        );
        const volScalarField KLimit
        (
            heatTransferLimit.K(airThermal, waterThermal)
        );

        const scalar heatError = largestError(KHeat, expectedHeat);
        const scalar outerError = largestError(KOuter, expectedOuter);

        scalar limitError = 0;

        forAll(KLimit, celli)
        {
            limitError =
                max
                (
                    limitError,
                    mag(KLimit[celli] - KOuter[celli])
                   /max(mag(KOuter[celli]), VSMALL)
                );
        }

        Info<< "    largest relative error of the heat transfer " << heatError
            << ", of the convection alone " << outerError << ", of a bubble "
            << "that conducts all but perfectly against it " << limitError
            << endl;

        Info<< "    heat transfer coefficients " << KHeat.primitiveField()
            << endl;

        check
        (
            heatError < 1e-12,
            "the heat of a bubble, conduction inside it in series with "
            "Ranz and Marshall around it, and of the water dispersed in the "
            "air, in proportion to the share of the node, blended"
        );

        check
        (
            outerError < 1e-12 && KOuter[2] == 0,
            "the convection of Ranz and Marshall alone, nothing for a node "
            "that carries nothing"
        );

        check
        (
            limitError < 1e-10,
            "in series with a bubble that conducts all but perfectly, the "
            "convection around it"
        );

        scalarList expectedMass(6);
        scalarList expectedFrossling(6);

        forAll(states, celli)
        {
            const cellState& s = states[celli];

            expectedMass[celli] =
                massAirInWater(s)*(1 - f1(s.alphaAir))
              + massWaterInAir(s)*f2(1 - s.alphaAir);

            expectedFrossling[celli] = massFrossling(s)*(1 - f1(s.alphaAir));
        }

        const scalar massError =
            largestError(massTransfer.K(airMass, waterMass)(), expectedMass);

        const scalar FrosslingError =
            largestError
            (
                massTransferFrossling.K(airMass, waterMass)(),
                expectedFrossling
            );

        Info<< "    largest relative error of the mass transfer "
            << massError << ", after Frossling " << FrosslingError << endl;

        check
        (
            massError < 1e-12,
            "the mass of a bubble by the penetration of Higbie, and of the "
            "water dispersed in the air by the diffusion inside the drop, "
            "in proportion to the share of the node, blended"
        );

        check
        (
            FrosslingError < 1e-12,
            "the mass of a bubble by the convection after Frossling"
        );

        // The gas side in series with the liquid side, for a species of
        // solubility k enhanced by E: inside a circulating bubble around
        // which the water is Higbie's, and around a drop of the water inside
        // which it is the rigid sphere's
        const interfacialTransfer::blendedMassTransfer massTransferTwo
        (
            phaseProperties,
            "massTransferTwoResistance",
            phaseNames
        );

        auto gasSide = [](const interfacialTransfer::massTransferModel& m)
        {
            return m.gasSide();
        };

        check
        (
            massTransferTwo.anyModel(gasSide)
         && !massTransfer.anyModel(gasSide),
            "the models of two resistances give the side of the gas, those "
            "of the liquid alone do not"
        );

        const scalar liquidAloneError =
            largestError(massTransferTwo.K(airMass, waterMass)(), expectedMass);

        scalar seriesError = 0;
        scalar oneSideError = 0;
        scalar gasLimitError = 0;

        for (const scalar k : {1e-12, 0.83, 30.0, 1460.0, 1e16})
        {
            for (const scalar E : {1.0, 3.0})
            {
                const volScalarField kField
                (
                    IOobject("k", runTime.timeName(), mesh),
                    mesh,
                    dimensionedScalar(dimless, k)
                );

                const volScalarField EField
                (
                    IOobject("E", runTime.timeName(), mesh),
                    mesh,
                    dimensionedScalar(dimless, E)
                );

                scalarList expectedSeries(6);
                scalarList expectedOneSide(6);
                scalarList expectedGasLimit(6);

                forAll(states, celli)
                {
                    const cellState& s = states[celli];

                    // Around the bubble the water, inside it the air
                    const scalar KL1 = E*massAirInWater(s);
                    const scalar KG1 =
                        s.alphaNode*6*17.9*DAir/sqr(s.dNode);

                    // Inside the drop the water, around it the air, in
                    // proportion to the share of the node
                    const scalar share =
                        (1 - s.alphaAir)*s.alphaNode
                       /max(s.alphaAir, residualAir);

                    const scalar KL2 = E*massWaterInAir(s);
                    const scalar KG2 = share*6*2*DAir/sqr(dWater);

                    // Nothing where the node carries nothing
                    expectedSeries[celli] =
                        KL1*KG1/max(KG1 + k*KL1, VSMALL)*(1 - f1(s.alphaAir))
                      + KL2*KG2/max(KG2 + k*KL2, VSMALL)*f2(1 - s.alphaAir);

                    expectedOneSide[celli] = E*expectedMass[celli];

                    expectedGasLimit[celli] =
                        KG1/k*(1 - f1(s.alphaAir))
                      + KG2/k*f2(1 - s.alphaAir);
                }

                seriesError =
                    max
                    (
                        seriesError,
                        largestError
                        (
                            massTransferTwo.K
                            (
                                airMass, waterMass, kField, EField
                            )(),
                            expectedSeries
                        )
                    );

                // A model of the liquid side alone gives E K_L
                oneSideError =
                    max
                    (
                        oneSideError,
                        largestError
                        (
                            massTransfer.K
                            (
                                airMass, waterMass, kField, EField
                            )(),
                            expectedOneSide
                        )
                    );

                // A gas that dissolves without bound is held by its side,
                // which it approaches as K_G/(k K_L)
                if (k > 1e6)
                {
                    gasLimitError =
                        largestError
                        (
                            massTransferTwo.K
                            (
                                airMass, waterMass, kField, EField
                            )(),
                            expectedGasLimit
                        );
                }

                // A gas that hardly dissolves by the liquid side
                if (k < 1e-6)
                {
                    oneSideError =
                        max
                        (
                            oneSideError,
                            largestError
                            (
                                massTransferTwo.K
                                (
                                    airMass, waterMass, kField, EField
                                )(),
                                expectedOneSide
                            )
                        );
                }
            }
        }

        Info<< "    two resistances: liquid side alone " << liquidAloneError
            << ", in series " << seriesError << ", the liquid side where the "
            << "gas hardly dissolves or no gas side " << oneSideError
            << ", the gas side where it dissolves without bound "
            << gasLimitError << endl;

        check
        (
            liquidAloneError < 1e-12,
            "the coefficient of the liquid side of two resistances is that of "
            "its liquid model, around the bubble and inside the drop"
        );

        check
        (
            seriesError < 1e-12,
            "the two sides in series, 1/K = 1/(E K_L) + k/K_G, around and "
            "inside the bubble and the drop, blended"
        );

        check
        (
            oneSideError < 1e-10,
            "the liquid side, enhanced, where the gas hardly dissolves or the "
            "model gives no gas side"
        );

        check
        (
            gasLimitError < 1e-10,
            "the side of the gas, K_G/k, where the gas dissolves without bound"
        );

        // Across an interface of the two segregated, on the area of the
        // gradient of the volume fraction of the water, shared among the
        // nodes of the air, where the blending leaves neither dispersed: a
        // volume fraction of the air that rises through the band of the
        // blending from cell to cell
        const List<cellState> bandStates
        ({
            {0.35, 0.1, 3e-3, Uw + vector(0, 0.2, 0), Uw},
            {0.4, 0.15, 3e-3, Uw + vector(0, 0.2, 0), Uw},
            {0.45, 0.2, 3e-3, Uw + vector(0, 0.2, 0), Uw},
            {0.5, 0.2, 3e-3, Uw + vector(0, 0.2, 0), Uw},
            {0.55, 0.25, 3e-3, Uw + vector(0, 0.2, 0), Uw},
            {0.6, 0.3, 3e-3, Uw + vector(0, 0.2, 0), Uw}
        });

        setState(bandStates);

        const volScalarField magGradAlpha(mag(fvc::grad(alphaWater())));

        scalarList expectedSegMass(6);
        scalarList expectedSegHeat(6);
        scalar blendedWeight = 0;

        forAll(bandStates, celli)
        {
            const cellState& s = bandStates[celli];

            const scalar share =
                s.alphaNode/max(s.alphaAir, residualAir)*magGradAlpha[celli];

            const scalar weight = f1(s.alphaAir) - f2(1 - s.alphaAir);

            blendedWeight = max(blendedWeight, weight);

            expectedSegMass[celli] = 1e-4*share*weight;
            expectedSegHeat[celli] = 1000*share*weight;
        }

        const volScalarField KSegMass
        (
            massTransferSegregated.K(airMass, waterMass)
        );

        const volScalarField KSegHeat
        (
            heatTransferSegregated.K(airThermal, waterThermal)
        );

        scalar segError = 0;

        forAll(expectedSegMass, celli)
        {
            segError =
                max
                (
                    segError,
                    max
                    (
                        mag(KSegMass[celli] - expectedSegMass[celli])
                       /max(mag(expectedSegMass[celli]), VSMALL),
                        mag(KSegHeat[celli] - expectedSegHeat[celli])
                       /max(mag(expectedSegHeat[celli]), VSMALL)
                    )
                );
        }

        Info<< "    largest relative error of the segregated heat and mass "
            << segError << ", in cells whose largest weight of the "
            << "segregated regime is " << blendedWeight << endl;

        check
        (
            segError < 1e-12 && blendedWeight > 0,
            "the heat and the mass across the interface of the two "
            "segregated, on the area of the gradient of the volume fraction, "
            "blended"
        );

        setState(states);
    }


    Info<< nl << "The two phases continuous" << endl;

    {
        const scalar V = mesh.V()[0];
        const vector Uw(0, 0.05, 0);

        for (const scalar a : {0.4, 0.6})
        {
            const cellState s{a, 0.3*a, 6e-3, Uw + vector(0, 0.3, 0), Uw};

            setState(List<cellState>(6, s));

            const scalar expected =
                segregated(s, V)*(f1(a) - f2(1 - a))
              + airInWater(s)*(1 - f1(a))
              + waterInAir(s)*f2(1 - a);

            const scalar error =
                largestError(drag.K(air, water)(), scalarList(6, expected));

            Info<< "    alpha.air " << a << ": weights " << f1(a) << ", "
                << f2(1 - a) << ", largest relative error of the drag "
                << error << endl;

            check
            (
                error < 1e-12,
                "the segregated drag blended with the others at alpha.air "
              + Foam::name(a)
            );
        }
    }

    Info<< nl << "The forces of a bubble" << endl;

    {
        const interfacialTransfer::blendedLift lift
        (
            phaseProperties,
            "lift",
            phaseNames
        );

        const interfacialTransfer::blendedWallLubrication wallLubrication
        (
            phaseProperties,
            "wallLubrication",
            phaseNames
        );

        const interfacialTransfer::blendedBubblePressure bubblePressure
        (
            phaseProperties,
            "bubblePressure",
            phaseNames
        );

        const interfacialTransfer::pairInfo airInWater
        (
            phaseProperties,
            "air",
            "in",
            "water"
        );

        dictionary tomiyamaDict;
        tomiyamaDict.add("type", "Tomiyama");
        tomiyamaDict.add("residualRe", 1e-3);
        tomiyamaDict.add("swarmCorrection", dictionary());
        tomiyamaDict.subDict("swarmCorrection").add("type", "none");

        dictionary correlatedDict(tomiyamaDict);
        correlatedDict.set("type", "TomiyamaCorrelated");
        correlatedDict.add("A", 24.0);

        const autoPtr<interfacialTransfer::dragModel> tomiyama
        (
            interfacialTransfer::dragModel::New(tomiyamaDict, airInWater)
        );

        const autoPtr<interfacialTransfer::dragModel> tomiyamaCorrelated
        (
            interfacialTransfer::dragModel::New(correlatedDict, airInWater)
        );

        dictionary ishiiZuberDict(tomiyamaDict);
        ishiiZuberDict.set("type", "IshiiZuber");

        const autoPtr<interfacialTransfer::dragModel> ishiiZuber
        (
            interfacialTransfer::dragModel::New(ishiiZuberDict, airInWater)
        );

        const interfacialTransfer::orderedPair pair(air, water);

        // The water in shear, its velocity growing along the case, with
        // the air slipping upwards through it: every cell a bubble of its
        // own size and slip. The drag is in the viscous regime in the
        // first cell, the distorted one in the second and the Newton one
        // in the last; the lift coefficient is on the tanh of the Reynolds
        // number in the first cell, the cubic in the fifth, its ceiling in
        // the third, the middle range in the fourth and the floor in the
        // second
        const scalar shear = 2;
        List<cellState> states(6);

        const scalarList ds({1e-3, 1e-2, 3e-3, 5e-3, 4.5e-3, 2e-3});
        const scalarList alphaAirs({0.1, 0.1, 0.2, 0.2, 0.8, 0.9});
        const scalarList alphaNodes({0.05, 0.05, 0.1, 0.1, 0.3, 1e-5});
        const scalarList slips({0.005, 0.5, 0.2, 0.18, 0.3, 1.0});

        forAll(states, celli)
        {
            const vector Uw(0.01, shear*mesh.C()[celli].x(), 0);

            states[celli] =
                cellState
                {
                    alphaAirs[celli],
                    alphaNodes[celli],
                    ds[celli],
                    Uw + vector(0.02, slips[celli], 0),
                    Uw
                };
        }

        setState(states);

        scalarList expectedTomiyama(6);
        scalarList expectedCorrelated(6);
        scalarList expectedIshiiZuber(6);
        labelList regimes(3, Zero);
        List<vector> expectedLift(6);
        List<vector> expectedWall(6);

        // The curl of the velocity of the water as the lift takes it
        const volVectorField curlUw(fvc::curl(UWater()));

        // The wall is the patch on the left, at x = 0: its distance is the
        // x of the cell and its normal points into it
        const vector n(-1, 0, 0);

        forAll(states, celli)
        {
            const cellState& s = states[celli];
            const vector Ur = s.UNode - s.UWater;
            const scalar Re = mag(Ur)*s.dNode/nuWater;
            const scalar blend = 1 - f1(s.alphaAir);

            expectedTomiyama[celli] = TomiyamaCdRe(Re, Eo(s.dNode));
            expectedCorrelated[celli] =
                TomiyamaCorrelatedCdRe(Re, Eo(s.dNode), 24);

            label regime = -1;

            expectedIshiiZuber[celli] =
                IshiiZuberCdRe
                (
                    Re,
                    Eo(s.dNode),
                    s.alphaAir,
                    rhoAir*nuAir,
                    rhoWater*nuWater,
                    regime
                );

            regimes[regime]++;

            const scalar EoH = Eo(s.dNode/Foam::cbrt(0.8));

            expectedLift[celli] =
               -blend*s.alphaNode*TomiyamaCl(Re, EoH)*rhoWater
               *(Ur ^ curlUw[celli]);

            const scalar y = mesh.C()[celli].x();

            expectedWall[celli] =
               -blend*s.alphaNode
               *max(0.0, -0.0005/s.dNode + 0.05/y)*rhoWater
               *magSqr(Ur - (Ur & n)*n)*n;
        }

        auto largestVectorError = [&]
        (
            const volVectorField& K,
            const List<vector>& expected
        )
        {
            scalar error = 0;

            forAll(expected, celli)
            {
                error =
                    max
                    (
                        error,
                        mag(K[celli] - expected[celli])
                       /max(mag(expected[celli]), VSMALL)
                    );
            }

            return error;
        };

        const scalar tomiyamaError =
            largestError(tomiyama->CdRe(pair)(), expectedTomiyama);

        const scalar correlatedError =
            largestError
            (
                tomiyamaCorrelated->CdRe(pair)(),
                expectedCorrelated
            );

        Info<< "    largest relative error of the drag of Tomiyama "
            << tomiyamaError << ", correlated " << correlatedError << endl;

        check
        (
            tomiyamaError < 1e-12,
            "the drag of Tomiyama in the viscous, the distorted and the "
            "Newton regime"
        );

        check
        (
            correlatedError < 1e-12,
            "the correlated drag of Tomiyama"
        );

        const scalar ishiiZuberError =
            largestError(ishiiZuber->CdRe(pair)(), expectedIshiiZuber);

        Info<< "    largest relative error of the drag of Ishii and Zuber "
            << ishiiZuberError << " over cells in the viscous, distorted and "
            << "cap regimes " << regimes << endl;

        check
        (
            ishiiZuberError < 1e-12 && min(regimes) > 0,
            "the drag of Ishii and Zuber in the viscous, the distorted and "
            "the cap regime, on the viscosity of the mixture"
        );

        // The two regimes of Ishii and Zuber as the paper states them,
        // through Ki = 0.75 Cd Re rho_c nu_c/d^2 of the drag model: in the
        // viscous regime the drag on a bubble, Ki |U_r| pi d^3/6, is that of
        // Stokes on the viscosity of the mixture times 1 + 0.1 Re_m^0.75; in
        // the distorted one, where Ki/|U_r| does not depend on the slip, the
        // terminal slip of the swarm, Ki u = (1 - alpha) drho g, gives their
        // drift velocity, (1 - alpha) u = v_inf (1 - alpha)^1.5
        // 18.67 f/(1 + 17.67 f^(6/7)), f = (1 - alpha)^(1/2) mu_c/mu_m and
        // v_inf = sqrt(2) (g sigma drho/rho_c^2)^(1/4) the terminal slip of
        // a single distorted bubble
        {
            const volScalarField Ki(ishiiZuber->Ki(pair));

            const scalar pi = constant::mathematical::pi;
            const scalar muc = rhoWater*nuWater;
            const scalar mud = rhoAir*nuAir;
            const scalar drho = rhoWater - rhoAir;
            const scalar vInf =
                Foam::sqrt(2.0)
               *Foam::pow(magG*sigma*drho/sqr(rhoWater), 0.25);

            scalar stokesError = 0;
            scalar driftError = 0;
            label nViscous = 0;
            label nDistorted = 0;

            forAll(states, celli)
            {
                const cellState& s = states[celli];
                const scalar magUr = mag(s.UNode - s.UWater);
                const scalar d = s.dNode;
                const scalar alpha = s.alphaAir;
                const scalar muMix = IshiiZuberMuMix(alpha, mud, muc);
                const scalar ReM = rhoWater*magUr*d/muMix;

                label regime = -1;
                IshiiZuberCdRe
                (
                    magUr*d/nuWater,
                    Eo(d),
                    alpha,
                    mud,
                    muc,
                    regime
                );

                if (regime == 0 && ReM <= 1000)
                {
                    nViscous++;

                    const scalar stokes =
                        3*pi*muMix*d*magUr*(1 + 0.1*Foam::pow(ReM, 0.75));

                    stokesError =
                        max
                        (
                            stokesError,
                            mag(Ki[celli]*magUr*pi*pow3(d)/6 - stokes)/stokes
                        );
                }
                else if (regime == 1)
                {
                    nDistorted++;

                    const scalar u =
                        Foam::sqrt((1 - alpha)*drho*magG*magUr/Ki[celli]);

                    const scalar f = Foam::sqrt(1 - alpha)*muc/muMix;

                    const scalar drift =
                        vInf*Foam::pow(1 - alpha, 1.5)*18.67*f
                       /(1 + 17.67*Foam::pow(f, 6.0/7.0));

                    driftError =
                        max(driftError, mag((1 - alpha)*u - drift)/drift);
                }
            }

            Info<< "    Ishii and Zuber: largest relative error of the "
                << "viscous drag from Stokes's on the viscosity of the "
                << "mixture " << stokesError << " in " << nViscous
                << " cells, of the drift velocity of the distorted swarm "
                << driftError << " in " << nDistorted << " cells" << endl;

            check
            (
                nViscous > 0 && stokesError < 1e-12,
                "the viscous drag of Ishii and Zuber on a bubble, that of "
                "Stokes on the viscosity of the mixture times "
                "1 + 0.1 Re_m^0.75"
            );

            check
            (
                nDistorted > 0 && driftError < 1e-12,
                "the terminal slip of a distorted swarm, the drift velocity "
                "of Ishii and Zuber, v_inf (1 - alpha)^1.5 "
                "18.67 f/(1 + 17.67 f^(6/7))"
            );
        }

        // Simonnet's swarm correction on Tomiyama's drag: Ki is the drag
        // alone times Cs = (1 - a)[(1 - a)^25 + (4.8 a/(1 - a))^25]^(-2/25)
        // on the holdup of the air, bounded at alphaMax (0.3 here: the
        // last two cells, at 0.8 and 0.9, take its value at 0.3)
        {
            dictionary simonnetDict(tomiyamaDict);
            simonnetDict.subDict("swarmCorrection").set("type", "Simonnet");
            simonnetDict.subDict("swarmCorrection").add("alphaMax", 0.3);

            const autoPtr<interfacialTransfer::dragModel> tomiyamaSimonnet
            (
                interfacialTransfer::dragModel::New(simonnetDict, airInWater)
            );

            const volScalarField KiAlone(tomiyama->Ki(pair));
            const volScalarField KiSwarm(tomiyamaSimonnet->Ki(pair));

            scalarList expectedSwarm(states.size());

            forAll(states, celli)
            {
                const scalar a = min(states[celli].alphaAir, 0.3);
                const scalar Cs =
                    (1 - a)
                   *Foam::pow
                    (
                        Foam::pow(1 - a, 25)
                      + Foam::pow(4.8*a/(1 - a), 25),
                        -2.0/25.0
                    );

                expectedSwarm[celli] = Cs*KiAlone[celli];
            }

            const scalar simonnetError = largestError(KiSwarm, expectedSwarm);

            Info<< "    largest relative error of the drag of Tomiyama "
                << "with Simonnet's swarm correction " << simonnetError
                << endl;

            check
            (
                simonnetError < 1e-12,
                "Simonnet's swarm correction of the drag, held above its "
                "alphaMax"
            );
        }

        // McClure et al.'s (2017) swarm correction on Tomiyama's drag: Ki is the drag
        // alone times Cs = min((1 - a)^50 + b, 1) on the holdup of the air,
        // b = 0.08
        {
            dictionary mcClureDict(tomiyamaDict);
            mcClureDict.subDict("swarmCorrection").set("type", "McClure2017");
            mcClureDict.subDict("swarmCorrection").add("b", 0.08);

            const autoPtr<interfacialTransfer::dragModel> tomiyamaMcClure
            (
                interfacialTransfer::dragModel::New(mcClureDict, airInWater)
            );

            const volScalarField KiAlone(tomiyama->Ki(pair));
            const volScalarField KiSwarm(tomiyamaMcClure->Ki(pair));

            scalarList expectedSwarm(states.size());

            forAll(states, celli)
            {
                const scalar a = states[celli].alphaAir;
                const scalar Cs = min(Foam::pow(1 - a, 50) + 0.08, 1.0);

                expectedSwarm[celli] = Cs*KiAlone[celli];
            }

            const scalar mcClureError = largestError(KiSwarm, expectedSwarm);

            Info<< "    largest relative error of the drag of Tomiyama "
                << "with McClure et al.'s (2017) swarm correction " << mcClureError << endl;

            check
            (
                mcClureError < 1e-12,
                "McClure et al.'s (2017) swarm correction of the drag"
            );
        }

        // Ertekin et al.'s (2021) swarm correction on Tomiyama's drag: Ki is
        // the drag alone times k f, f = 1 where Simonnet's f' >= 1, 0.8 f'
        // below, k 0.75; the cells at 0.1 have f' > 1, those at 0.2 and
        // above f' < 1
        {
            dictionary mcClure2021Dict(tomiyamaDict);
            mcClure2021Dict.subDict("swarmCorrection").set("type", "McClure2021");
            mcClure2021Dict.subDict("swarmCorrection").add("kSurfactant", 0.75);

            const autoPtr<interfacialTransfer::dragModel> tomiyamaMcClure2021
            (
                interfacialTransfer::dragModel::New(mcClure2021Dict, airInWater)
            );

            const volScalarField KiAlone(tomiyama->Ki(pair));
            const volScalarField KiSwarm(tomiyamaMcClure2021->Ki(pair));

            scalarList expectedSwarm(states.size());

            forAll(states, celli)
            {
                const scalar a = min(states[celli].alphaAir, 0.99);
                const scalar fPrime =
                    (1 - a)
                   *Foam::pow
                    (
                        Foam::pow(1 - a, 25)
                      + Foam::pow(4.8*a/(1 - a), 25),
                        -2.0/25.0
                    );
                const scalar f = fPrime >= 1 ? 1.0 : 0.8*fPrime;

                expectedSwarm[celli] = 0.75*f*KiAlone[celli];
            }

            const scalar mcClure2021Error =
                largestError(KiSwarm, expectedSwarm);

            Info<< "    largest relative error of the drag of Tomiyama "
                << "with Ertekin et al.'s (2021) swarm correction "
                << mcClure2021Error << endl;

            check
            (
                mcClure2021Error < 1e-12,
                "Ertekin et al.'s (2021) swarm correction of the drag, "
                "held at 1 where Simonnet's exceeds 1"
            );
        }

        // Ertekin et al.'s (2021) swarm correction continued by a slip that
        // levels at beta times the terminal velocity of a bubble: Ki is the
        // drag alone times k [f^(n/2) + ((1 - alpha)/beta^2)^(n/2)]^(2/n),
        // which is that of McClure2021 to 1e-3 where the holdup is at most
        // 0.25 and (1 - alpha)/beta^2 to 1e-3 where it is at least 0.5
        {
            dictionary plateauDict(tomiyamaDict);
            plateauDict.subDict("swarmCorrection").set
            (
                "type",
                "McClure2021SlipPlateau"
            );
            plateauDict.subDict("swarmCorrection").add("kSurfactant", 0.75);
            plateauDict.subDict("swarmCorrection").add("beta", 2.4);

            const autoPtr<interfacialTransfer::dragModel> tomiyamaPlateau
            (
                interfacialTransfer::dragModel::New(plateauDict, airInWater)
            );

            const volScalarField KiAlone(tomiyama->Ki(pair));
            const volScalarField KiPlateau(tomiyamaPlateau->Ki(pair));

            scalarList expectedPlateau(states.size());
            scalar lowError = 0;
            scalar highError = 0;

            forAll(states, celli)
            {
                const scalar a = states[celli].alphaAir;
                const scalar fPrime =
                    Foam::pow3(1 - a)
                   *Foam::pow
                    (
                        Foam::pow(1 - a, 50) + Foam::pow(4.8*a, 25),
                        -2.0/25.0
                    );
                const scalar f = fPrime >= 1 ? 1.0 : 0.8*fPrime;
                const scalar level = (1 - a)/sqr(2.4);

                expectedPlateau[celli] =
                    0.75
                   *Foam::pow
                    (
                        Foam::pow(f, 12.5) + Foam::pow(level, 12.5),
                        0.08
                    )
                   *KiAlone[celli];

                const scalar Cs = KiPlateau[celli]/(0.75*KiAlone[celli]);

                if (a <= 0.25)
                {
                    lowError = max(lowError, mag(Cs/f - 1));
                }
                else if (a >= 0.5)
                {
                    highError = max(highError, mag(Cs/level - 1));
                }
            }

            const scalar plateauError =
                largestError(KiPlateau, expectedPlateau);

            Info<< "    largest relative error of the drag of Tomiyama "
                << "with the swarm correction of the slip plateau "
                << plateauError << ", from that of Ertekin et al. up to a "
                << "holdup of 0.25 " << lowError << ", from the plateau "
                << "from 0.5 " << highError << endl;

            check
            (
                plateauError < 1e-12 && lowError < 1e-3 && highError < 1e-3,
                "Ertekin et al.'s (2021) swarm correction continued by a "
                "slip that levels"
            );
        }

        // The hyperbolic blending, centred at 0.5 for the air and 0.15 for
        // the water over a width of 0.4: f1 and f2 against their tanh in
        // every cell, and the weight f1 - f2 of the models where neither is
        // dispersed not negative, the centres summing to less than one
        {
            dictionary hyperbolicDict;
            hyperbolicDict.add("type", "hyperbolic");
            hyperbolicDict.add("maxDispersedAlpha.air", 0.5);
            hyperbolicDict.add("maxDispersedAlpha.water", 0.15);
            hyperbolicDict.add("transitionAlphaScale", 0.4);

            const autoPtr<interfacialTransfer::blendingMethod> hyperbolic
            (
                interfacialTransfer::blendingMethod::New
                (
                    hyperbolicDict,
                    phaseNames
                )
            );

            const volScalarField f1(hyperbolic->f1(air, water));
            const volScalarField f2(hyperbolic->f2(air, water));

            scalar f1Error = 0;
            scalar f2Error = 0;
            scalar segregatedMin = GREAT;

            forAll(states, celli)
            {
                const scalar aAir = air.phaseAlpha()[celli];
                const scalar aWater = water.phaseAlpha()[celli];

                f1Error = max
                (
                    f1Error,
                    mag(f1[celli] - (1 + Foam::tanh(10*(aAir - 0.5)))/2)
                );
                f2Error = max
                (
                    f2Error,
                    mag(f2[celli] - (1 + Foam::tanh(10*(0.15 - aWater)))/2)
                );
                segregatedMin = min(segregatedMin, f1[celli] - f2[celli]);
            }

            Info<< "    hyperbolic blending: largest error of f1 " << f1Error
                << ", of f2 " << f2Error << ", smallest weight of the "
                << "segregated models " << segregatedMin << endl;

            check
            (
                f1Error < 1e-14 && f2Error < 1e-14 && segregatedMin >= 0,
                "the hyperbolic blending, its weights and a band where "
                "neither phase is dispersed"
            );
        }

        const scalar liftError =
            largestVectorError(lift.K(air, water)(), expectedLift);

        Info<< "    largest relative error of the lift " << liftError
            << endl;

        check
        (
            liftError < 1e-12,
            "the lift of Tomiyama in the three ranges of its coefficient, "
            "on a constant aspect ratio, blended"
        );

        // The aspect ratio rounding towards the wall on the left, E =
        // max(1 - C y/d, E0), with a C that leaves the bubbles rounding
        // in five cells and at E0 in the last
        {
            dictionary nearWallDict;
            nearWallDict.add("type", "nearWall");
            nearWallDict.add("E0", 0.65);
            nearWallDict.add("C", 0.002);

            const autoPtr<interfacialTransfer::aspectRatioModel> nearWall
            (
                interfacialTransfer::aspectRatioModel::New
                (
                    nearWallDict,
                    airInWater
                )
            );

            const volScalarField E(nearWall->E(pair));

            scalar EError = 0;
            label nRounding = 0;

            forAll(states, celli)
            {
                const scalar y = mesh.C()[celli].x();

                const scalar expected =
                    max(1 - 0.002*y/states[celli].dNode, 0.65);

                nRounding += (expected > 0.65);
                EError = max(EError, mag(E[celli] - expected));
            }

            Info<< "    largest error of the aspect ratio near the wall "
                << EError << " over " << nRounding << " cells rounding"
                << endl;

            check
            (
                EError < 1e-12 && nRounding == 5,
                "the aspect ratio rounding towards the wall, at its floor "
                "away from it"
            );
        }

        const scalar wallError =
            largestVectorError
            (
                wallLubrication.K(air, water)(),
                expectedWall
            );

        Info<< "    largest relative error of the wall lubrication "
            << wallError << endl;

        check
        (
            wallError < 1e-12,
            "the wall lubrication of Antal, active and not, on the distance "
            "to the wall on the left, blended"
        );

        // The same force given for the water dispersed in the air: the
        // node receives the opposite of Antal's force on the drops, which
        // the node shares with the other nodes of the air, the distance to
        // the wall taken on the diameter of the drops, with a coefficient
        // that keeps it active in the two cells where the water is dispersed
        {
            IStringStream wallStream
            (
                "wallLubrication ((water in air) "
                "{ type Antal; Cw1 -0.0005; Cw2 6; });"
            );

            dictionary waterInAirProperties(phaseProperties);
            waterInAirProperties.merge(dictionary(wallStream));

            const interfacialTransfer::blendedWallLubrication wallOfWater
            (
                waterInAirProperties,
                "wallLubrication",
                phaseNames
            );

            List<vector> expectedOnNode(6);

            forAll(states, celli)
            {
                const cellState& s = states[celli];
                const scalar alphaWater = 1 - s.alphaAir;
                const vector Ur = s.UWater - s.UNode;
                const scalar y = mesh.C()[celli].x();

                expectedOnNode[celli] =
                    f2(alphaWater)
                   *alphaWater*s.alphaNode/max(s.alphaAir, residualAir)
                   *max(0.0, -0.0005/dWater + 6/y)*rhoAir
                   *magSqr(Ur - (Ur & n)*n)*n;
            }

            const scalar error =
                largestVectorError(wallOfWater.K(air, water)(), expectedOnNode);

            Info<< "    largest relative error of the wall lubrication of "
                << "the water in the air " << error << endl;

            check
            (
                error < 1e-12,
                "the wall lubrication of the water dispersed in the air, "
                "the opposite of the force on the drops, shared by the "
                "node, blended"
            );
        }

        // No bubble pressure
        {
            dictionary noneDict;
            noneDict.add("type", "none");

            const autoPtr<interfacialTransfer::bubblePressureModel> none
            (
                interfacialTransfer::bubblePressureModel::New
                (
                    noneDict,
                    airInWater
                )
            );

            const scalar noneP =
                gMax(mag(none->P(pair, drag.model1In2())())());

            Info<< "    largest bubble pressure of none " << noneP << endl;

            check(noneP == 0, "no bubble pressure");
        }

        // Fox and Batchelor on the velocity of a single bubble, the
        // model of the case: G against its closed form and G' against the
        // central difference of G, in every cell, the two above close packing
        // included; S the square of the velocity at
        // which Ishii and Zuber's drag on a single bubble balances its
        // buoyancy in the liquid, the same on a state of the phase with
        // another slip and another holdup, positive in the cell of nearly
        // pure gas, and in the distorted regime the closed form
        // sqrt(2) (g sigma drho/rho_c^2)^(1/4), with no diameter in it
        {
            const interfacialTransfer::bubblePressureModel& single =
                bubblePressure.model1In2();

            const scalar alphaCp = 0.62;
            const scalar e = 1;
            const dimensionedScalar h(dimless, 1e-6);

            const volScalarField G(single.G(alphaAir()));
            const volScalarField dG(single.dGdAlpha(alphaAir()));
            const volScalarField dGCentral
            (
                (single.G(alphaAir() + h) - single.G(alphaAir() - h))/(2*h)
            );
            const volScalarField S(single.S(pair, ishiiZuber()));
            const volScalarField P(single.P(pair, ishiiZuber()));

            // The phase at half its holdup and three times its slip
            const volScalarField alphaOther("alphaOther", 0.5*air.phaseAlpha());
            const volVectorField UOther
            (
                "UOther",
                water.U() + 3*(air.U() - water.U())
            );
            const interfacialTransfer::phaseState other
            (
                air.name(),
                alphaOther,
                alphaOther,
                air.d(),
                UOther,
                air.rho(),
                air.nu(),
                air.residualAlpha(),
                air.nNodes()
            );
            const interfacialTransfer::orderedPair otherPair(other, water);
            const volScalarField SOther(single.S(otherPair, ishiiZuber()));

            // The drag on a single bubble rising at the velocity found
            const dimensionedVector& gravity = interfacialTransfer::g(pair);
            const scalar magG = mag(gravity.value());
            const volScalarField v(sqrt(S));
            const volScalarField alphaZero("alphaZero", 0*air.phaseAlpha());
            const volVectorField UTrial
            (
                "UTrial",
                water.U() - v*gravity/mag(gravity)
            );
            const interfacialTransfer::phaseState trial
            (
                air.name(),
                alphaZero,
                alphaZero,
                air.d(),
                UTrial,
                air.rho(),
                air.nu(),
                air.residualAlpha(),
                air.nNodes()
            );
            const interfacialTransfer::orderedPair trialPair(trial, water);
            const volScalarField Ki(ishiiZuber().Ki(trialPair));

            scalar GError = 0;
            scalar dGError = 0;
            scalar sameError = 0;
            scalar GPError = 0;
            scalar balanceError = 0;
            scalar closedError = 0;
            label nDistorted = 0;
            scalar SMin = GREAT;

            forAll(states, celli)
            {
                const scalar alpha = states[celli].alphaAir;
                const scalar d = states[celli].dNode;
                const scalar drho = mag(water.rho()[celli] - air.rho()[celli]);
                const scalar rhoc = water.rho()[celli];
                const scalar nuc = water.nu()[celli];

                const scalar x = max(alpha, scalar(0))/alphaCp;
                const scalar c = Foam::cbrt(x);
                const scalar GExpected =
                    max(alpha, scalar(0))*x
                   *(1 - x + 2*(1 + e)*alphaCp*x*(1 + c + sqr(c)));

                GError = max
                (
                    GError,
                    mag(G[celli] - GExpected)/max(GExpected, SMALL)
                );

                dGError = max
                (
                    dGError,
                    mag(dG[celli] - dGCentral[celli])
                   /max(mag(dG[celli]), scalar(1))
                );

                sameError = max
                (
                    sameError,
                    mag(S[celli] - SOther[celli])/max(S[celli], SMALL)
                );

                if (alpha > 0)
                {
                    GPError = max
                    (
                        GPError,
                        mag(G[celli]*S[celli]/alpha - P[celli])
                       /max(mag(P[celli]), SMALL)
                    );
                }

                const scalar buoyancy = drho*magG;

                balanceError = max
                (
                    balanceError,
                    mag(Ki[celli]*v[celli] - buoyancy)/buoyancy
                );

                SMin = min(SMin, S[celli]);

                // Ishii and Zuber's regime of the single bubble at the
                // velocity found: distorted where its Cd Re exceeds the
                // viscous branch and lies under the churn cap of 8/3
                const scalar Re = v[celli]*d/nuc;
                const scalar Eo = drho*magG*sqr(d)/sigma;
                const scalar CdReViscous =
                    Re < 1000 ? 24*(1 + 0.1*Foam::pow(Re, 0.75)) : 0.44*Re;
                const scalar CdReDistorted = (2.0/3.0)*Foam::sqrt(Eo)*Re;

                if
                (
                    CdReDistorted >= CdReViscous
                 && (2.0/3.0)*Foam::sqrt(Eo) <= 8.0/3.0
                )
                {
                    nDistorted++;

                    const scalar vClosed =
                        Foam::sqrt(2.0)*Foam::pow(magG*sigma*drho/sqr(rhoc), 0.25);

                    closedError = max
                    (
                        closedError,
                        mag(v[celli] - vClosed)/vClosed
                    );
                }
            }

            Info<< "    FoxBatchelorSingleBubble: largest relative "
                << "error of G against its closed form " << GError
                << ", of G' from the central difference " << dGError
                << ", of S between two states of the phase "
                << sameError << ", of G S/alpha from P " << GPError
                << ", of the drag on the single bubble from its buoyancy "
                << balanceError << ", of v from the closed form in "
                << nDistorted << " distorted cells " << closedError
                << ", smallest S " << SMin << endl;

            check
            (
                GError < 1e-12,
                "G of FoxBatchelorSingleBubble, below and above close packing"
            );

            check
            (
                dGError < 1e-6,
                "the derivative of G of FoxBatchelorSingleBubble, continuous "
                "through close packing"
            );

            check
            (
                sameError < 1e-12,
                "the velocity scale of FoxBatchelorSingleBubble does not "
                "depend on the slip or the holdup of the phase"
            );

            check
            (
                GPError < 1e-10,
                "alpha P = G(alpha) S of FoxBatchelorSingleBubble"
            );

            check
            (
                balanceError < 1e-5,
                "the velocity of FoxBatchelorSingleBubble balances Ishii "
                "and Zuber's drag on a single bubble against its buoyancy"
            );

            check
            (
                nDistorted > 0 && closedError < 1e-5,
                "the velocity of a distorted single bubble is "
                "sqrt(2) (g sigma drho/rho_c^2)^(1/4)"
            );

            check
            (
                SMin > 0,
                "the velocity scale of FoxBatchelorSingleBubble is positive "
                "in every cell, the nearly pure gas included"
            );
        }

        // The lift of Saffman with the correction of Mei, on bubbles of a
        // tenth of a millimetre in the same shear: a slip in every cell
        // that puts the Reynolds number on either side of 40, and no slip
        // at all in the last cell, where the coefficient is zero
        dictionary saffmanMeiDict;
        saffmanMeiDict.add("type", "SaffmanMei");

        const autoPtr<interfacialTransfer::liftModel> saffmanMei
        (
            interfacialTransfer::liftModel::New(saffmanMeiDict, airInWater)
        );

        List<cellState> smallStates(6);

        const scalarList smallDs({1e-4, 8e-5, 1e-4, 5e-5, 1e-4, 1e-4});
        const scalarList smallSlips({0.05, 0.1, 0.3, 0.5, 0.8, 0});

        forAll(smallStates, celli)
        {
            const vector Uw(0.01, shear*mesh.C()[celli].x(), 0);

            const vector slip =
                smallSlips[celli] > 0
              ? vector(0.02, smallSlips[celli], 0)
              : Zero;

            smallStates[celli] =
                cellState{0.1, 0.05, smallDs[celli], Uw + slip, Uw};
        }

        setState(smallStates);

        const volVectorField curlUwSmall(fvc::curl(UWater()));

        scalarList expectedCl(6);
        labelList sides(2, Zero);

        forAll(smallStates, celli)
        {
            const cellState& s = smallStates[celli];
            const scalar G = mag(curlUwSmall[celli]);
            const scalar magUr = mag(s.UNode - s.UWater);

            if (magUr < SMALL)
            {
                expectedCl[celli] = 0;
                continue;
            }

            const scalar Re = magUr*s.dNode/nuWater;
            const scalar ReOmega = G*sqr(s.dNode)/nuWater;
            const scalar beta = G*s.dNode/(2*magUr);
            const scalar ClS =
                6.46*3.0/(2.0*constant::mathematical::pi)
               /Foam::sqrt(ReOmega);

            scalar ratio = 0;

            if (Re <= 40)
            {
                ratio =
                    (1 - 0.3314*Foam::sqrt(beta))*Foam::exp(-Re/10.0)
                  + 0.3314*Foam::sqrt(beta);
                sides[0]++;
            }
            else
            {
                ratio = 0.0524*Foam::sqrt(beta*Re);
                sides[1]++;
            }

            expectedCl[celli] = ClS*ratio;
        }

        const volScalarField Cl(saffmanMei->Cl(pair));

        scalar saffmanMeiError = 0;

        forAll(expectedCl, celli)
        {
            if (celli < 5)
            {
                saffmanMeiError =
                    max
                    (
                        saffmanMeiError,
                        mag(Cl[celli] - expectedCl[celli])
                       /mag(expectedCl[celli])
                    );
            }
        }

        Info<< "    largest relative error of the lift coefficient of "
            << "Saffman and Mei " << saffmanMeiError << " over cells with "
            << "Re below and above 40 " << sides << ", the coefficient "
            << "without slip " << Cl[5] << endl;

        check
        (
            saffmanMeiError < 1e-12 && min(sides) > 0,
            "the lift coefficient of Saffman with the correction of Mei on "
            "both sides of Re = 40"
        );

        check
        (
            Cl[5] == 0,
            "no lift of Saffman and Mei without slip"
        );

        setState(states);
    }

    Info<< nl << "The solubility" << endl;

    {
        autoPtr<interfacialTransfer::interfaceCompositionModel> solubility
        (
            interfacialTransfer::interfaceCompositionModel::New
            (
                phaseProperties.subDict("interfaceComposition")
            )
        );

        const scalar T = 320;

        const scalar errorRef =
            max
            (
                mag(solubility->k(0, 298.15) - 0.83)/0.83,
                mag(solubility->k(1, 298.15) - 0.032)/0.032
            );

        // The constant of the solubility on the partial pressure, and the
        // factor T/Tref of the concentration of the gas
        const scalar expected0 =
            0.83*(T/298.15)*Foam::exp(2400*(1/T - 1/298.15));
        const scalar expected1 =
            0.032*(T/298.15)*Foam::exp(1700*(1/T - 1/298.15));

        const scalar errorT =
            max
            (
                mag(solubility->k(0, T) - expected0)/expected0,
                mag(solubility->k(1, T) - expected1)/expected1
            );

        Info<< "    at 320 K: CO2 " << solubility->k(0, T) << ", O2 "
            << solubility->k(1, T) << "; largest relative errors "
            << errorRef << " at the reference, " << errorT << " at 320 K"
            << endl;

        check
        (
            solubility->species() == wordList({"CO2", "O2"})
         && errorRef < 1e-15 && errorT < 1e-14
            // The values at 320 K, computed apart
         && mag(solubility->k(0, T) - 0.51414768) < 1e-8
         && mag(solubility->k(1, T) - 0.023269238) < 1e-9,
            "Henry's solubilities at their reference temperature and after "
            "van 't Hoff at another"
        );
    }

    Info<< nl << "The enhancement by a reaction in the film" << endl;

    {
        autoPtr<interfacialTransfer::enhancementModel> film
        (
            interfacialTransfer::enhancementModel::New
            (
                phaseProperties.subDict("enhancementFilm")
            )
        );

        autoPtr<interfacialTransfer::enhancementModel> renewal
        (
            interfacialTransfer::enhancementModel::New
            (
                phaseProperties.subDict("enhancementRenewal")
            )
        );

        scalar error = 0;

        for (const scalar Ha : {1e-6, 0.5, 3.0, 30.0})
        {
            const scalar Efilm = Ha/Foam::tanh(Ha);
            const scalar Erenewal = Foam::sqrt(1 + sqr(Ha));

            error = max(error, mag(film->E(Ha) - Efilm)/Efilm);
            error = max(error, mag(renewal->E(Ha) - Erenewal)/Erenewal);
        }

        // Pohorecki and Moniuk at 25 C, and a Hatta number of its own
        const scalar T = 298.15;
        const scalar k2 = Foam::pow(10.0, 11.895 - 2382/T);
        const scalar k2Error = mag(film->k2(T) - k2)/k2;

        const scalar Ha =
            interfacialTransfer::enhancementModel::Hatta(k2, 0.1, 1.9e-9, 1e-4);
        const scalar HaError =
            mag(Ha - Foam::sqrt(k2*0.1*1.9e-9)/1e-4)
           /(Foam::sqrt(k2*0.1*1.9e-9)/1e-4);

        Info<< "    largest relative error of the enhancement " << error
            << "; k2 at 25 C " << film->k2(T) << " m^3/kmol/s, of Pohorecki "
            << "and Moniuk " << k2 << ", relative error " << k2Error
            << "; Hatta number of 0.1 kmol/m^3 " << Ha << endl;

        check
        (
            error < 1e-12,
            "the enhancement of the film theory and of the surface renewal, "
            "from a slow reaction to a fast one"
        );

        check
        (
            k2Error < 1e-5 && HaError < 1e-14,
            "the rate constant of carbon dioxide with hydroxide ions after "
            "Pohorecki and Moniuk, and the Hatta number"
        );

        // The enhancement in a blend: every model on its own k_L, so that
        // the part of the absorption the reaction limits is on the area
        // of each model with its weight. Bubbles alone, in their band,
        // drops in theirs and drops alone, at the velocity of the reaction
        // of carbon dioxide in 0.1 kmol/m^3 of hydroxide ions
        const vector Uw(0.01, -0.02, 0);

        const List<cellState> blendStates
        ({
            {0.1, 0.05, 2e-3, Uw + vector(0, 0.2, 0), Uw},
            {0.35, 0.2, 3e-3, Uw + vector(0, 0.25, 0), Uw},
            {0.45, 0.15, 4e-3, Uw + vector(0.02, 0.3, 0), Uw},
            {0.55, 0.3, 3e-3, Uw + vector(0, 0.3, 0.02), Uw},
            {0.65, 0.4, 2e-3, Uw + vector(0.01, 0.25, 0), Uw},
            {0.9, 0.5, 2e-3, Uw + vector(0, 0.2, 0), Uw}
        });

        setState(blendStates);

        const scalar vR = Foam::sqrt(k2*0.1*DWater);

        const volScalarField kField
        (
            IOobject("k", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(dimless, 0.83)
        );

        const volScalarField vReaction
        (
            IOobject("vReaction", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(dimVelocity, vR)
        );

        scalar blendError = 0;
        const interfacialTransfer::blendedMassTransfer massTransferTwo
        (
            phaseProperties,
            "massTransferTwoResistance",
            phaseNames
        );

        scalar oneFactorGap = 0;
        scalar seriesError = 0;
        scalar segregatedError = 0;

        for (const auto* model : {film.get(), renewal.get()})
        {
            scalarList expectedEnhanced(6);

            // The factor of the one model that acts in every cell
            volScalarField EOwn
            (
                IOobject("EOwn", runTime.timeName(), mesh),
                mesh,
                dimensionedScalar(dimless, 1)
            );

            forAll(blendStates, celli)
            {
                const cellState& s = blendStates[celli];

                const scalar kLBubble =
                    2*Foam::sqrt
                    (
                        DWater*mag(s.UNode - s.UWater)
                       /(constant::mathematical::pi*s.dNode)
                    );
                const scalar kLDrop = 6.58*DWater/dWater;

                const scalar wBubble = 1 - f1(s.alphaAir);
                const scalar wDrop = f2(1 - s.alphaAir);

                expectedEnhanced[celli] =
                    wBubble*model->E(vR/kLBubble)*massAirInWater(s)
                  + wDrop*model->E(vR/kLDrop)*massWaterInAir(s);

                // The same factor on the k_L of the bubbles for the whole
                // blend, which the states have to tell from it
                const scalar KBlended =
                    wBubble*massAirInWater(s) + wDrop*massWaterInAir(s);

                oneFactorGap =
                    max
                    (
                        oneFactorGap,
                        mag
                        (
                            model->E(vR/kLBubble)*KBlended
                           /expectedEnhanced[celli]
                          - 1
                        )
                    );

                EOwn[celli] =
                    wBubble > 0
                  ? model->E(vR/kLBubble)
                  : model->E(vR/kLDrop);
            }

            blendError =
                max
                (
                    blendError,
                    largestError
                    (
                        massTransfer.K
                        (
                            airMass, waterMass, kField, *model, vReaction
                        )(),
                        expectedEnhanced
                    )
                );

            // Two resistances: the liquid side of every model enhanced
            // on its own k_L, then the series
            const volScalarField KSeries
            (
                massTransferTwo.K(airMass, waterMass, kField, EOwn)
            );

            const volScalarField KSeriesEnhanced
            (
                massTransferTwo.K
                (
                    airMass, waterMass, kField, *model, vReaction
                )
            );

            // The segregated interface, on its constant k_L of 1e-4 m/s
            const volScalarField KSegregated
            (
                massTransferSegregated.K(airMass, waterMass)
            );

            const volScalarField KSegregatedEnhanced
            (
                massTransferSegregated.K
                (
                    airMass, waterMass, kField, *model, vReaction
                )
            );

            forAll(blendStates, celli)
            {
                seriesError =
                    max
                    (
                        seriesError,
                        mag(KSeriesEnhanced[celli] - KSeries[celli])
                       /max(mag(KSeries[celli]), VSMALL)
                    );

                segregatedError =
                    max
                    (
                        segregatedError,
                        mag
                        (
                            KSegregatedEnhanced[celli]
                          - model->E(vR/1e-4)*KSegregated[celli]
                        )
                       /max(mag(KSegregatedEnhanced[celli]), VSMALL)
                    );
            }
        }

        Info<< "    largest relative error of the enhanced blend "
            << blendError << ", in series with the gas side " << seriesError
            << ", of the segregated interface " << segregatedError
            << "; one factor for the whole blend differs by up to "
            << oneFactorGap << endl;

        check
        (
            blendError < 1e-12,
            "in a blend every model is enhanced on its own k_L"
        );

        check
        (
            oneFactorGap > 0.1,
            "which the states tell from one factor for the whole blend"
        );

        check
        (
            seriesError < 1e-12 && segregatedError < 1e-12,
            "so are the liquid side of two resistances and the segregated "
            "interface"
        );
    }

    Info<< nl << "The turbulent dispersion of Burns" << endl;

    {
        // The water turbulent, its turbulent viscosity a field of its own
        tmp<volScalarField> nutW(field("nut.water", dimViscosity));
        nutW.ref() = dimensionedScalar(dimViscosity, 2e-4);

        interfacialTransfer::phaseState turbulentWater
        (
            "water", alphaWater(), alphaWater(), dW(), UWater(), rhoW(), nuW(),
            dimensionedScalar(dimless, residualWater), 1
        );

        turbulentWater.setTurbulentViscosity(nutW());

        IStringStream burnsStream
        (
            "turbulentDispersion ((air in water) "
            "{ type Burns; Ctd 1.5; Sct 0.9; residualAlpha 0.02; });"
        );

        dictionary burnsProperties(phaseProperties);
        burnsProperties.merge(dictionary(burnsStream));

        const interfacialTransfer::blendedTurbulentDispersion dispersionOfBurns
        (
            burnsProperties,
            "turbulentDispersion",
            phaseNames
        );

        const vector Uw(0.01, 0.2, 0);

        const List<cellState> states
        ({
            {0.1, 0.05, 1e-3, Uw + vector(0, 0.1, 0), Uw},
            {0.1, 0.05, 1e-2, Uw + vector(0, 0.5, 0), Uw},
            {0.2, 0.1, 5e-3, Uw + vector(0.05, 0.18, 0), Uw},
            {0.4, 0.2, 4e-3, Uw + vector(0, 0.3, 0.02), Uw},
            {0.8, 0.3, 4e-3, Uw + vector(0, 0.3, 0.02), Uw},
            {0.9, 1e-5, 2e-3, Uw + vector(0.01, 0.25, 0), Uw}
        });

        setState(states);

        const volScalarField K(dispersionOfBurns.K(air, turbulentWater));

        scalar largest = 0;

        forAll(states, celli)
        {
            const cellState& s = states[celli];
            const scalar alphaWater = 1 - s.alphaAir;

            const scalar expected =
                (1 - f1(s.alphaAir))
               *1.5*airInWater(s)*2e-4/0.9
               *(1/max(s.alphaAir, 0.02) + 1/max(alphaWater, 0.02));

            largest =
                max
                (
                    largest,
                    mag(K[celli] - expected)/max(mag(expected), VSMALL)
                );
        }

        Info<< "    largest relative error " << largest << endl;

        check
        (
            largest < 1e-12,
            "the dispersion of Burns is Ctd K_drag nut/Sct (1/alpha_d + "
            "1/alpha_c) on the drag of the pair, the fractions floored at "
            "its residualAlpha, blended"
        );
    }

    Info<< nl << "The pseudo-turbulence of Subramaniam" << endl;

    {
        IStringStream subramaniamStream
        (
            "pseudoTurbulence ((air in water) "
            "{ type Subramaniam; maxRe 100; });"
        );

        dictionary subramaniamProperties(phaseProperties);
        subramaniamProperties.merge(dictionary(subramaniamStream));

        const interfacialTransfer::blendedPseudoTurbulence pseudoTurbulence
        (
            subramaniamProperties,
            "pseudoTurbulence",
            phaseNames
        );

        check
        (
            pseudoTurbulence.phase1Dispersed()
         && !pseudoTurbulence.phase2Dispersed()
         && !pseudoTurbulence.continuousGiven(),
            "the model of the air in the water alone is given"
        );

        const interfacialTransfer::pseudoTurbulenceModel& model =
            pseudoTurbulence.model1In2();

        // The molecular diffusivity of the scalar carried by the water, at
        // the Prandtl number of the simulations the fits come from
        const scalar Pr = 0.7;
        tmp<volScalarField> alphaMol(field("alphaMol.water", dimViscosity));
        alphaMol.ref() = dimensionedScalar(dimViscosity, nuWater/Pr);

        const vector Uw(0.01, 0.2, 0);

        // Re_m = 100 at a tenth of air in the first cell, the point of
        // figure 1 of Peng et al.; Re_m = 500, beyond the range of the fit
        // and before its turnover, in the second; the slip oblique to the axes in the third and fourth;
        // no slip, and the air continuous in the last two
        const scalar W100 = 100*nuWater/(0.9*1e-3);

        const List<cellState> states
        ({
            {0.1, 0.05, 1e-3, Uw + vector(0, W100, 0), Uw},
            {0.1, 0.05, 1e-2, Uw + vector(0, 0.5*W100, 0), Uw},
            {0.2, 0.1, 5e-3, Uw + vector(0.05, 0.18, 0), Uw},
            {0.4, 0.2, 4e-3, Uw + vector(0, 0.3, 0.02), Uw},
            {0.3, 0.1, 2e-3, Uw, Uw},
            {0.9, 1e-5, 2e-3, Uw + vector(0.01, 0.25, 0), Uw}
        });

        setState(states);

        const interfacialTransfer::orderedPair pair(air, water);

        const volScalarField k(model.k(pair));
        const volSymmTensorField R(model.K(pair));
        const volSymmTensorField alphaPT(model.alphaPT(pair, alphaMol()));
        const volScalarField share(pseudoTurbulence.share1In2(air, water));

        // The formulas, on the state of a cell
        auto closures = [&]
        (
            const cellState& s,
            scalar& kExpected,
            scalar& bPar,
            scalar& alphaPar,
            scalar& alphaPerp,
            const bool capped = true
        )
        {
            const scalar epsS = s.alphaAir;
            const scalar epsG = 1 - epsS;
            const vector W = s.UNode - s.UWater;
            const scalar E = 0.5*magSqr(W);
            const scalar ReFree = epsG*s.dNode*mag(W)/nuWater;
            const scalar nodeShare =
                min(s.alphaNode/max(s.alphaAir, residualAir), 1.0);

            kExpected =
                nodeShare*E
               *(2*epsS + 2.5*epsS*pow3(epsG)*Foam::exp(-epsS*Foam::sqrt(ReFree)));

            auto b = [&](const scalar Re)
            {
                return
                    0.523/(1 + 0.305*Foam::exp(-0.114*Re))
                   *Foam::exp(-3.511*epsS/(1 + 1.801*Foam::exp(-0.005*Re)));
            };

            bPar = b(ReFree);

            // The diffusivity within the range of the fit, in the Reynolds
            // number and in the fraction
            const scalar Re = capped ? min(ReFree, 100.0) : ReFree;
            const scalar eS = min(epsS, 0.5);
            const scalar eG = 1 - eS;

            const scalar Nu =
                (-0.46 + 1.77*eG + 0.69*sqr(eG))/pow3(eG)
              + (1.37 - 2.4*eG + 1.2*sqr(eG))*Foam::pow(Re, 0.7)*Foam::cbrt(Pr);

            const scalar theta =
                1 - 1.6*eS*eG - 3*eS*pow4(eG)*Foam::exp(-Foam::pow(Re, 0.4)*eS);

            alphaPar =
                eS > 0
              ? nodeShare*(nuWater/Pr)
               *1.4*Re*(Re + 1.4)*Pr
               *(
                    eG*(-5.11*eS + 10.1*sqr(eS) - 10.85*pow3(eS))
                  + 1 - Foam::exp(-10.96*eS)
                )
               *Foam::exp(-0.002089*Re)
               /(
                    3*constant::mathematical::pi*sqr(eG)*Nu
                   *(1.17*eS - 0.2021*Foam::sqrt(eS) + 0.08568*Foam::pow025(eS))
                   *theta
                )
              : 0;

            const scalar bCapped =
                0.523/(1 + 0.305*Foam::exp(-0.114*Re))
               *Foam::exp(-3.511*eS/(1 + 1.801*Foam::exp(-0.005*Re)));
            alphaPerp = alphaPar*(1 - 1.5*bCapped)/(1 + 3*bCapped);
        };

        scalar kError = 0;
        scalar tensorError = 0;
        scalar alphaError = 0;
        scalar zeroError = 0;
        scalar rotationError = 0;
        scalar blendError = 0;

        forAll(states, celli)
        {
            const cellState& s = states[celli];
            const vector W = s.UNode - s.UWater;

            scalar kExpected, bPar, alphaPar, alphaPerp;
            closures(s, kExpected, bPar, alphaPar, alphaPerp);

            kError =
                max(kError, mag(k[celli] - kExpected)/max(kExpected, VSMALL));

            if (mag(W) > 0 && kExpected > 0)
            {
                // Along the slip and across it
                const vector w = W/mag(W);
                vector t = w ^ vector(0.3, -0.7, 0.2);
                t /= mag(t);

                const scalar RPar = 2*(bPar + 1.0/3.0)*kExpected;
                const scalar RPerp = 2*(-0.5*bPar + 1.0/3.0)*kExpected;

                tensorError =
                    max
                    (
                        tensorError,
                        max
                        (
                            mag((R[celli] & w) - RPar*w),
                            mag((R[celli] & t) - RPerp*t)
                        )/RPar
                    );

                tensorError =
                    max
                    (
                        tensorError,
                        mag(tr(R[celli]) - 2*kExpected)/(2*kExpected)
                    );

                alphaError =
                    max
                    (
                        alphaError,
                        max
                        (
                            mag((alphaPT[celli] & w) - alphaPar*w),
                            mag((alphaPT[celli] & t) - alphaPerp*t)
                        )/alphaPar
                    );

                // The rotation of the diagonal tensor by the frame of
                // Peng et al., e1 along the slip and the other two by
                // Gram-Schmidt from the axes it is least aligned with
                const label largest = findMax(cmptMag(w));
                vector u2 = vector::zero;
                vector u3 = vector::zero;
                u2.component((largest + 1) % 3) = 1;
                u3.component((largest + 2) % 3) = 1;
                u2 -= (u2 & w)*w;
                u2 /= mag(u2);
                u3 -= (u3 & w)*w + (u3 & u2)*u2;
                u3 /= mag(u3);

                const tensor Q(w, u2, u3);
                const tensor RRotated
                (
                    Q.T() & tensor(RPar, 0, 0, 0, RPerp, 0, 0, 0, RPerp) & Q
                );

                rotationError =
                    max
                    (
                        rotationError,
                        mag(tensor(R[celli]) - RRotated)/RPar
                    );
            }
            else
            {
                zeroError =
                    max
                    (
                        zeroError,
                        max
                        (
                            max(mag(k[celli]), mag(R[celli])),
                            mag(alphaPT[celli])
                        )
                    );
            }

            blendError =
                max(blendError, mag(share[celli] - (1 - f1(s.alphaAir))));
        }

        // The point of figure 1 of Peng et al., (1 - eps_s) alpha_par/alpha
        // at Re_m 100 and eps_s 0.1, read from the figure as 560
        const scalar figure =
            0.9*(alphaPT[0] & vector(0, 1, 0) & vector(0, 1, 0))
           /(nuWater/Pr)/min(states[0].alphaNode/states[0].alphaAir, 1.0);

        // Beyond the range of the fit the diffusivity is held at its edge
        // and the energy is not
        scalar kFree, bFree, alphaFree, alphaPerpFree;
        closures(states[1], kFree, bFree, alphaFree, alphaPerpFree, false);
        scalar kEdge, bEdge, alphaEdge, alphaPerpEdge;
        closures(states[1], kEdge, bEdge, alphaEdge, alphaPerpEdge, true);

        const vector e2(0, 1, 0);
        const scalar alphaBeyond = alphaPT[1] & e2 & e2;

        Info<< "    largest relative error of the energy " << kError
            << ", of the stress along and across the slip " << tensorError
            << ", of the diffusivity " << alphaError
            << ", against the rotated diagonal tensor " << rotationError
            << "; " << zeroError << " where nothing slips; "
            << figure << " at the point of the figure; beyond the range "
            << "the diffusivity is " << alphaBeyond/alphaEdge
            << " of the edge of the fit and " << alphaBeyond/alphaFree
            << " of the fit extrapolated, the energy " << k[1]/kFree
            << " of the fit" << endl;

        check
        (
            kError < 1e-12,
            "the pseudo-turbulent energy is E (2 eps_s + 2.5 eps_s eps_g^3 "
            "exp(-eps_s Re_m^1/2)) by the share of the node"
        );

        check
        (
            tensorError < 1e-12,
            "the stress is 2 (b + I/3) k with b_par along the slip and "
            "-b_par/2 across it, its trace 2k"
        );

        check
        (
            rotationError < 1e-12,
            "the stress is the diagonal tensor rotated into the frame of "
            "the slip"
        );

        check
        (
            alphaError < 1e-12,
            "the diffusivity is the fit of Sun et al. along the slip and "
            "(3 b_perp + 1)/(3 b_par + 1) of it across"
        );

        check
        (
            mag(figure - 560) < 0.03*560,
            "the diffusivity at Re_m 100 and a tenth of air reproduces the "
            "figure of Peng et al."
        );

        check
        (
            zeroError == 0,
            "nothing where nothing slips"
        );

        check
        (
            mag(alphaBeyond - alphaEdge) < 1e-12*alphaEdge
         && alphaBeyond < alphaFree
         && mag(k[1] - kFree) < 1e-12*kFree,
            "beyond the range of the fit the diffusivity is held at its "
            "edge and the energy is not"
        );

        check
        (
            blendError < 1e-12,
            "the share of the model of the air in the water is 1 - f1"
        );
    }

    Info<< nl << "The closures of the boiling at a wall" << endl;

    {
        auto relative = [](const scalar a, const scalar b)
        {
            return mag(a - b)/max(mag(b), VSMALL);
        };

        // Water and steam at 4.5 MPa, saturated at 530.6 K
        const scalar Tsat = 530.589;
        const scalar rhoL = 787.6;
        const scalar rhoV = 22.70;
        const scalar sigmaW = 0.02429;
        const scalar L = 1.6759e6;
        const scalar g = 9.81;

        dictionary siteDict;
        siteDict.add("type", "LemmertChawla");

        dictionary diameterDict;
        diameterDict.add("type", "TolubinskiKostanchuk");

        dictionary frequencyDict;
        frequencyDict.add("type", "Cole");

        autoPtr<interfacialTransfer::nucleationSiteDensityModel> sites
        (
            interfacialTransfer::nucleationSiteDensityModel::New(siteDict)
        );

        autoPtr<interfacialTransfer::departureDiameterModel> diameter
        (
            interfacialTransfer::departureDiameterModel::New(diameterDict)
        );

        autoPtr<interfacialTransfer::departureFrequencyModel> frequency
        (
            interfacialTransfer::departureFrequencyModel::New(frequencyDict)
        );

        // Seven kelvins of superheat, twenty of subcooling
        const scalar N = sites->N(Tsat + 7, Tsat, rhoL, rhoV, sigmaW, L);
        const scalar NExpected = 9.922e5*Foam::pow(0.7, 1.805);
        const scalar NBelow = sites->N(Tsat - 1, Tsat, rhoL, rhoV, sigmaW, L);

        const scalar d = diameter->d(Tsat, Tsat - 20, rhoL, rhoV, sigmaW, g);
        const scalar dExpected = 6e-4*Foam::exp(-20.0/45.0);
        const scalar dHot = diameter->d(Tsat, Tsat + 50, rhoL, rhoV, sigmaW, g);

        const scalar f = frequency->f(d, rhoL, rhoV, sigmaW, g);
        const scalar fExpected = Foam::sqrt(4*g*(rhoL - rhoV)/(3*d*rhoL));

        Info<< "    " << N << " sites/m^2 at 7 K of superheat (" << NExpected
            << "), " << NBelow << " below saturation; departure at " << d
            << " m for 20 K of subcooling (" << dExpected << "), " << dHot
            << " m where the liquid is superheated; " << f
            << " Hz (" << fExpected << ")" << endl;

        check
        (
            relative(N, NExpected) < 1e-12 && NBelow == 0
         && mag(N - 5.2e5) < 0.1e5,
            "the sites of Lemmert and Chawla, 9.922e5 (dT/10)^1.805 per m^2, "
            "5.2e5 at 7 K of superheat and none below saturation"
        );

        check
        (
            relative(d, dExpected) < 1e-12 && dHot == 1.4e-3
         && mag(d - 3.85e-4) < 0.01e-3,
            "the departure diameter of Tolubinski and Kostanchuk, 0.6 mm "
            "exp(-dT/45), 0.385 mm at 20 K of subcooling, 1.4 mm at most"
        );

        check
        (
            relative(f, fExpected) < 1e-12 && mag(f - 181.6) < 1,
            "the departure frequency of Cole, sqrt(4 g (rho_L - rho_V)/(3 d "
            "rho_L)), 182 Hz at 4.5 MPa"
        );

        // The partition of the flux of the wall after Kurul and Podowski:
        // the liquid 20 K subcooled, kappa 0.62 W/m/K and Cp 4900 J/kg/K,
        // a wall cell of 0.26 mm (h_c = kappa/dx) carrying 570 kW/m^2
        dictionary partitionDict;
        partitionDict.add("type", "KurulPodowski");

        autoPtr<interfacialTransfer::heatFluxPartitionModel> partition
        (
            interfacialTransfer::heatFluxPartitionModel::New(partitionDict)
        );

        const scalar Tc = Tsat - 20;
        const scalar kappaL = 0.62;
        const scalar CpL = 4900;
        const scalar qw = 5.7e5;
        const scalar hc = kappaL/0.26e-3;
        const scalar Tconduction = Tc + qw/hc;

        const scalar Ja = rhoL*CpL*(Tsat - Tc)/(rhoV*L);
        const scalar Al = partition->influenceArea(Ja);
        const scalar AlExpected = 4.8*Foam::exp(-Ja/80);
        const scalar hq = partition->quenchingCoefficient(kappaL, rhoL, CpL, f);
        const scalar hqExpected =
            2*kappaL*f
           *Foam::sqrt
            (
                0.8/f/(constant::mathematical::pi*kappaL/(rhoL*CpL))
            );

        // No sites: the liquid heated alone, A_1 = 1
        const scalar residualSaturation =
            partition->residual
            (
                Tsat, 0, d, Al, hc, hq, Tc, rhoV, f, L, qw, 1, 0, 0
            );

        // At 7 K of superheat with the sites of Lemmert and Chawla
        const scalar area = constant::mathematical::pi*sqr(d)*N*Al/4;
        const scalar residualSuperheat =
            partition->residual
            (
                Tsat + 7, N, d, Al, hc, hq, Tc, rhoV, f, L, qw, 1, 0, 0
            );
        const scalar residualExpected =
            max(1 - min(area, 1.0), 1e-4)*hc*(Tsat + 7 - Tc)
          + min(area, 1.0)*hq*(Tsat + 7 - Tc)
          + min(area, 5.0)*d*rhoV*f*L/6
          - qw;

        const scalar A2e = partition->evaporationArea(N, d, Al);

        // The wall temperature: the root of the partition between
        // saturation and conduction
        const scalar Tw =
            partition->wallTemperature
            (
                sites(), Tsat, Tconduction, d, Al, hc, hq, Tc, rhoL, rhoV,
                sigmaW, f, L, qw, 1, 0, 0
            );
        const scalar residualRoot =
            partition->residual
            (
                Tw,
                sites->N(Tw, Tsat, rhoL, rhoV, sigmaW, L),
                d, Al, hc, hq, Tc, rhoV, f, L, qw, 1, 0, 0
            );

        // A dry wall: the flux convects to the vapour of the cell, 30 K
        // above saturation, at 2e4 W/m^2/K, and the wall sits where that
        // branch alone carries it; the no-boiling temperature given as
        // the upper end of the bracket is that root
        const scalar hG = 2e4;
        const scalar TG = Tsat + 30;
        const scalar TwDryExpected = TG + qw/hG;
        const scalar TwDry =
            partition->wallTemperature
            (
                sites(), Tsat, TwDryExpected, d, Al, hc, hq, Tc, rhoL, rhoV,
                sigmaW, f, L, qw, 0, hG, TG
            );

        // A wall the liquid wets by half, the vapour 2 K above
        // saturation: the two branches carry the flux together at the
        // root, the vapour's between nothing and the whole, and the wall
        // is hotter than when wet; with the vapour 30 K above saturation
        // and hotter than the root, the vapour's branch is negative, the
        // vapour heating the wall, and the liquid takes more than the flux
        const scalar fHalf = 0.5;
        const scalar TGHalf = Tsat + 2;
        const scalar TdryHalf =
            (qw + fHalf*hc*Tc + (1 - fHalf)*hG*TGHalf)
           /(fHalf*hc + (1 - fHalf)*hG);
        const scalar TwHalf =
            partition->wallTemperature
            (
                sites(), Tsat, TdryHalf, d, Al, hc, hq, Tc, rhoL, rhoV,
                sigmaW, f, L, qw, fHalf, hG, TGHalf
            );
        const scalar NHalf = sites->N(TwHalf, Tsat, rhoL, rhoV, sigmaW, L);
        const scalar residualHalf =
            partition->residual
            (
                TwHalf, NHalf, d, Al, hc, hq, Tc, rhoV, f, L, qw, fHalf, hG,
                TGHalf
            );
        const scalar qVapourHalf = (1 - fHalf)*hG*(TwHalf - TGHalf);
        const scalar TwHot =
            partition->wallTemperature
            (
                sites(), Tsat, TG + qw/hG, d, Al, hc, hq, Tc, rhoL, rhoV,
                sigmaW, f, L, qw, fHalf, hG, TG
            );
        const scalar qVapourHot = (1 - fHalf)*hG*(TwHot - TG);
        const scalar qLiquidHalf =
            fHalf
           *(
                partition->residual
                (
                    TwHalf, NHalf, d, Al, hc, hq, Tc, rhoV, f, L, 0, 1, 0, 0
                )
            );

        Info<< "    A_l " << Al << " (" << AlExpected << "), h_q " << hq
            << " W/m^2/K (" << hqExpected << "), the partition less the flux "
            << residualSaturation << " W/m^2 at saturation without sites and "
            << residualSuperheat << " (" << residualExpected
            << ") at 7 K of superheat, A_2e " << A2e << " (" << min(area, 5.0)
            << "); the wall at " << Tw << " K, " << Tw - Tsat
            << " K above saturation, where the partition is " << residualRoot
            << " W/m^2 of " << qw << nl
            << "    dry, the vapour at " << TG << " K: the wall at " << TwDry
            << " K (" << TwDryExpected << "); wet by half: the wall at "
            << TwHalf << " K, the vapour taking " << qVapourHalf
            << " W/m^2 and the liquid " << qLiquidHalf << " of " << qw
            << ", the partition " << residualHalf << "; the vapour at "
            << TG << " K: the wall at " << TwHot << " K, the vapour giving "
            << -qVapourHot << " W/m^2" << endl;

        check
        (
            relative(Al, AlExpected) < 1e-12
         && relative(hq, hqExpected) < 1e-12,
            "the share of the wall a bubble influences, 4.8 exp(-Ja/80), and "
            "the quenching coefficient of Del Valle and Kenning, 2 kappa f "
            "sqrt(0.8/f/(pi a))"
        );

        check
        (
            relative(residualSaturation, hc*(Tsat - Tc) - qw) < 1e-12
         && relative(residualSuperheat, residualExpected) < 1e-12
         && relative(A2e, min(area, 5.0)) < 1e-12,
            "the partition of Kurul and Podowski less the flux: conduction "
            "alone at saturation without sites, A_1 h_c dT + A_2 h_q dT + "
            "A_2e d rho_v f L/6 - q_w with the sites, A_2e = min(pi d^2 N "
            "A_l/4, 5)"
        );

        check
        (
            Tw > Tsat && Tw < Tconduction
         && mag(residualRoot) < 1e-6*qw,
            "the wall temperature between saturation and conduction at "
            "which the partition carries the flux, to 1e-6 of it"
        );
        check
        (
            relative(TwDry, TwDryExpected) < 1e-7
         && TwHalf > Tw && mag(residualHalf) < 1e-6*qw
         && qVapourHalf > 0 && qVapourHalf < qw
         && relative(qVapourHalf + qLiquidHalf, qw) < 1e-6
         && TwHot < TG && qVapourHot < 0,
            "a dry wall sits where its convection to the vapour carries the "
            "flux, T_G + q/h_G; a wall wet by half is hotter than a wet one "
            "and its two branches carry the flux together; a vapour hotter "
            "than the wall heats it"
        );
    }
    Info<< nl;

    if (nFailed)
    {
        Info<< nFailed << " of " << nTested << " checks FAILED" << nl << endl;
        return 1;
    }

    Info<< "All " << nTested << " checks passed" << nl << endl;

    return 0;
}


// ************************************************************************* //
