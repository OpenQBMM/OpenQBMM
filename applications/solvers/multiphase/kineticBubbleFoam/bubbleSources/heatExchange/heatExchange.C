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

#include "heatExchange.H"
#include "bubbleSystem.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::heatExchange::heatExchange(bubbleSystem& fluid)
:
    fluid_(fluid),
    heatTransfer_(fluid, "heatTransfer", fluid.phaseNames())
{
    if (fluid.bubbles().energy())
    {
        // The bubbles carry their enthalpy, and the energy of the two phases
        // is solved with the heat they exchange
        Info<< "Heat exchange: " << fluid.bubbles().name() << " and "
            << fluid.liquid().name() << nl << endl;

        if (!heatTransfer_.active())
        {
            WarningInFunction
                << "No model of heat transfer is given: the bubbles exchange "
                << "no heat with the liquid." << nl << endl;
        }
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField> Foam::heatExchange::solve
(
    const stepState& state,
    const volScalarField& H,
    PtrList<volScalarField>& keptShares
)
{
    const fvMesh& mesh = fluid_.mesh();
    const Time& runTime = mesh.time();
    continuousPhase& liquid = fluid_.liquid();
    dispersedPhase& bubbles = fluid_.bubbles();

    volScalarField KeffSum
    (
        IOobject("KeffSum", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(interfacialTransfer::heatTransferModel::dimK, 0)
    );

    volScalarField KeffTSum
    (
        IOobject("KeffTSum", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(dimPower/dimVolume, 0)
    );

    forAll(state.Keffs, nodei)
    {
        KeffSum += state.Keffs[nodei];
        KeffTSum += state.Keffs[nodei]*bubbles.T(nodei);
    }

    // The share of the difference to the liquid's temperature every node
    // relaxes by, on the nodes that exchange
    const PtrList<volScalarField> shares
    (
        bubbles.heatExchangeShares(state.Keffs)
    );

    // What every node keeps of a heat dH_i given it before the exchange:
    // the liquid's equation takes the exchange implicitly, so of that heat
    // s_i dH_i reaches it, raising the temperature it ends at by
    // s_i dH_i/(C_L + dt sum_j Keff_j) in the cell (Keff_j dt = s_j C_j),
    // and the node, relaxing by s_i towards that temperature, keeps
    // (1 - s_i) dH_i of its own and s_i of what the liquid took back. The
    // inertia of the row of the cell in the liquid's equation is its mass,
    // or the residual fraction's below it, times Cpv; the transport of the
    // liquid's energy between cells within the solve is left out
    const scalar deltaT = runTime.deltaTValue();

    const scalarField CL
    (
        Foam::max
        (
            liquid.alphaRho().primitiveField(),
            liquid.residualAlpha().value()*liquid.rho().primitiveField()
        )
       *liquid.thermo().Cpv()().primitiveField()
    );

    const scalarField& KSum = KeffSum.primitiveField();

    keptShares.setSize(shares.size());

    forAll(shares, nodei)
    {
        keptShares.set
        (
            nodei,
            volScalarField::New
            (
                IOobject::groupName
                (
                    "heatExchangeKeptShare",
                    IOobject::groupName(bubbles.name(), Foam::name(nodei))
                ),
                mesh,
                dimensionedScalar(dimless, 1)
            )
        );

        const scalarField& s = shares[nodei].primitiveField();
        const scalarField& Keff = state.Keffs[nodei].primitiveField();
        scalarField& kept = keptShares[nodei].primitiveFieldRef();

        forAll(kept, celli)
        {
            const scalar inertia = CL[celli] + deltaT*KSum[celli];

            kept[celli] =
                1 - s[celli]
              + (
                    inertia > 0
                  ? s[celli]*deltaT*Keff[celli]/inertia
                  : s[celli]
                );
        }
    }

    liquid.solveEnergy(KeffSum, KeffTSum, H);

    return bubbles.exchangeHeat(shares, liquid.thermo().T());
}


// ************************************************************************* //
