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
    Test-LiquidReaction

Description
    Checks the chemistry of the liquid of kineticBubbleFoam on a
    periodic line of cells where nothing is transported, the liquid at a
    uniform volume fraction of 0.5. A solute A, of initial mass fraction
    Y_A(0), turns into B in water by the reaction A = B of the chemistry of
    OpenFOAM, at the constant rate k = 0.1 1/s, and releases the heat of
    formation of A, 1e5 J/kg. Over twenty steps:

    - The mean mass fraction of A follows Y_A(0) exp(-k t). The rates of the
      chemistry are per unit volume of the liquid, and the species
      equations must take them times its volume fraction.
    - B gains what A loses, Y_A + Y_B = Y_A(0), and the mass fractions sum
      to one, both to 1e-12.
    - The mean temperature rises by the heat released over the heat
      capacity, 1e5 (Y_A(0) - Y_A(t))/4180.

    The decay and the rise of the temperature must agree to a relative
    1e-7, a margin over the relative tolerance 1e-10 of the ODE solver of
    the chemistry.

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "continuousPhase.H"
#include "basicSpecieMixture.H"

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

    continuousPhase liquid(mesh, phaseProperties, "water");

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

    Info<< nl << "The chemistry of the liquid" << endl;

    check
    (
        liquid.species() && liquid.reacting(),
        "the liquid is a solution that reacts"
    );

    const basicSpecieMixture& composition = liquid.composition();
    const label A = composition.species().find("A");
    const label B = composition.species().find("B");

    const volScalarField& YA = composition.Y(A);
    const volScalarField& YB = composition.Y(B);
    const volScalarField& T = liquid.thermo().T();

    const scalar k = 0.1;
    const scalar Hf = 1e5;
    const scalar Cp = 4180;
    const scalar dt = runTime.deltaTValue();
    const label nSteps = 20;

    const scalar YA0 = YA[0];
    const scalar T0 = T[0];

    auto mean = [](const scalarField& f)
    {
        return sum(f)/scalar(f.size());
    };

    scalar decayError = 0;
    scalar sumError = 0;
    scalar heatError = 0;

    for (label stepi = 1; stepi <= nSteps; stepi++)
    {
        runTime++;

        liquid.solveSpecies();

        volScalarField zeroK
        (
            IOobject("zeroK", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(dimPower/dimVolume/dimTemperature, 0)
        );

        liquid.solveEnergy(zeroK, 0*zeroK*T);

        const scalar expected = YA0*Foam::exp(-k*stepi*dt);

        decayError =
            max(decayError, mag(mean(YA.primitiveField()) - expected)/expected);

        scalar sumY = 0;

        forAll(composition.Y(), j)
        {
            sumY += mean(composition.Y(j).primitiveField());
        }

        sumError =
            max
            (
                sumError,
                max
                (
                    mag(sumY - 1),
                    mag
                    (
                        mean(YA.primitiveField()) + mean(YB.primitiveField())
                      - YA0
                    )
                )
            );

        const scalar rise = Hf*(YA0 - mean(YA.primitiveField()))/Cp;

        heatError =
            max(heatError, mag(mean(T.primitiveField()) - T0 - rise)/rise);
    }

    Info<< "    over " << nSteps << " steps of " << dt << " s: largest "
        << "relative error of the decay of A " << decayError << ", of the "
        << "sums " << sumError << ", of the rise of the temperature "
        << heatError << "; at the end Y_A " << mean(YA.primitiveField())
        << ", T " << mean(T.primitiveField()) << " K" << endl;

    check
    (
        decayError < 1e-7,
        "the mass fraction of A decays as exp(-k t), the rates per unit "
        "volume of the liquid taken times its volume fraction"
    );

    check
    (
        sumError < 1e-12,
        "B gains what A loses, and the mass fractions sum to one"
    );

    check
    (
        heatError < 1e-7,
        "the temperature rises by the heat of the reaction over the heat "
        "capacity"
    );

    Info<< nl << nTested - nFailed << " of " << nTested << " checks passed"
        << nl << endl;

    return nFailed ? 1 : 0;
}


// ************************************************************************* //
