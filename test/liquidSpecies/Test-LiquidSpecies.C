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
    Test-LiquidSpecies

Description
    Checks the species equations of the liquid of kineticBubbleFoam,
    carbon dioxide dissolved in water, the inert species, on a uniform
    periodic line of cells with the liquid at a uniform volume fraction
    alpha, where every term has a closed form. M = alpha rho is the mass of
    the liquid per unit volume at the start of the step.

    - Diffusion: a cosine of the mass fraction of carbon dioxide of
      wavenumber k is an eigenmode of the discrete Laplacian of the line.
      Every step of the implicit Euler scheme divides its amplitude by
      \f[
          1 + \Delta t \frac{4 D}{\Delta x^2} \sin^2 \frac{k \Delta x}{2},
      \f]
      D = mu/(Sc rho) the molecular diffusivity. After twenty steps the
      amplitude must agree to a relative 1e-10, and the mean must stay to
      1e-12.
    - Uniform source: a mass S of carbon dioxide received per unit volume
      and time mixes into the liquid of the cell, the mean mass fraction
      becoming (M Y + S dt)/(M + S dt), to a relative 1e-12.
    - Relaxation: the source K (Y* - Y), implicit in the mass fraction,
      gives over a step
      \f[
          Y_1 = \frac{M Y_0/\Delta t + K Y^*}{M/\Delta t + K + \Gamma},
          \qquad \Gamma = K (Y^* - Y_1),
      \f]
      Gamma the mass received, which dilutes the solution; the fixed point
      is iterated to convergence and Y1 must agree to a relative 1e-12.
    - The mass fraction of the water is one minus that of the carbon
      dioxide, to 1e-15, after the diffusion and after the relaxation.

    The tolerances are the round-off of the solution of each step.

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

    Info<< nl << "The species of the liquid" << endl;

    check
    (
        liquid.species()
     && liquid.composition().species().size() == 2
     && liquid.composition().species()[liquid.inertIndex()] == "H2O",
        "the liquid is a solution of carbon dioxide in water, its solvent"
    );

    const basicSpecieMixture& composition = liquid.composition();
    const label CO2 = composition.species().find("CO2");
    const label H2O = liquid.inertIndex();

    volScalarField& Y =
        const_cast<basicSpecieMixture&>(composition).Y(CO2);

    const volScalarField& Ywater = composition.Y(H2O);

    // The line: uniform cells along x, periodic
    const label nCells = mesh.nCells();
    const scalar length =
        gMax(mesh.points().component(vector::X)())
      - gMin(mesh.points().component(vector::X)());
    const scalar dx = length/scalar(nCells);
    const scalar x0 = gMin(mesh.points().component(vector::X)());
    const scalar k = constant::mathematical::twoPi/length;

    const scalar alpha = liquid[0];
    const scalar rho = liquid.rho()[0];
    const scalar dt = runTime.deltaTValue();
    const scalar Sc = phaseProperties.subDict("water").get<scalar>("Sc");
    const scalar D = liquid.thermo().mu()()[0]/(Sc*rho);

    auto amplitude = [&](const scalarField& f)
    {
        scalar a = 0;

        forAll(f, celli)
        {
            a += f[celli]*Foam::cos(k*(mesh.C()[celli].x() - x0));
        }

        return 2*a/scalar(nCells);
    };

    auto mean = [&](const scalarField& f)
    {
        return sum(f)/scalar(nCells);
    };

    auto sumError = [&]()
    {
        return gMax(mag(Y.primitiveField() + Ywater.primitiveField() - 1));
    };

    Info<< "    " << nCells << " cells of " << dx << " m at a volume fraction "
        << "of " << alpha << "; rho " << rho << " kg/m^3, D " << D
        << " m^2/s" << endl;


    Info<< nl << "Diffusion" << endl;

    {
        const scalar Y0 = 1e-3;
        const scalar A = 5e-4;

        forAll(Y, celli)
        {
            Y[celli] = Y0 + A*Foam::cos(k*(mesh.C()[celli].x() - x0));
        }

        Y.correctBoundaryConditions();

        const label nSteps = 20;
        const scalar lambda = 4*D/sqr(dx)*sqr(Foam::sin(0.5*k*dx));
        const scalar a0 = amplitude(Y.primitiveField());

        for (label stepi = 0; stepi < nSteps; stepi++)
        {
            runTime++;
            liquid.solveSpecies();
        }

        const scalar aExpected = a0/Foam::pow(1 + dt*lambda, nSteps);
        const scalar aError =
            mag(amplitude(Y.primitiveField()) - aExpected)/aExpected;

        const scalar meanError = mag(mean(Y.primitiveField()) - Y0)/Y0;

        Info<< "    the amplitude of the cosine falls from " << a0 << " to "
            << amplitude(Y.primitiveField()) << ", expected " << aExpected
            << ", relative error " << aError << "; the mean moves by "
            << meanError << " of itself" << endl;

        check
        (
            aError < 1e-10 && meanError < 1e-12,
            "the cosine decays as the mode of the discrete Laplacian it is, "
            "on the molecular diffusivity, and the mean stays"
        );

        check
        (
            sumError() < 1e-15,
            "the water takes what the carbon dioxide leaves"
        );
    }

    PtrList<volScalarField> S(2);
    PtrList<volScalarField> K(2);

    auto setSources = [&](const scalar SCO2, const scalar KCO2)
    {
        forAll(S, j)
        {
            S.set
            (
                j,
                volScalarField::New
                (
                    "S",
                    mesh,
                    dimensionedScalar(dimDensity/dimTime, j == CO2 ? SCO2 : 0)
                )
            );

            K.set
            (
                j,
                volScalarField::New
                (
                    "K",
                    mesh,
                    dimensionedScalar(dimDensity/dimTime, j == CO2 ? KCO2 : 0)
                )
            );
        }
    };


    // The sources act on a uniform mass fraction, so that the mass
    // received dilutes every cell alike
    Y == dimensionedScalar(dimless, mean(Y.primitiveField()));
    const_cast<basicSpecieMixture&>(composition).Y(H2O) == 1 - Y;

    Info<< nl << "A uniform source" << endl;

    {
        const scalar S0 = 5e-3;
        const scalar Y0 = mean(Y.primitiveField());

        setSources(S0, 0);

        runTime++;
        liquid.solveSpecies(S, K);

        // The mass of the liquid at the start of the step
        const scalar mass = liquid.alphaRho().oldTime()[0];

        const scalar expected = (mass*Y0 + S0*dt)/(mass + S0*dt);

        const scalar error = mag(mean(Y.primitiveField()) - expected)/expected;

        Info<< "    the mean mass fraction rises from " << Y0 << " to "
            << mean(Y.primitiveField()) << ", expected " << expected
            << ", relative error " << error << endl;

        check
        (
            error < 1e-12,
            "the mass received is mixed into the liquid of the cell exactly"
        );
    }


    Info<< nl << "A relaxation, implicit in the mass fraction" << endl;

    {
        const scalar K0 = 2;
        const scalar Ystar = 3e-3;
        const scalar Y0 = mean(Y.primitiveField());

        // The mass received, K (Y* - Y): K Y* explicit, K Y implicit
        setSources(K0*Ystar, K0);

        runTime++;
        liquid.solveSpecies(S, K);

        // The mass received is that of the mass fraction the step ends
        // with, Gamma = K (Y* - Y1), which dilutes it: a fixed point in Y1
        const scalar mass = liquid.alphaRho().oldTime()[0];

        scalar expected = Y0;

        for (label iter = 0; iter < 50; iter++)
        {
            const scalar Gamma = K0*(Ystar - expected);

            expected = (mass*Y0/dt + K0*Ystar)/(mass/dt + K0 + Gamma);
        }

        const scalar error = mag(mean(Y.primitiveField()) - expected)/expected;

        Info<< "    the mean mass fraction goes from " << Y0 << " to "
            << mean(Y.primitiveField()) << " towards " << Ystar
            << ", expected " << expected << ", relative error " << error
            << endl;

        check
        (
            error < 1e-12,
            "the relaxation to an equilibrium mass fraction over a step is "
            "the one of its implicit form"
        );

        check
        (
            sumError() < 1e-15,
            "the mass fractions still sum to one"
        );
    }

    Info<< nl << nTested - nFailed << " of " << nTested << " checks passed"
        << nl << endl;

    return nFailed ? 1 : 0;
}


// ************************************************************************* //
