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
    Test-LiquidEnergy

Description
    Checks the energy equation of the liquid of kineticBubbleFoam on a
    uniform periodic line of cells, where every term has a closed form. The
    energy of the thermo is the internal energy (caseE) or the enthalpy
    (caseH); the liquid fills a uniform volume fraction alpha, 0.5 in the
    cases, and its density and heat capacity are constant.

    - Conduction: a cosine of the temperature of wavenumber k is an
      eigenmode of the discrete Laplacian of the line, of eigenvalue
      \f[
          \lambda = \frac{4 D}{\Delta x^2} \sin^2 \frac{k \Delta x}{2},
      \f]
      with D the effective thermal diffusivity of the thermo divided by the
      density. Every step of the implicit Euler scheme divides its amplitude
      by 1 + dt lambda; the amplitude after twenty steps must agree to a
      relative 1e-10.
    - Heat: a uniform heat Q per unit volume of the mixture raises the mean
      temperature by Q dt/(alpha rho Cpv) every step; the rise over twenty
      steps must agree to a relative 1e-10.
    - Kinetic energy: a uniform velocity U given to the liquid at rest
      lowers the mean energy by |U|^2/2.
    - Pressure work: the pressure raised by dp, the density by a given
      1e-6 dp (a compressibility of 1e-6 1/Pa) and the volume fraction
      lowered so that the mass is kept, raise an enthalpy by dp/rho_1 and an
      internal energy by p_1 (1/rho_0 - 1/rho_1), indices 0 and 1 for the
      start and the end of the step.

    The changes of the mean energy must agree to 1e-11 times the largest
    energy, the round-off of the difference of two energies of some
    thousands of J/kg; the work of the compression is of order 1e-3 J/kg.

    Run from caseE or caseH.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "continuousPhase.H"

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

    rhoThermo& thermo = liquid.thermo();
    volScalarField& he = thermo.he();
    volScalarField& T = thermo.T();
    volScalarField& p = thermo.p();

    const bool internalEnergy = he.member() == "e";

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

    // The line: uniform cells along x, periodic
    const label nCells = mesh.nCells();
    const scalar length =
        gMax(mesh.points().component(vector::X)())
      - gMin(mesh.points().component(vector::X)());
    const scalar dx = length/scalar(nCells);
    const scalar x0 = gMin(mesh.points().component(vector::X)());
    const scalar k = constant::mathematical::twoPi/length;

    const scalar alpha = liquid[0];

    Info<< nl << "The liquid carries its "
        << (internalEnergy ? "internal energy" : "enthalpy") << " over "
        << nCells << " cells of " << dx << " m, at a volume fraction of "
        << alpha << endl;

    // The amplitude of the cosine and the mean of a field over the line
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

    // A cosine of the temperature over a uniform one
    const scalar T0 = 300;
    const scalar A = 5;

    forAll(T, celli)
    {
        T[celli] = T0 + A*Foam::cos(k*(mesh.C()[celli].x() - x0));
    }

    T.correctBoundaryConditions();
    he = thermo.he(p, T);
    he.correctBoundaryConditions();
    thermo.correct();

    // The properties of the thermo, constant here
    const scalar rho = thermo.rho()()[0];
    const scalar Cpv = thermo.Cpv()()[0];
    const scalar D =
        thermo.alphaEff(volScalarField::New("alphat", mesh,
            dimensionedScalar(dimDensity*dimViscosity, 0)))()[0]/rho;

    const scalar dt = runTime.deltaTValue();
    const scalar lambda = 4*D/sqr(dx)*sqr(Foam::sin(0.5*k*dx));

    Info<< "    rho " << rho << " kg/m^3, Cpv " << Cpv << " J/kg/K, "
        << "diffusivity " << D << " m^2/s" << endl;


    Info<< nl << "Conduction and a uniform heat" << endl;

    {
        const label nSteps = 20;
        const scalar Q0 = 1e4;

        volScalarField Q
        (
            IOobject("Q", runTime.timeName(), mesh),
            mesh,
            dimensionedScalar(dimPower/dimVolume, Q0)
        );

        const scalar a0 = amplitude(T.primitiveField());

        for (label stepi = 0; stepi < nSteps; stepi++)
        {
            runTime++;
            liquid.solveEnergy(Q);
        }

        const scalar aExpected = a0/Foam::pow(1 + dt*lambda, nSteps);
        const scalar meanExpected = T0 + nSteps*Q0*dt/(alpha*rho*Cpv);

        const scalar aError =
            mag(amplitude(T.primitiveField()) - aExpected)/aExpected;

        const scalar meanError =
            mag(mean(T.primitiveField()) - meanExpected)
           /(meanExpected - T0);

        Info<< "    the amplitude of the cosine falls from " << a0 << " to "
            << amplitude(T.primitiveField()) << " K, expected " << aExpected
            << ", relative error " << aError << nl
            << "    the mean temperature rises to " << mean(T.primitiveField())
            << " K, relative error of the rise " << meanError << endl;

        check
        (
            aError < 1e-10,
            "the cosine decays as the mode of the discrete Laplacian it is"
        );

        check
        (
            meanError < 1e-10,
            "the heat raises the mean temperature by Q dt/(alpha rho Cpv) "
            "every step"
        );
    }

    // The round-off of a change of the mean energy, relative to the energy
    // itself: the work of the compression is a thousandth of a J/kg
    auto roundOff = [&]()
    {
        return 1e-11*gMax(mag(he.primitiveField()));
    };

    volScalarField Q0
    (
        IOobject("Q0", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(dimPower/dimVolume, 0)
    );


    Info<< nl << "The kinetic energy of a uniform velocity" << endl;

    {
        const vector U1(2, 0, 0);

        const scalar heBefore = mean(he.primitiveField());

        liquid.U() == dimensionedVector(dimVelocity, U1);
        liquid.phi() == fvc::flux(liquid.U());
        liquid.correctFluxes();

        runTime++;
        liquid.solveEnergy(Q0);

        const scalar change = mean(he.primitiveField()) - heBefore;
        const scalar expected = -0.5*magSqr(U1);

        Info<< "    the mean energy changes by " << change << " J/kg, "
            << "expected " << expected << endl;

        check
        (
            mag(change - expected) < roundOff(),
            "the kinetic energy the liquid is given is taken from its energy"
        );
    }


    Info<< nl << "The work of the pressure" << endl;

    {
        const scalar dp = 1e4;

        // The density of the liquid is constant, so its rise with the
        // pressure is imposed: a compressibility of 1e-6 1/Pa
        const scalar drho = 1e-6*dp;

        const scalar heBefore = mean(he.primitiveField());
        const scalar rho0 = thermo.rho()()[0];

        // Within the step the pressure is raised and the density follows
        // it, as the pressure equation of the solver leaves them
        runTime++;

        p == p + dimensionedScalar(dimPressure, dp);
        thermo.correctRho
        (
            volScalarField::New
            (
                "deltaRho",
                mesh,
                dimensionedScalar(dimDensity, drho)
            )
        );

        const scalar rho1 = thermo.rho()()[0];
        const scalar p1 = p[0];

        // The liquid keeps its mass as it is compressed: its volume
        // fraction falls by rho0/rho1, as the pressure equation of the
        // solver leaves it for the conservative energy equation
        liquid == liquid*dimensionedScalar(dimless, rho0/rho1);
        liquid.correctFluxes();

        liquid.solveEnergy(Q0);

        const scalar change = mean(he.primitiveField()) - heBefore;

        // The pressure work of an enthalpy, alpha dp/dt, is taken with the
        // fraction of the end of the step: over the step the enthalpy rises
        // by dp/rho1
        const scalar expected =
            internalEnergy
          ? p1*(1/rho0 - 1/rho1)
          : dp/rho1;

        Info<< "    the density rises from " << rho0 << " to " << rho1
            << "; the mean energy changes by " << change << " J/kg, "
            << "expected " << expected << endl;

        check
        (
            mag(change - expected) < roundOff(),
            internalEnergy
          ? "an internal energy rises by the work of the compression"
          : "an enthalpy rises by dp/rho at the density it is compressed to"
        );
    }

    Info<< nl << nTested - nFailed << " of " << nTested << " checks passed"
        << nl << endl;

    return nFailed ? 1 : 0;
}


// ************************************************************************* //
