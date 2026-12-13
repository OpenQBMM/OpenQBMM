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
    Test-LiquidTurbulence

Description
    Checks the turbulence models of OpenFOAM run on the liquid phase of
    kineticBubbleFoam against the closed form of their equations. The
    flow is the uniform shear U = (S y, 0, 0), S = 2, in a cube open on
    every side: the fields of the model stay uniform, so that transport and
    diffusion vanish and only the local terms remain. The volume fraction
    of the liquid varies from 0.2 to 1 across the shear; it multiplies
    every term of the equations of the phase and must cancel from them.

    - RAS kEpsilon (caseRAS): from uniform k0 and epsilon0, one step of the
      implicit Euler scheme gives
      \f[
          \epsilon_1 = \frac{\epsilon_0 + \Delta t C_1 C_\mu k_0 S^2}
              {1 + \Delta t C_2 \epsilon_0/k_0},
          \qquad
          k_1 = \frac{k_0 + \Delta t \nu_{t,0} S^2}
              {1 + \Delta t \epsilon_1/k_0},
      \f]
      and nut = Cmu k^2/epsilon holds before and after the step. A second
      step with the liquid fraction set to zero in the upper half of the
      cube, as above the free surface of a column, must give the same
      formulas in every cell. The model runs on the fraction floored at
      residualAlpha, which cancels from the equations as any other; on the
      unfloored fraction the rows of the empty cells are 0 = 0 and the
      linear solver divides by zero.
    - LES Smagorinsky (caseLES): with the filter width Delta, deltaCoeff
      times the cube root of the cell volume,
      \f[
          k = \frac{C_k \Delta^2 S^2}{C_e},
          \qquad
          \nu_t = C_k \Delta \sqrt{k}.
      \f]
    - registration: the model is registered under the name of the phase,
      where the kernels of the population balance find it, with the same
      eddy viscosity.

    The errors are relative to the largest value of the field. The
    algebraic relations must hold to 1e-12, the round-off of their
    evaluation; the step of kEpsilon to 1e-10, the round-off of the
    assembly and of the linear solve, converged to 1e-15.

    Run from caseRAS or caseLES after blockMesh.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "continuousPhase.H"
#include "PhaseCompressibleTurbulenceModel.H"
#include "turbulenceModel.H"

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

    const word phaseName(phaseProperties.get<wordList>("phases")[1]);

    continuousPhase liquid(mesh, phaseProperties, phaseName);

    const IOdictionary turbulenceProperties
    (
        IOobject
        (
            IOobject::groupName(turbulenceModel::propertiesName, phaseName),
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            false
        )
    );

    const word simulationType
    (
        turbulenceProperties.get<word>("simulationType")
    );

    const dictionary& modelDict = turbulenceProperties.subDict(simulationType);
    const word modelName(modelDict.get<word>("model"));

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

    auto relative = [](const scalarField& a, const scalarField& b)
    {
        return gMax(mag(a - b))/max(gMax(mag(b)), VSMALL);
    };

    // The uniform shear, and the volume fraction across it
    const scalar S = 2;

    volVectorField& U = liquid.U();

    forAll(U, celli)
    {
        U[celli] = vector(S*mesh.C()[celli].y(), 0, 0);
    }

    forAll(U.boundaryField(), patchi)
    {
        const vectorField& Cf = mesh.Cf().boundaryField()[patchi];
        vectorField Ub(Cf.size());

        forAll(Ub, facei)
        {
            Ub[facei] = vector(S*Cf[facei].y(), 0, 0);
        }

        U.boundaryFieldRef()[patchi] == Ub;
    }

    volScalarField& alpha = liquid;

    forAll(alpha, celli)
    {
        alpha[celli] = 0.2 + 0.8*mesh.C()[celli].y();
    }

    forAll(alpha.boundaryField(), patchi)
    {
        alpha.boundaryFieldRef()[patchi] =
            alpha.boundaryField()[patchi].patchInternalField();
    }

    // The velocity is fixed on the patches, so the flux through them is
    // the flux of the shear. The mass of the liquid is set consistent with
    // its fraction, as the solver keeps it, before the fluxes are built:
    // the mass flux takes the mass of the start of the step
    liquid.alphaRho() = liquid*liquid.rho();
    {
        // The two streams of the liquid, equal inside one regime: the flux
        // of the velocity, from which the phase builds its fluxes
        const surfaceScalarField phiU(fvc::flux(U));
        liquid.setStreams(phiU, phiU);
    }

    PhaseCompressibleTurbulenceModel<continuousPhase>& turbulence =
        liquid.turbulence();

    turbulence.validate();

    Info<< nl << "The model" << endl;

    check
    (
        turbulence.type() == modelName,
        "the liquid runs the " + simulationType + " model " + modelName
    );

    check
    (
        mesh.foundObject<turbulenceModel>
        (
            IOobject::groupName(turbulenceModel::propertiesName, phaseName)
        )
     && relative
        (
            mesh.lookupObject<turbulenceModel>
            (
                IOobject::groupName
                (
                    turbulenceModel::propertiesName,
                    phaseName
                )
            ).nut()().primitiveField(),
            turbulence.nut()().primitiveField()
        ) == 0,
        "the kernels find the model under the name of the phase"
    );

    if (modelName == "kEpsilon")
    {
        const dictionary& coeffs = modelDict.subDict("kEpsilonCoeffs");
        const scalar Cmu = coeffs.get<scalar>("Cmu");
        const scalar C1 = coeffs.get<scalar>("C1");
        const scalar C2 = coeffs.get<scalar>("C2");

        const scalarField k0(turbulence.k()().primitiveField());
        const scalarField epsilon0(turbulence.epsilon()().primitiveField());
        const scalarField nut0(turbulence.nut()().primitiveField());

        Info<< nl << "The eddy viscosity of the fields read" << endl;

        const scalar errorNut0 = relative(nut0, Cmu*sqr(k0)/epsilon0);

        Info<< "    largest relative error " << errorNut0 << endl;

        check(errorNut0 < 1e-12, "nut = Cmu k^2/epsilon");

        runTime++;
        liquid.correctFluxes();
        turbulence.correct();

        const scalar dt = runTime.deltaTValue();

        const scalarField epsilon1
        (
            (epsilon0 + dt*C1*Cmu*k0*sqr(S))/(1 + dt*C2*epsilon0/k0)
        );

        const scalarField k1
        (
            (k0 + dt*nut0*sqr(S))/(1 + dt*epsilon1/k0)
        );

        Info<< nl << "One step in the uniform shear" << endl;

        const scalar errorEpsilon =
            relative(turbulence.epsilon()().primitiveField(), epsilon1);

        const scalar errorK = relative(turbulence.k()().primitiveField(), k1);

        const scalar errorNut1 =
            relative
            (
                turbulence.nut()().primitiveField(),
                Cmu*sqr(k1)/epsilon1
            );

        Info<< "    largest relative errors: epsilon " << errorEpsilon
            << ", k " << errorK << ", nut " << errorNut1 << endl;

        check(errorEpsilon < 1e-10, "epsilon of the implicit Euler step");
        check(errorK < 1e-10, "k of the implicit Euler step");
        check(errorNut1 < 1e-10, "nut from the new k and epsilon");

        // The liquid fraction set to zero in the upper half of the cube:
        // the model runs on the floored fraction, and the step is the same
        // in every cell
        Info<< nl << "A second step with the liquid absent from half the cube"
            << endl;

        forAll(alpha, celli)
        {
            if (mesh.C()[celli].y() > 0.5)
            {
                alpha[celli] = 0;
            }
        }

        forAll(alpha.boundaryField(), patchi)
        {
            alpha.boundaryFieldRef()[patchi] =
                alpha.boundaryField()[patchi].patchInternalField();
        }

        // The mass of the liquid consistent with its fraction: the mass
        // flux the model convects with is built from the mass of the start
        // of the step
        liquid.alphaRho() = liquid*liquid.rho();

        // The floored fraction is set before the step, so that the step
        // starts from it: a fraction that drops within the step concentrates
        // alpha k into what is left, as the equations of a phase do, and the
        // closed form above does not hold
        liquid.correctAlphaTurbulence();

        const scalarField nut1(turbulence.nut()().primitiveField());

        runTime++;
        liquid.correctFluxes();
        liquid.correctTurbulence();

        const scalarField epsilon2
        (
            (epsilon1 + dt*C1*Cmu*k1*sqr(S))/(1 + dt*C2*epsilon1/k1)
        );

        const scalarField k2
        (
            (k1 + dt*nut1*sqr(S))/(1 + dt*epsilon2/k1)
        );

        const scalar errorEpsilon2 =
            relative(turbulence.epsilon()().primitiveField(), epsilon2);

        const scalar errorK2 = relative(turbulence.k()().primitiveField(), k2);

        Info<< "    largest relative errors: epsilon " << errorEpsilon2
            << ", k " << errorK2 << endl;

        check
        (
            errorEpsilon2 < 1e-10,
            "epsilon of the step where the liquid is absent"
        );

        check(errorK2 < 1e-10, "k of the step where the liquid is absent");
    }
    else if (modelName == "Smagorinsky")
    {
        const dictionary& coeffs = modelDict.subDict("SmagorinskyCoeffs");
        const scalar Ck = coeffs.get<scalar>("Ck");
        const scalar Ce = coeffs.get<scalar>("Ce");
        const scalar deltaCoeff =
            modelDict.subDict("cubeRootVolCoeffs").get<scalar>("deltaCoeff");

        const scalarField Delta(deltaCoeff*cbrt(mesh.V().field()));
        const scalarField k(Ck*sqr(Delta)*sqr(S)/Ce);
        const scalarField nut(Ck*Delta*sqrt(k));

        runTime++;
        liquid.correctFluxes();
        turbulence.correct();

        Info<< nl << "The subgrid scales of the uniform shear" << endl;

        const scalar errorK = relative(turbulence.k()().primitiveField(), k);

        const scalar errorNut =
            relative(turbulence.nut()().primitiveField(), nut);

        Info<< "    largest relative errors: k " << errorK << ", nut "
            << errorNut << endl;

        check(errorK < 1e-12, "k = Ck Delta^2 S^2/Ce");
        check(errorNut < 1e-12, "nut = Ck Delta sqrt(k)");
    }
    else
    {
        check(false, "a model the test knows: kEpsilon or Smagorinsky");
    }

    Info<< nl << nTested - nFailed << " of " << nTested << " checks passed"
        << nl << endl;

    return nFailed ? 1 : 0;
}


// ************************************************************************* //
