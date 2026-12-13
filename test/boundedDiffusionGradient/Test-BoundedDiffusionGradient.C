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
    Test-BoundedDiffusionGradient

Description
    Checks boundedDiffusionGradient, the face gradient of a backward-Euler
    step of diffusion that stays bounded on a mesh that is not orthogonal,
    and limitedFaceGradient, the limited face gradient of an explicit step.
    The mesh is the case's: a plane of parallelograms periodic in both
    directions, every face away from orthogonal by the angle of the case,
    or a slice of the O-grid of a cylinder between walls.

    - smooth (periodic meshes): a field of two Fourier modes after one step
      at a diffusion number above one, against the exact solution of the
      backward-Euler step, each mode divided by 1 + Gamma deltaT |k|^2. The
      largest error must be below maxError of the case, which falls with
      the cell size at close to second order, and on a sheared mesh below
      the error of the two-point flux, which does not fall with the cell
      size, divided by minGain.
    - flux: the field after the step equals the field before it plus
      deltaT times the divergence of the flux of the gradient returned, to
      1e-10, and its integral changes by less than 1e-12 of its value.
    - bounded: a block of 0.8 in a field of 0.2, with a diffusivity a
      hundred times larger in the block, stays within 0.2 and 0.8 to 1e-9
      after a step at a diffusion number of ten. Where the case sets
      correctedLeavesRange, the Laplacian with its non-orthogonal
      correction unlimited and converged goes more than 1e-5 below 0.2.
    - explicit: the same block under forty forward-Euler steps at a
      diffusion number of 0.05 on limitedFaceGradient stays within 0.2 and
      0.8 to 1e-12 and keeps its integral to 1e-12; where the case sets
      correctedLeavesRange, the corrected face gradient of the case goes
      more than 1e-5 below 0.2.
    - orthogonal: on an orthogonal mesh both gradients equal the face
      gradient of the field times the face area to 1e-10.

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "boundedDiffusionGradient.H"
#include "unitConversion.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const IOdictionary testProperties
    (
        IOobject
        (
            "testProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    // The angle of the faces from orthogonal on a periodic plane of
    // parallelograms of unit side, in degrees; the other meshes have no
    // exact solution
    const bool periodic(testProperties.get<bool>("periodic"));
    const scalar shear =
        periodic
      ? Foam::tan(degToRad(testProperties.get<scalar>("angle")))
      : 0;
    const bool orthogonal =
        max(mag(mesh.nonOrthCorrectionVectors())).value() < 1e-12;

    const label nCorrectors = 20;
    const scalar tolerance = 1e-6;

    dictionary solverDict;
    solverDict.add("solver", "PCG");
    solverDict.add("preconditioner", "DIC");
    solverDict.add("tolerance", 1e-13);
    solverDict.add("relTol", 0.0);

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

    // A field without gradient on the boundary that is not coupled
    wordList patchTypes(mesh.boundary().size());

    forAll(patchTypes, patchi)
    {
        const word& type = mesh.boundaryMesh()[patchi].type();

        patchTypes[patchi] =
            polyPatch::constraintType(type)
          ? type
          : fvPatchFieldBase::zeroGradientType();
    }

    auto newField = [&](const word& name, const dimensionSet& dims)
    {
        return
            tmp<volScalarField>::New
            (
                IOobject
                (
                    name,
                    runTime.timeName(),
                    mesh,
                    IOobject::NO_READ,
                    IOobject::NO_WRITE
                ),
                mesh,
                dimensionedScalar(dims, 0),
                patchTypes
            );
    };

    auto uncoupledNil = [&](surfaceScalarField& f)
    {
        forAll(mesh.boundary(), patchi)
        {
            if (!mesh.boundary()[patchi].coupled())
            {
                f.boundaryFieldRef()[patchi] = Zero;
            }
        }
    };

    auto integral = [&](const volScalarField& f)
    {
        return gSum(mesh.V().field()*f.primitiveField());
    };

    // What the gradient returned carries, against the change of the field
    auto fluxDefect = [&]
    (
        const volScalarField& psi,
        const volScalarField& psi0,
        const surfaceScalarField& Gamma,
        const surfaceScalarField& snGradMagSf,
        const dimensionedScalar& deltaT
    )
    {
        return
            gMax
            (
                mag
                (
                    psi.primitiveField() - psi0.primitiveField()
                  - (deltaT*fvc::div(Gamma*snGradMagSf))().primitiveField()
                )
            );
    };

    const volVectorField& C = mesh.C();
    const scalar pi = constant::mathematical::pi;


    if (periodic)
    {
        Info<< nl << "Smooth field" << endl;

        const dimensionedScalar deltaT(dimTime, 0.01);
        const dimensionedScalar Gamma0(dimArea/dimTime, 1);

        // Two modes of the periodic plane, whose periods are (1 0) and
        // (shear 1), and what a backward-Euler step leaves of each
        const vector k1(2*pi*vector(1, 1 - shear, 0));
        const vector k2(2*pi*vector(1, -1 - shear, 0));

        volScalarField psi(newField("psi", dimless));
        volScalarField exact(newField("exact", dimless));

        forAll(psi, celli)
        {
            const scalar s1 = Foam::sin((k1 & C[celli]) + 0.3);
            const scalar s2 = Foam::sin((k2 & C[celli]) + 0.3);

            psi[celli] = 0.5 + 0.15*(s1 + s2);
            exact[celli] =
                0.5
              + 0.15*s1/(1 + deltaT.value()*Gamma0.value()*magSqr(k1))
              + 0.15*s2/(1 + deltaT.value()*Gamma0.value()*magSqr(k2));
        }

        psi.correctBoundaryConditions();

        const volScalarField psi0("psi0", psi);

        surfaceScalarField Gamma
        (
            IOobject("Gamma", runTime.timeName(), mesh),
            mesh,
            Gamma0
        );
        uncoupledNil(Gamma);

        const surfaceScalarField snGradMagSf
        (
            boundedDiffusionGradient
            (
                psi,
                Gamma,
                deltaT,
                solverDict,
                nCorrectors,
                tolerance
            )
        );

        const scalar error =
            gMax(mag(psi.primitiveField() - exact.primitiveField()));

        volScalarField psiTwoPoint("psiTwoPoint", psi0);

        boundedDiffusionGradient
        (
            psiTwoPoint,
            Gamma,
            deltaT,
            solverDict,
            0,
            tolerance
        );

        const scalar errorTwoPoint =
            gMax(mag(psiTwoPoint.primitiveField() - exact.primitiveField()));

        Info<< "  error = " << error
            << ", error of the two-point flux = " << errorTwoPoint << endl;

        check
        (
            error < testProperties.get<scalar>("maxError"),
            "the largest error is under the bound of the case"
        );

        if (!orthogonal)
        {
            check
            (
                error
              < errorTwoPoint/testProperties.get<scalar>("minGain"),
                "the error is under that of the two-point flux by the "
                "factor of the case"
            );
        }

        const scalar defect =
            fluxDefect(psi, psi0, Gamma, snGradMagSf, deltaT);

        Info<< "  flux defect = " << defect << endl;

        check
        (
            defect < 1e-10,
            "the gradient returned carries the field to the one solved"
        );

        Info<< "  change of the integral = "
            << mag(integral(psi) - integral(psi0))/integral(psi0) << endl;

        check
        (
            mag(integral(psi) - integral(psi0)) < 1e-12*integral(psi0),
            "the integral of the field is conserved"
        );

        if (orthogonal)
        {
            check
            (
                gMax
                (
                    mag
                    (
                        snGradMagSf.primitiveField()
                      - (fvc::snGrad(psi)*mesh.magSf())().primitiveField()
                    )
                ) < 1e-10,
                "on an orthogonal mesh the gradient is the face gradient "
                "of the field"
            );
        }
    }


    {
        Info<< nl << "Block" << endl;

        // A block of 0.8 in 0.2: on the periodic plane the middle third
        // in each direction of the mesh, on the others a cylinder along
        // y of the centre and radius of the case; the diffusivity a
        // hundred times larger in it
        volScalarField psi(newField("psi", dimless));

        const vector blockCentre
        (
            testProperties.getOrDefault<vector>("blockCentre", Zero)
        );
        const scalar blockRadius
        (
            testProperties.getOrDefault<scalar>("blockRadius", 0)
        );

        forAll(psi, celli)
        {
            const vector& c = C[celli];

            const bool inside =
                periodic
              ? (
                    mag(c.x() - shear*c.y() - 0.5) < 1.0/6
                 && mag(c.y() - 0.5) < 1.0/6
                )
              : (
                    sqr(c.x() - blockCentre.x()) + sqr(c.z() - blockCentre.z())
                  < sqr(blockRadius)
                );

            psi[celli] = inside ? 0.8 : 0.2;
        }

        psi.correctBoundaryConditions();

        const volScalarField psi0("psi0", psi);

        volScalarField GammaCells(newField("GammaCells", dimArea/dimTime));
        GammaCells.primitiveFieldRef() =
            pow(scalar(100), (psi0.primitiveField() - 0.2)/0.6);
        GammaCells.correctBoundaryConditions();

        surfaceScalarField Gamma("Gamma", linearInterpolate(GammaCells));
        uncoupledNil(Gamma);

        // A diffusion number of 10 on the smallest distance of two cells
        const dimensionedScalar deltaT
        (
            dimTime,
            10/(100*sqr(max(mesh.nonOrthDeltaCoeffs()).value()))
        );

        const surfaceScalarField snGradMagSf
        (
            boundedDiffusionGradient
            (
                psi,
                Gamma,
                deltaT,
                solverDict,
                nCorrectors,
                tolerance
            )
        );

        const scalar below = 0.2 - gMin(psi.primitiveField());
        const scalar above = gMax(psi.primitiveField()) - 0.8;

        Info<< "  below 0.2 = " << below << ", above 0.8 = " << above
            << endl;

        check
        (
            below < 1e-9 && above < 1e-9,
            "the field stays within 0.2 and 0.8"
        );

        const scalar defect =
            fluxDefect(psi, psi0, Gamma, snGradMagSf, deltaT);

        Info<< "  flux defect = " << defect << endl;

        check
        (
            defect < 1e-10,
            "the gradient returned carries the field to the one solved"
        );

        Info<< "  change of the integral = "
            << mag(integral(psi) - integral(psi0))/integral(psi0) << endl;

        check
        (
            mag(integral(psi) - integral(psi0)) < 1e-12*integral(psi0),
            "the integral of the field is conserved"
        );

        // The same step with the Laplacian of the case, its correction
        // unlimited and converged
        volScalarField psiCorrected("psiCorrected", psi0);

        for (label corr = 0; corr < 100; corr++)
        {
            fvScalarMatrix psiEqn
            (
                fvm::Sp(1.0/deltaT, psiCorrected)
              - fvm::laplacian(Gamma, psiCorrected, "laplacian(corrected)")
             ==
                psi0/deltaT
            );

            psiEqn.solve(solverDict);
        }

        const scalar belowCorrected =
            0.2 - gMin(psiCorrected.primitiveField());

        Info<< "  correction unlimited: below 0.2 = " << belowCorrected
            << ", largest difference = "
            << gMax
               (
                   mag(psi.primitiveField() - psiCorrected.primitiveField())
               )
            << endl;

        if (testProperties.getOrDefault<bool>("correctedLeavesRange", false))
        {
            check
            (
                belowCorrected > 1e-5,
                "the Laplacian with its correction unlimited leaves the "
                "range"
            );
        }


        Info<< nl << "Block, explicit steps" << endl;

        // Forty forward-Euler steps of the same block on the limited
        // gradient of the field as it is, at a diffusion number of 0.05,
        // and on the face gradient of the case, corrected
        const dimensionedScalar deltaTExplicit(deltaT/200);

        volScalarField psiLimited("psiLimited", psi0);
        volScalarField psiCase("psiCase", psi0);

        scalar belowLimited = 0;
        scalar aboveLimited = 0;
        scalar belowCase = 0;

        for (label step = 0; step < 40; step++)
        {
            psiLimited +=
                deltaTExplicit
               *fvc::div(Gamma*limitedFaceGradient(psiLimited, Gamma));
            psiLimited.correctBoundaryConditions();

            psiCase +=
                deltaTExplicit
               *fvc::div(Gamma*fvc::snGrad(psiCase)*mesh.magSf());
            psiCase.correctBoundaryConditions();

            belowLimited =
                max(belowLimited, 0.2 - gMin(psiLimited.primitiveField()));
            aboveLimited =
                max(aboveLimited, gMax(psiLimited.primitiveField()) - 0.8);
            belowCase =
                max(belowCase, 0.2 - gMin(psiCase.primitiveField()));
        }

        Info<< "  below 0.2 = " << belowLimited << ", above 0.8 = "
            << aboveLimited << ", with the gradient of the case below 0.2 = "
            << belowCase << endl;

        check
        (
            belowLimited < 1e-12 && aboveLimited < 1e-12,
            "the field stays within 0.2 and 0.8 on the limited gradient"
        );

        check
        (
            mag(integral(psiLimited) - integral(psi0)) < 1e-12*integral(psi0),
            "the integral of the field is conserved"
        );

        if (testProperties.getOrDefault<bool>("correctedLeavesRange", false))
        {
            check
            (
                belowCase > 1e-5,
                "the corrected gradient of the case leaves the range"
            );
        }

        if (orthogonal)
        {
            check
            (
                gMax
                (
                    mag
                    (
                        limitedFaceGradient(psi0, Gamma)().primitiveField()
                      - (fvc::snGrad(psi0)*mesh.magSf())().primitiveField()
                    )
                ) < 1e-10,
                "on an orthogonal mesh the limited gradient is the face "
                "gradient of the field"
            );
        }
    }


    Info<< nl << nTested - nFailed << " of " << nTested << " checks passed"
        << nl << endl;

    return nFailed ? 1 : 0;
}


// ************************************************************************* //
