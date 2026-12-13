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

#include "boundedDiffusionGradient.H"
#include "fvMatrices.H"
#include "fvm.H"
#include "fvc.H"
#include "gaussLaplacianScheme.H"
#include "gaussGrad.H"
#include "uncorrectedSnGrad.H"

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace Foam
{

//- The factor of the correction flux A of every face, lambda, lowered
//  where the correction would bring into a cell more than its two-point
//  flux U does, or take more out of it. A flux is positive into the
//  owner of its face and out of its neighbour, as fvc::div takes it
static void limitCorrection
(
    const surfaceScalarField& A,
    const surfaceScalarField& U,
    surfaceScalarField& lambda
)
{
    const fvMesh& mesh = A.mesh();
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();

    // What the corrections bring into every cell and take out of it, and
    // the same of the two-point fluxes
    scalarField PIn(mesh.nCells(), Zero);
    scalarField POut(mesh.nCells(), Zero);
    scalarField QIn(mesh.nCells(), Zero);
    scalarField QOut(mesh.nCells(), Zero);

    forAll(own, facei)
    {
        const scalar a = A[facei];
        const scalar u = U[facei];

        PIn[own[facei]] += max(a, scalar(0));
        POut[own[facei]] += max(-a, scalar(0));
        PIn[nei[facei]] += max(-a, scalar(0));
        POut[nei[facei]] += max(a, scalar(0));

        QIn[own[facei]] += max(u, scalar(0));
        QOut[own[facei]] += max(-u, scalar(0));
        QIn[nei[facei]] += max(-u, scalar(0));
        QOut[nei[facei]] += max(u, scalar(0));
    }

    forAll(mesh.boundary(), patchi)
    {
        if (mesh.boundary()[patchi].coupled())
        {
            const labelUList& cells = mesh.boundary()[patchi].faceCells();
            const scalarField& Ap = A.boundaryField()[patchi];
            const scalarField& Up = U.boundaryField()[patchi];

            forAll(cells, i)
            {
                PIn[cells[i]] += max(Ap[i], scalar(0));
                POut[cells[i]] += max(-Ap[i], scalar(0));
                QIn[cells[i]] += max(Up[i], scalar(0));
                QOut[cells[i]] += max(-Up[i], scalar(0));
            }
        }
    }

    // The part of the correction every cell can take in, and give out, on
    // fields of the cells so that a coupled face reads its other side
    volScalarField RIn
    (
        IOobject("RIn", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimless, 1)
    );
    volScalarField ROut
    (
        IOobject("ROut", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimless, 1)
    );

    forAll(PIn, celli)
    {
        if (PIn[celli] > VSMALL)
        {
            RIn[celli] = min(scalar(1), QIn[celli]/PIn[celli]);
        }

        if (POut[celli] > VSMALL)
        {
            ROut[celli] = min(scalar(1), QOut[celli]/POut[celli]);
        }
    }

    RIn.correctBoundaryConditions();
    ROut.correctBoundaryConditions();

    forAll(own, facei)
    {
        const scalar l =
            A[facei] > 0
          ? min(RIn[own[facei]], ROut[nei[facei]])
          : min(ROut[own[facei]], RIn[nei[facei]]);

        lambda[facei] = min(lambda[facei], l);
    }

    forAll(mesh.boundary(), patchi)
    {
        if (mesh.boundary()[patchi].coupled())
        {
            const labelUList& cells = mesh.boundary()[patchi].faceCells();
            const scalarField& Ap = A.boundaryField()[patchi];
            const scalarField RInNei
            (
                RIn.boundaryField()[patchi].patchNeighbourField()
            );
            const scalarField ROutNei
            (
                ROut.boundaryField()[patchi].patchNeighbourField()
            );
            scalarField& lambdap = lambda.boundaryFieldRef()[patchi];

            forAll(cells, i)
            {
                const scalar l =
                    Ap[i] > 0
                  ? min(RIn[cells[i]], ROutNei[i])
                  : min(ROut[cells[i]], RInNei[i]);

                lambdap[i] = min(lambdap[i], l);
            }
        }
    }
}

} // End namespace Foam


// * * * * * * * * * * * * * * * Global Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::surfaceScalarField> Foam::boundedDiffusionGradient
(
    volScalarField& psi,
    const surfaceScalarField& Gamma,
    const dimensionedScalar& deltaT,
    const dictionary& solverDict,
    const label nCorrectors,
    const scalar tolerance
)
{
    const fvMesh& mesh = psi.mesh();

    const volScalarField psi0(psi.name() + "0", psi);
    const surfaceScalarField gammaMagSf("gammaMagSf", Gamma*mesh.magSf());

    // The matrix of the two-point flux, an M-matrix on any mesh
    const fvScalarMatrix twoPointEqn
    (
        fvm::Sp(1.0/deltaT, psi)
      - fv::gaussLaplacianScheme<scalar, scalar>::fvmLaplacianUncorrected
        (
            gammaMagSf,
            mesh.nonOrthDeltaCoeffs(),
            psi
        )
    );

    fvScalarMatrix(twoPointEqn == psi0/deltaT).solve(solverDict);

    const fv::uncorrectedSnGrad<scalar> twoPointSnGrad(mesh);

    // The non-orthogonal correction of the face gradient, times the area
    // of the face, on the gradient of the cells; nil on the boundary that
    // is not coupled
    const surfaceVectorField& k = mesh.nonOrthCorrectionVectors();
    const fv::gaussGrad<scalar> gradient(mesh);

    surfaceScalarField lambda
    (
        IOobject("lambda", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimless, 1)
    );

    tmp<surfaceScalarField> tcorrection;

    // No corrector where the correction is nil
    const bool orthogonal = nonOrthogonalCorrectionNil(mesh);

    label nCorr = 0;
    scalar change = 0;

    if (!orthogonal)
    {
        for (nCorr = 1; nCorr <= nCorrectors; nCorr++)
        {
            tcorrection =
                tmp<surfaceScalarField>::New
                (
                    "correction",
                    (
                        k
                      & linearInterpolate
                        (
                            gradient.calcGrad(psi, "grad(" + psi.name() + ')')
                        )
                    )*mesh.magSf()
                );

            const surfaceScalarField A("A", Gamma*tcorrection());
            const surfaceScalarField U
            (
                "U",
                gammaMagSf*twoPointSnGrad.snGrad(psi)
            );

            limitCorrection(A, U, lambda);

            const scalarField psiOld(psi.primitiveField());

            fvScalarMatrix
            (
                twoPointEqn == psi0/deltaT + fvc::div(lambda*A)
            ).solve(solverDict);

            change = gMax(mag(psi.primitiveField() - psiOld));

            if (change < tolerance)
            {
                break;
            }
        }

        // A warning where all nCorrectors are taken and the last change of
        // psi is not below the tolerance
        if (nCorr > nCorrectors && nCorrectors > 0)
        {
            WarningInFunction
                << psi.name() << ": correctors = " << nCorrectors
                << " not converged, last change = " << change
                << ", tolerance = " << tolerance << endl;
        }

        nCorr = min(nCorr, nCorrectors);
    }

    tmp<surfaceScalarField> tsnGrad
    (
        new surfaceScalarField
        (
            "snGrad(" + psi.name() + ')',
            twoPointSnGrad.snGrad(psi)*mesh.magSf()
        )
    );

    if (tcorrection.valid())
    {
        tsnGrad.ref() += lambda*tcorrection();

        // The faces whose correction is limited, of those that have one,
        // and how far the field leaves the range it started in, nil at
        // convergence
        const scalarField magCorrection(mag(tcorrection().primitiveField()));
        const scalar correctionMax = gMax(magCorrection);

        label nLimited = 0;
        label nFaces = 0;

        forAll(lambda, facei)
        {
            if (magCorrection[facei] > 1e-10*correctionMax)
            {
                nFaces++;

                if (lambda[facei] < 1 - SMALL)
                {
                    nLimited++;
                }
            }
        }

        reduce(nLimited, sumOp<label>());
        reduce(nFaces, sumOp<label>());

        Info<< psi.name() << ": correctors = " << nCorr
            << ", last change = " << change
            << ", limited face fraction = " << scalar(nLimited)/max(nFaces, 1)
            << ", below min = "
            << max
               (
                   gMin(psi0.primitiveField()) - gMin(psi.primitiveField()),
                   scalar(0)
               )
            << ", above max = "
            << max
               (
                   gMax(psi.primitiveField()) - gMax(psi0.primitiveField()),
                   scalar(0)
               )
            << endl;
    }

    return tsnGrad;
}


Foam::tmp<Foam::surfaceScalarField> Foam::limitedFaceGradient
(
    const volScalarField& psi,
    const surfaceScalarField& Gamma
)
{
    const fvMesh& mesh = psi.mesh();

    // The field without gradient on the boundary that is not coupled
    wordList patchTypes(mesh.boundary().size());

    forAll(patchTypes, patchi)
    {
        const word& type = mesh.boundaryMesh()[patchi].type();

        patchTypes[patchi] =
            polyPatch::constraintType(type)
          ? type
          : fvPatchFieldBase::zeroGradientType();
    }

    volScalarField psiInner
    (
        IOobject
        (
            psi.name() + "Inner",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(psi.dimensions(), 0),
        patchTypes
    );

    psiInner.primitiveFieldRef() = psi.primitiveField();
    psiInner.correctBoundaryConditions();

    tmp<surfaceScalarField> tsnGrad
    (
        new surfaceScalarField
        (
            "snGrad(" + psi.name() + ')',
            fv::uncorrectedSnGrad<scalar>(mesh).snGrad(psiInner)*mesh.magSf()
        )
    );

    if (!nonOrthogonalCorrectionNil(mesh))
    {
        const surfaceScalarField correction
        (
            "correction",
            (
                mesh.nonOrthCorrectionVectors()
              & linearInterpolate
                (
                    fv::gaussGrad<scalar>(mesh).calcGrad
                    (
                        psiInner,
                        "grad(" + psiInner.name() + ')'
                    )
                )
            )*mesh.magSf()
        );

        surfaceScalarField lambda
        (
            IOobject("lambda", mesh.time().timeName(), mesh),
            mesh,
            dimensionedScalar(dimless, 1)
        );

        limitCorrection
        (
            surfaceScalarField("A", Gamma*correction),
            surfaceScalarField("U", Gamma*tsnGrad()),
            lambda
        );

        tsnGrad.ref() += lambda*correction;
    }

    forAll(mesh.boundary(), patchi)
    {
        if (!mesh.boundary()[patchi].coupled())
        {
            tsnGrad.ref().boundaryFieldRef()[patchi] = Zero;
        }
    }

    return tsnGrad;
}


bool Foam::nonOrthogonalCorrectionNil(const fvMesh& mesh)
{
    return max(mag(mesh.nonOrthCorrectionVectors())).value() < 1e-12;
}


// ************************************************************************* //
