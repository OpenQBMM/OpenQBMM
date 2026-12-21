/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 OpenQBMM contributors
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
    Test-MultivariateScalarAdvection

Description
    Checks basicMultivariateFieldMomentInversion on volScalarMomentFieldSet
    and firstOrderKinetic advection on a periodic 1D mesh
    for a bivariate (L, x) scalar quadrature with supports (RPlus ZeroOne)
    inverted by the conditional inversion.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "quadratureApproximations.H"
#include "univariateMomentAdvection.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{

label nFailed = 0;

void check(const word& name, const bool ok, const string& detail = "")
{
    if (ok)
    {
        Info<< "    passed: " << name << nl;
    }
    else
    {
        nFailed++;
        Info<< "    FAILED: " << name << " " << detail.c_str() << nl;
    }
}


void setProfile(scalarQuadratureApproximation& quadrature)
{
    volScalarMomentFieldSet& moments = quadrature.moments();
    const label nCells = moments[0].size();
    const labelListList& orders = quadrature.momentOrders();

    for (label celli = 0; celli < nCells; celli++)
    {
        const scalar s = (scalar(celli) + 0.5)/scalar(nCells);
        const scalar bump = Foam::exp(-25.0*sqr(s - 0.35));

        const scalarList w({1.0e8*(1.0 + 0.8*bump), 5.0e7*(1.0 + 0.4*s)});
        const scalarList L({1.0e-4*(1.0 + 0.2*bump), 2.5e-4*(1.0 - 0.1*s)});
        const List<scalarList> p({{0.6, 0.4}, {0.35, 0.65}});
        const List<scalarList> x
        ({
            {0.15 + 0.1*bump, 0.55 + 0.1*s},
            {0.25 + 0.05*s, 0.8 - 0.1*bump}
        });

        forAll(orders, mi)
        {
            const labelList& ord = orders[mi];
            scalar m = 0.0;

            forAll(w, i)
            {
                scalar cond = 0.0;

                forAll(p[i], j)
                {
                    cond += p[i][j]*pow(x[i][j], ord[1]);
                }

                m += w[i]*pow(L[i], ord[0])*cond;
            }

            moments[mi][celli] = m;
        }
    }

    forAll(moments, mi)
    {
        moments[mi].correctBoundaryConditions();
    }

    quadrature.updateQuadrature();
}

} // End anonymous namespace


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    scalarQuadratureApproximation quadrature
    (
        "population",
        mesh,
        List<supportType>(2, supportType::RPlus)
    );

    // 1. Check per-coordinate supports propagated from the dictionary
    check
    (
        "momentSupports returns (RPlus ZeroOne)",
        quadrature.moments().supports().size() == 2
     && quadrature.moments().supports()[0] == supportType::RPlus
     && quadrature.moments().supports()[1] == supportType::ZeroOne
    );

    // 2. Check full-domain scalar inversion and local-failure recovery
    setProfile(quadrature);

    {
        volScalarMomentFieldSet& moments = quadrature.moments();
        const mappedPtrList<volScalarNode>& nodes = quadrature.nodes();

        const scalar savedW0 = nodes[0].weight()[0];
        const scalar savedM10 = moments({1, 0})[0];

        // Make cell 0 unrealizable on RPlus (negative first moment) and verify
        // local inversion returns false without modifying node weights when
        // non-fatal
        moments({1, 0})[0] = -1.0;

        const bool ok = quadrature.updateLocalQuadrature(0, true);

        check
        (
            "non-fatal local scalar inversion returns false on unrealizable cell",
            !ok && mag(nodes[0].weight()[0] - savedW0) == 0
        );

        moments({1, 0})[0] = savedM10;
        check
        (
            "local scalar inversion succeeds after restoring realizable moments",
            quadrature.updateLocalQuadrature(0, true)
        );
    }

    // 3. Construct firstOrderKinetic advection of the bivariate quadrature
    const label nCells = mesh.nCells();
    const scalar dx = 1.0/scalar(nCells);
    const scalar U0 = 1.0;

    volVectorField U
    (
        IOobject
        (
            "U",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedVector("U", dimVelocity, vector(U0, 0, 0))
    );

    surfaceScalarField phi("phi", fvc::flux(U));

    autoPtr<univariateMomentAdvection> advection
    (
        univariateMomentAdvection::New
        (
            quadrature.subDict("momentAdvection"),
            quadrature,
            phi,
            supportType::RPlus
        )
    );

    check
    (
        "realizableCo is at least 1",
        advection->realizableCo() >= 1.0
    );

    // Save initial profile and global integrals
    volScalarMomentFieldSet& moments = quadrature.moments();
    List<scalarField> initialMoments(moments.size());
    scalarList initialIntegrals(moments.size(), 0.0);

    forAll(moments, mi)
    {
        initialMoments[mi] = moments[mi].primitiveField();
        initialIntegrals[mi] = gSum(moments[mi].primitiveField()*mesh.V());
    }

    // 4. Advance one full period at Co = 1 (exact upwind shift)
    const scalar dt1 = dx/U0;
    scalar maxConservationErr = 0.0;

    for (label step = 0; step < nCells; step++)
    {
        advection->update();

        forAll(moments, mi)
        {
            moments[mi].primitiveFieldRef() -=
                dt1*advection->divMoments()[mi].primitiveField();
            moments[mi].correctBoundaryConditions();

            const scalar integral =
                gSum(moments[mi].primitiveField()*mesh.V());
            const scalar err =
                mag(integral - initialIntegrals[mi])
               /max(mag(initialIntegrals[mi]), SMALL);
            maxConservationErr = max(maxConservationErr, err);
        }
    }

    scalar maxShiftErr = 0.0;

    forAll(moments, mi)
    {
        const scalar scale = max(max(mag(initialMoments[mi])), SMALL);
        const scalar err =
            max(mag(moments[mi].primitiveField() - initialMoments[mi]))/scale;
        maxShiftErr = max(maxShiftErr, err);
    }

    check
    (
        "global moment conservation at Co=1 (<= 1e-12)",
        maxConservationErr <= 1e-12,
        "maxErr=" + Foam::name(maxConservationErr)
    );
    check
    (
        "exact periodic shift at Co=1 (<= 1e-12)",
        maxShiftErr <= 1e-12,
        "maxErr=" + Foam::name(maxShiftErr)
    );

    // 5. Advance half period at Co = 0.5 and verify conservation + realizability
    const scalar dtHalf = 0.5*dx/U0;
    maxConservationErr = 0.0;
    scalar maxReconstructionErr = 0.0;
    bool allRealizable = true;
    bool boundsOk = true;
    scalarList savedCellMoments(moments.size(), 0.0);

    for (label step = 0; step < nCells; step++)
    {
        advection->update();

        forAll(moments, mi)
        {
            moments[mi].primitiveFieldRef() -=
                dtHalf*advection->divMoments()[mi].primitiveField();
            moments[mi].correctBoundaryConditions();

            const scalar integral =
                gSum(moments[mi].primitiveField()*mesh.V());
            const scalar err =
                mag(integral - initialIntegrals[mi])
               /max(mag(initialIntegrals[mi]), SMALL);
            maxConservationErr = max(maxConservationErr, err);
        }

        for (label celli = 0; celli < nCells; celli++)
        {
            forAll(moments, mi)
            {
                savedCellMoments[mi] = moments[mi][celli];
            }

            if (!quadrature.updateLocalQuadrature(celli, false))
            {
                allRealizable = false;
            }
            else
            {
                forAll(moments, mi)
                {
                    const scalar relErr =
                        mag(moments[mi][celli] - savedCellMoments[mi])
                       /max(mag(savedCellMoments[mi]), SMALL);
                    maxReconstructionErr = max(maxReconstructionErr, relErr);
                }
            }

            forAll(moments, mi)
            {
                moments[mi][celli] = savedCellMoments[mi];
            }

            const mappedPtrList<volScalarNode>& nodes = quadrature.nodes();

            forAll(nodes, nodei)
            {
                if (nodes[nodei].weight()[celli] > SMALL)
                {
                    const scalar L = nodes[nodei].abscissae()[0][celli];
                    const scalar x = nodes[nodei].abscissae()[1][celli];

                    if (L < -SMALL || x < -SMALL || x > 1.0 + SMALL)
                    {
                        boundsOk = false;
                    }
                }
            }
        }

        forAll(moments, mi)
        {
            moments[mi].correctBoundaryConditions();
        }
    }

    check
    (
        "global moment conservation at Co=0.5 (<= 1e-12)",
        maxConservationErr <= 1e-12,
        "maxErr=" + Foam::name(maxConservationErr)
    );
    check("realizability preserved at Co=0.5", allRealizable);
    check
    (
        "local moment reconstruction preserved at Co=0.5 (<= 1e-10)",
        maxReconstructionErr <= 1e-10,
        "maxErr=" + Foam::name(maxReconstructionErr)
    );
    check("node abscissae stay in (RPlus, ZeroOne) at Co=0.5", boundsOk);

    if (nFailed > 0)
    {
        FatalErrorInFunction
            << nFailed << " check(s) failed." << exit(FatalError);
    }

    Info<< "\nEnd\n" << endl;

    return 0;
}


// ************************************************************************* //
