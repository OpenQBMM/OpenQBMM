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
    Test-MultivariateScalarInflow

Description
    Transport of the moments of a size and a composition through an inlet and
    an outlet, with the first-order kinetic scheme and the conditional
    inversion, GQMOM in the composition.

    The population of a line of 32 cells is carried out at 1 m/s by another
    that enters. At a Courant number of 0.5 the change of every moment over
    the mesh is, at each step, what the inlet brings less what the outlet
    takes, to 1e-12, and every set is inverted, its moments reproduced to
    1e-10. The moments are then written, to compare a serial run with a
    parallel one. At a Courant number of one the population of the inlet
    fills the line in 32 steps, to 1e-12.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "quadratureApproximations.H"
#include "univariateMomentAdvection.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- Moment of two sizes, each with two compositions, that vary with s
scalar populationMoment(const labelList& order, const scalar s)
{
    const scalarList w({1e8*(1 + s), 5e7*(2 - s)});
    const scalarList L({1e-4*(1 + 0.2*s), 2.5e-4*(1 - 0.1*s)});
    const List<scalarList> p({{0.6, 0.4}, {0.35, 0.65}});
    const List<scalarList> x
    ({
        {0.15 + 0.1*s, 0.55 + 0.1*s},
        {0.25 + 0.05*s, 0.8 - 0.1*s}
    });

    scalar m = 0;

    forAll(w, i)
    {
        forAll(p[i], j)
        {
            m += w[i]*p[i][j]*pow(L[i], order[0])*pow(x[i][j], order[1]);
        }
    }

    return m;
}


void check(const string& name, const scalar error, const scalar tolerance)
{
    Info<< "  " << name.c_str() << ": error = " << error
        << ", tolerance = " << tolerance << endl;

    if (!(error <= tolerance))
    {
        FatalErrorInFunction
            << "Failed: " << name.c_str() << nl
            << exit(FatalError);
    }
}


//- Advance the moments, and return the largest error of their balance over
//  the mesh
scalar advance
(
    univariateMomentAdvection& advection,
    volScalarMomentFieldSet& moments,
    const surfaceScalarField& phi,
    const scalar dt
)
{
    const fvMesh& mesh = phi.mesh();

    advection.update();

    scalar e = 0;

    forAll(moments, mi)
    {
        volScalarField& m = moments[mi];

        scalar entering = 0;

        forAll(m.boundaryField(), patchi)
        {
            const fvPatchScalarField& mp = m.boundaryField()[patchi];

            if (!mp.coupled())
            {
                entering -= sum(phi.boundaryField()[patchi]*mp);
            }
        }

        reduce(entering, sumOp<scalar>());

        const scalar before = gSum(m.primitiveField()*mesh.V());

        m.primitiveFieldRef() -=
            dt*advection.divMoments()[mi].primitiveField();
        m.correctBoundaryConditions();

        const scalar after = gSum(m.primitiveField()*mesh.V());

        e = max(e, mag(after - before - dt*entering)/before);
    }

    return e;
}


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

    volScalarMomentFieldSet& moments = quadrature.moments();

    const label inleti = mesh.boundaryMesh().findPatchID("inlet");

    // The population of the line varies along it, and is nowhere that of the
    // inlet
    const scalar sInlet = 0.9;

    forAll(moments, mi)
    {
        const labelList& order = moments[mi].cmptOrders();

        forAll(moments[mi], celli)
        {
            const scalar s = 0.8*Foam::exp(-25*sqr(mesh.C()[celli].x() - 0.4));

            moments[mi][celli] = populationMoment(order, s);
        }

        fvPatchScalarField& inlet = moments[mi].boundaryFieldRef()[inleti];

        inlet == populationMoment(order, sInlet);

        moments[mi].correctBoundaryConditions();
    }

    quadrature.updateQuadrature();

    const surfaceScalarField phi
    (
        "phi",
        dimensionedVector("U", dimVelocity, vector(1, 0, 0)) & mesh.Sf()
    );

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

    Info<< nl << "Courant number of 0.5" << endl;

    scalar balance = 0;
    scalar reproduced = 0;

    while (runTime.loop())
    {
        balance = max
        (
            balance,
            advance(advection(), moments, phi, runTime.deltaTValue())
        );

        // The nodes of every cell against its moments
        PtrList<scalarField> transported(moments.size());

        forAll(moments, mi)
        {
            transported.set(mi, new scalarField(moments[mi].primitiveField()));
        }

        quadrature.updateQuadrature();

        forAll(moments, mi)
        {
            reproduced = max
            (
                reproduced,
                gMax
                (
                    mag(moments[mi].primitiveField() - transported[mi])
                   /transported[mi]
                )
            );

            moments[mi].primitiveFieldRef() = transported[mi];
            moments[mi].correctBoundaryConditions();
        }

        if (runTime.writeTime())
        {
            forAll(moments, mi)
            {
                moments[mi].write();
            }
        }
    }

    check("balance of the moments over the mesh", balance, 1e-12);
    check("moments of the nodes of a cell", reproduced, 1e-10);

    Info<< nl << "Courant number of one" << endl;

    for (label i = 0; i < 32; i++)
    {
        advance(advection(), moments, phi, 2*runTime.deltaTValue());
    }

    scalar filled = 0;

    forAll(moments, mi)
    {
        const scalar m = populationMoment(moments[mi].cmptOrders(), sInlet);

        filled = max(filled, gMax(mag(moments[mi].primitiveField() - m))/m);
    }

    check("population of the inlet in the whole line", filled, 1e-12);

    Info<< "\nEnd\n" << endl;

    return 0;
}


// ************************************************************************* //
