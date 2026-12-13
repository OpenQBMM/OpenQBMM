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
    Test-GaussianMoments

Description
    Checks the moments the gaussian model of generateMoments gives against
    those of the Gaussian distribution of velocity computed here by
    quadrature: with \f$ \Sigma = L L^T \f$,
    \f$ \mathbf{v} = \mathbf{U} + L \mathbf{z} \f$ and \f$ \mathbf{z} \f$
    standard normal, a tensor product of the Gauss-Hermite rule of five
    nodes, exact for the polynomials of degree nine in each component.

    - one component, isotropic: the moments of order zero to eight, the
      fourth \f$ m_0 (U^4 + 6 U^2 \Theta + 3 \Theta^2) \f$;
    - three components, isotropic, every moment up to order four, the
      covariances zero;
    - two components, a negative covariance given for the phase, every
      moment up to order five;
    - three components, a full covariance given for the phase, up to order
      four;
    - a region that gives Sigma in a phase that gives Theta, and one that
      gives Theta in a phase that gives Sigma: the region's covariance;
    - a patch that gives Sigma;
    - Theta = 0: the moments of particles all at U.

    And the refusals: a coordinate that is not a velocity, neither Sigma
    nor Theta given, a negative variance.

    The error of a moment is relative to
    \f$ m_0 \prod_j (|U_j| + \Sigma_{jj}^{1/2})^{k_j} \f$, to round-off.

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "momentGenerationModel.H"
#include "StringStream.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

label nChecks = 0;
label nFailed = 0;

void check(const string& name, const scalar error, const scalar tolerance)
{
    nChecks++;

    if (error <= tolerance)
    {
        Info<< "    passed: " << name.c_str() << " (" << error << ")" << nl;
    }
    else
    {
        nFailed++;
        Info<< "    FAILED: " << name.c_str() << " (" << error
            << ", tolerance " << tolerance << ")" << nl;
    }
}


//- Every order of d components up to a total order
labelListList ordersUpTo(const label d, const label total)
{
    DynamicList<labelList> orders;

    for (label k0 = 0; k0 <= total; k0++)
    {
        for (label k1 = 0; k1 <= (d > 1 ? total - k0 : 0); k1++)
        {
            for (label k2 = 0; k2 <= (d > 2 ? total - k0 - k1 : 0); k2++)
            {
                const labelList k({k0, k1, k2});
                orders.append(SubList<label>(k, d));
            }
        }
    }

    return labelListList(std::move(orders));
}


//- Moment of orders k of m0 N(U, Sigma) in d components, by the tensor
//  product of the Gauss-Hermite rule of five nodes on v = U + L z
scalar gaussHermiteMoment
(
    const labelList& k,
    const scalar m0,
    const vector& U,
    const symmTensor& Sigma
)
{
    const label d = k.size();
    const tensor S(Sigma);

    // Cholesky factor of the covariance of the d components
    tensor L(Zero);

    for (label i = 0; i < d; i++)
    {
        for (label j = 0; j <= i; j++)
        {
            scalar s = S(i, j);

            for (label m = 0; m < j; m++)
            {
                s -= L(i, m)*L(j, m);
            }

            L(i, j) = (i == j ? Foam::sqrt(s) : s/L(j, j));
        }
    }

    // Nodes of the probabilists' Hermite polynomial of degree five,
    // x^5 - 10 x^3 + 15 x, and their weights 5!/(25 He4(x)^2)
    const scalar a = Foam::sqrt(5 - Foam::sqrt(10.0));
    const scalar b = Foam::sqrt(5 + Foam::sqrt(10.0));
    const scalarList x({-b, -a, 0, a, b});
    scalarList w(5);

    forAll(x, i)
    {
        const scalar He4 = pow4(x[i]) - 6*sqr(x[i]) + 3;
        w[i] = 120.0/(25*sqr(He4));
    }

    const label n0 = 5;
    const label n1 = (d > 1 ? 5 : 1);
    const label n2 = (d > 2 ? 5 : 1);

    scalar M = 0;

    for (label i0 = 0; i0 < n0; i0++)
    {
        for (label i1 = 0; i1 < n1; i1++)
        {
            for (label i2 = 0; i2 < n2; i2++)
            {
                const vector z(x[i0], x[i1], x[i2]);
                const scalar wz =
                    w[i0]*(d > 1 ? w[i1] : 1)*(d > 2 ? w[i2] : 1);

                scalar p = wz;

                for (label j = 0; j < d; j++)
                {
                    scalar v = U[j];

                    for (label m = 0; m <= j; m++)
                    {
                        v += L(j, m)*z[m];
                    }

                    p *= pow(v, k[j]);
                }

                M += p;
            }
        }
    }

    return m0*M;
}


//- Largest error of the moments of a generator at the given points, each
//  relative to its scale
scalar momentError
(
    const momentGenerationModel& generator,
    const labelListList& orders,
    const scalar m0,
    const vector& U,
    const symmTensor& Sigma
)
{
    const tensor S(Sigma);
    scalar err = 0;

    for (const labelList& k : orders)
    {
        const scalar expected = gaussHermiteMoment(k, m0, U, Sigma);

        scalar scale = m0;

        forAll(k, j)
        {
            scale *= pow(mag(U[j]) + Foam::sqrt(S(j, j)), k[j]);
        }

        for (const scalar m : generator.moments()(k))
        {
            if (!std::isfinite(m))
            {
                return GREAT;
            }

            err = max(err, mag(m - expected)/max(scale, VSMALL));
        }
    }

    return err;
}


autoPtr<momentGenerationModel> newGenerator
(
    const fvMesh& mesh,
    const string& phase,
    const labelListList& orders
)
{
    IStringStream stream
    (
        "type gaussian;"
        "weightDimension [0 0 0 0 0 0 0];"
        "abscissaDimension [0 1 -1 0 0 0 0];"
      + phase
    );

    const dictionary dict(stream);

    return momentGenerationModel::New(mesh, dict, "particles", orders, 27);
}


dictionary entries(const string& text)
{
    return dictionary(IStringStream(text)());
}


//- Whether constructing a generator and updating its moments stops with
//  an error whose message holds a text
bool refused
(
    const fvMesh& mesh,
    const string& phase,
    const string& internal,
    const labelListList& orders,
    const string& text
)
{
    const bool throwing = FatalError.throwing(true);
    const bool throwingIO = FatalIOError.throwing(true);

    bool found = false;

    try
    {
        autoPtr<momentGenerationModel> generator
        (
            newGenerator(mesh, phase, orders)
        );

        generator->updateMoments(entries(internal));
    }
    catch (const Foam::error& err)
    {
        found = (err.message().find(text) != std::string::npos);

        Info<< "    stopped with: " << err.message().c_str() << nl;
    }

    FatalError.throwing(throwing);
    FatalIOError.throwing(throwingIO);

    return found;
}


int main(int argc, char *argv[])
{
    argList::noParallel();

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const scalar tolerance = 1e-12;

    // * * * * * * * * * * * * The quadrature of reference * * * * * * * * * //

    Info<< nl << "Gauss-Hermite rule of reference" << nl;
    {
        const symmTensor I1(1, 0, 0, 0, 0, 0);

        check
        (
            "standard normal, moments 0 to 8",
            max
            (
                max
                (
                    mag(gaussHermiteMoment({0}, 1, Zero, I1) - 1),
                    mag(gaussHermiteMoment({2}, 1, Zero, I1) - 1)
                ),
                max
                (
                    mag(gaussHermiteMoment({4}, 1, Zero, I1) - 3),
                    max
                    (
                        mag(gaussHermiteMoment({6}, 1, Zero, I1) - 15),
                        mag(gaussHermiteMoment({8}, 1, Zero, I1) - 105)/105
                    )
                )
            ),
            tolerance
        );
    }

    // * * * * * * * * * * * * * * * One component  * * * * * * * * * * * * //

    Info<< nl << "One component, isotropic" << nl;
    {
        const labelListList orders(ordersUpTo(1, 8));

        autoPtr<momentGenerationModel> generator
        (
            newGenerator(mesh, "Theta 2;", orders)
        );

        generator->updateMoments
        (
            entries("m0 uniform 0.3; U uniform (1.5 0 0);")
        );

        const symmTensor Sigma(2, 0, 0, 0, 0, 0);

        check
        (
            "moments 0 to 8",
            momentError(generator(), orders, 0.3, vector(1.5, 0, 0), Sigma),
            tolerance
        );

        const scalar M4 = 0.3*(pow4(1.5) + 6*sqr(1.5)*2 + 3*sqr(2.0));

        check
        (
            "moment 4, m0 (U^4 + 6 U^2 Theta + 3 Theta^2)",
            mag(generator->moments()(4)[0] - M4)/M4,
            tolerance
        );
    }

    // * * * * * * * * * * * * Three components, Theta  * * * * * * * * * * //

    Info<< nl << "Three components, isotropic" << nl;
    {
        const labelListList orders(ordersUpTo(3, 4));

        autoPtr<momentGenerationModel> generator
        (
            newGenerator(mesh, "Theta 0.5;", orders)
        );

        generator->updateMoments
        (
            entries("m0 uniform 0.025; U uniform (1 2 3);")
        );

        check
        (
            "every moment to order 4",
            momentError
            (
                generator(),
                orders,
                0.025,
                vector(1, 2, 3),
                symmTensor(0.5, 0, 0, 0.5, 0, 0.5)
            ),
            tolerance
        );

        check
        (
            "moment 1_1_0, m0 Ux Uy",
            mag(generator->moments()(1, 1, 0)[0] - 0.025*2)/0.05,
            tolerance
        );
    }

    // * * * * * * * * * Two components, negative covariance  * * * * * * * //

    Info<< nl << "Two components, a negative covariance" << nl;
    {
        const labelListList orders(ordersUpTo(2, 5));

        autoPtr<momentGenerationModel> generator
        (
            newGenerator(mesh, "Sigma (1 -0.3 0 0.5 0 0);", orders)
        );

        generator->updateMoments
        (
            entries("m0 uniform 0.1; U uniform (1 -2 0);")
        );

        check
        (
            "every moment to order 5",
            momentError
            (
                generator(),
                orders,
                0.1,
                vector(1, -2, 0),
                symmTensor(1, -0.3, 0, 0.5, 0, 0)
            ),
            tolerance
        );
    }

    // * * * * * * * * * * Three components, full covariance  * * * * * * * //

    const symmTensor Sigma3(1, 0.2, -0.1, 0.8, 0.3, 0.6);
    const vector U3(1, 2, 3);

    Info<< nl << "Three components, a full covariance" << nl;
    {
        const labelListList orders(ordersUpTo(3, 4));

        autoPtr<momentGenerationModel> generator
        (
            newGenerator(mesh, "Sigma (1 0.2 -0.1 0.8 0.3 0.6);", orders)
        );

        generator->updateMoments
        (
            entries("m0 uniform 0.025; U uniform (1 2 3);")
        );

        check
        (
            "every moment to order 4",
            momentError(generator(), orders, 0.025, U3, Sigma3),
            tolerance
        );

        check
        (
            "moment 1_0_0, m0 Ux",
            mag(generator->moments()(1, 0, 0)[0] - 0.025)/0.025,
            tolerance
        );
    }

    // * * * * * * * * * * * * * * * * Regions  * * * * * * * * * * * * * * //

    Info<< nl << "Regions" << nl;
    {
        const labelListList orders(ordersUpTo(3, 4));
        const labelList cells({1});

        autoPtr<momentGenerationModel> generator
        (
            newGenerator(mesh, "Theta 0.5;", orders)
        );

        generator->updateMoments
        (
            entries
            (
                "m0 uniform 0.025; U uniform (1 2 3);"
                "Sigma uniform (1 0.2 -0.1 0.8 0.3 0.6);"
            ),
            cells
        );

        check
        (
            "Sigma of a region, Theta of the phase",
            momentError(generator(), orders, 0.025, U3, Sigma3),
            tolerance
        );

        autoPtr<momentGenerationModel> generatorSigma
        (
            newGenerator(mesh, "Sigma (1 0.2 -0.1 0.8 0.3 0.6);", orders)
        );

        generatorSigma->updateMoments
        (
            entries("m0 uniform 0.025; U uniform (1 2 3); Theta uniform 0.4;"),
            cells
        );

        check
        (
            "Theta of a region, Sigma of the phase",
            momentError
            (
                generatorSigma(),
                orders,
                0.025,
                U3,
                symmTensor(0.4, 0, 0, 0.4, 0, 0.4)
            ),
            tolerance
        );
    }

    // * * * * * * * * * * * * * * * * * Patch  * * * * * * * * * * * * * * //

    Info<< nl << "Patch" << nl;
    {
        const labelListList orders(ordersUpTo(3, 4));

        autoPtr<momentGenerationModel> generator
        (
            newGenerator(mesh, "Theta 0.5;", orders)
        );

        generator->updateMoments
        (
            entries
            (
                "m0 uniform 0.025; U uniform (1 2 3);"
                "Sigma uniform (1 0.2 -0.1 0.8 0.3 0.6);"
            ),
            0
        );

        check
        (
            "Sigma of a patch, on its "
          + Foam::name(mesh.boundaryMesh()[0].size()) + " faces",
            momentError(generator(), orders, 0.025, U3, Sigma3),
            tolerance
        );
    }

    // * * * * * * * * * * * * * * * Theta = 0  * * * * * * * * * * * * * * //

    Info<< nl << "Theta = 0" << nl;
    {
        const labelListList orders(ordersUpTo(3, 4));

        autoPtr<momentGenerationModel> generator
        (
            newGenerator(mesh, "Theta 0;", orders)
        );

        generator->updateMoments
        (
            entries("m0 uniform 0.025; U uniform (1 2 3);")
        );

        scalar err = 0;

        for (const labelList& k : orders)
        {
            const scalar expected =
                0.025*pow(1.0, k[0])*pow(2.0, k[1])*pow(3.0, k[2]);

            err =
                max
                (
                    err,
                    mag(generator->moments()(k)[0] - expected)/expected
                );
        }

        check("the moments m0 Ux^i Uy^j Uz^k", err, tolerance);
    }

    // * * * * * * * * * * * * * * * * Refusals * * * * * * * * * * * * * * //

    Info<< nl << "Refusals" << nl;
    {
        const labelListList orders(ordersUpTo(3, 4));

        check
        (
            "a coordinate that is not a velocity",
            refused
            (
                mesh,
                "Theta 1; abscissaDimension0 [0 1 0 0 0 0 0];",
                "m0 uniform 0.1;",
                orders,
                "is not a velocity"
            ) ? 0 : 1,
            0
        );

        check
        (
            "neither Sigma nor Theta",
            refused
            (
                mesh,
                "",
                "m0 uniform 0.1;",
                orders,
                "Neither Sigma nor Theta"
            ) ? 0 : 1,
            0
        );

        check
        (
            "a negative variance",
            refused
            (
                mesh,
                "Sigma (1 0 0 -0.5 0 1);",
                "m0 uniform 0.1;",
                orders,
                "Negative variance"
            ) ? 0 : 1,
            0
        );
    }

    Info<< nl;

    if (nFailed)
    {
        Info<< nFailed << " of " << nChecks << " checks FAILED" << nl << endl;
        return 1;
    }

    Info<< "All " << nChecks << " checks passed" << nl << endl;

    return 0;
}


// ************************************************************************* //
