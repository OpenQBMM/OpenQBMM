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
    Test-AlphaAndDiameter

Description
    Checks the moments of order zero to three that the alphaAndDiameter
    model generates from the volume fraction and the diameter of each node,
    against the moments computed here from the nodes:

    \f[
        m_k = \sum_i w_i \xi_i^k
    \f]

    - mass-based, with the density given: hydrogen bubbles of 10 um at a
      volume fraction of 1e-3, whose mass, 4.7e-17 kg, lies below SMALL;
      the number density is alpha/(pi/6 d^3) and the moment of order one
      alpha rho, in the cells, on the patch, whose density is that of the
      cell next to it, and on a set of cells;
    - mass-based, two nodes with their shares scaled by their sum, and a
      node of zero diameter, whose weight is zero;
    - length-based, without a density or a thermophysical model in the
      case: the abscissa is the diameter, the weight alpha/(pi/6 d^3) and
      the moment of order three 6/pi times the volume fraction.

    The tolerances are round-off, relative to the moment.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "momentGenerationModel.H"
#include "StringStream.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

label nChecks = 0;
label nFailed = 0;

void check(const word& name, const scalar error, const scalar tolerance)
{
    nChecks++;

    if (error <= tolerance)
    {
        Info<< "    passed: " << name << " (" << error << ")" << nl;
    }
    else
    {
        nFailed++;
        Info<< "    FAILED: " << name << " (" << error << ", tolerance "
            << tolerance << ")" << nl;
    }
}


//- The largest relative difference of a field of moments from a value,
//  infinite where a moment is not finite
scalar relativeError(const scalarField& m, const scalar expected)
{
    scalar err = 0;

    forAll(m, i)
    {
        if (!std::isfinite(m[i]))
        {
            return GREAT;
        }

        err = max(err, mag(m[i] - expected)/max(mag(expected), VSMALL));
    }

    return err;
}


//- The moment of order k of nodes of weights w and abscissae xi
scalar nodeMoment
(
    const label k,
    const scalarList& w,
    const scalarList& xi
)
{
    scalar m = 0;

    forAll(w, i)
    {
        m += w[i]*pow(xi[i], k);
    }

    return m;
}


//- Checks the moments of order zero to three of a generator against those
//  of the nodes
void checkMoments
(
    const word& where,
    const momentGenerationModel& generator,
    const scalarList& w,
    const scalarList& xi,
    const scalar tolerance
)
{
    for (label k = 0; k < 4; k++)
    {
        check
        (
            where + ", moment " + Foam::name(k),
            relativeError
            (
                generator.moments()(labelList({k})),
                nodeMoment(k, w, xi)
            ),
            tolerance
        );
    }
}


autoPtr<momentGenerationModel> newGenerator
(
    const fvMesh& mesh,
    const string& text
)
{
    IStringStream stream(text);
    const dictionary dict(stream);

    const labelListList momentOrders({{0}, {1}, {2}, {3}});

    return momentGenerationModel::New(mesh, dict, "gas", momentOrders, 2);
}


int main(int argc, char *argv[])
{
    argList::noParallel();

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    const scalar pi = constant::mathematical::pi;
    const scalar tolerance = 1e-14;

    // * * * * * * * * * * * * * * Mass-based, rho given * * * * * * * * * * //

    Info<< nl << "Hydrogen bubbles of 10 um, mass-based" << nl;
    {
        const scalar rho = 0.0899;
        const scalar d = 1e-5;
        const scalar alpha = 1e-3;

        autoPtr<momentGenerationModel> generator
        (
            newGenerator
            (
                mesh,
                "type alphaAndDiameter;"
                "weightDimension [0 -3 0 0 0 0 0];"
                "abscissaDimension [1 0 0 0 0 0 0];"
                "rho uniform 0.0899;"
            )
        );

        const dictionary nodes
        (
            IStringStream("node0 { diameter uniform 1e-5; alpha uniform 1e-3; }")()
        );

        const scalar xi = pi/6*rho*pow3(d);
        const scalarList w({alpha/(pi/6*pow3(d)), 0});
        const scalarList x({xi, 0});

        Info<< "Mass of a bubble = " << xi << " kg, SMALL = " << SMALL
            << nl;

        generator->updateMoments(nodes);
        checkMoments("cells", generator(), w, x, tolerance);

        check
        (
            "cells, number density 1.90986e12",
            mag(generator->moments()(labelList({0}))[0] - 1.909859317e12)
           /1.909859317e12,
            1e-9
        );

        check
        (
            "cells, moment 1 is alpha rho",
            relativeError(generator->moments()(labelList({1})), alpha*rho),
            tolerance
        );

        generator->updateMoments(nodes, 0);
        checkMoments("patch", generator(), w, x, tolerance);

        generator->updateMoments(nodes, labelList({1}));
        checkMoments("set of cells", generator(), w, x, tolerance);
    }

    // * * * * * * * * * * * * Mass-based, two nodes  * * * * * * * * * * * //

    Info<< nl << "Two nodes scaled by the sum of their shares" << nl;
    {
        const scalar rho = 1000;

        autoPtr<momentGenerationModel> generator
        (
            newGenerator
            (
                mesh,
                "type alphaAndDiameter;"
                "weightDimension [0 -3 0 0 0 0 0];"
                "abscissaDimension [1 0 0 0 0 0 0];"
                "rho uniform 1000;"
                "scale on;"
            )
        );

        generator->updateMoments
        (
            dictionary
            (
                IStringStream
                (
                    "node0 { diameter uniform 1e-3; alpha uniform 2; }"
                    "node1 { diameter uniform 2e-3; alpha uniform 6; }"
                )()
            )
        );

        const scalarList d({1e-3, 2e-3});
        const scalarList share({0.25, 0.75});
        scalarList w(2), x(2);

        forAll(d, i)
        {
            x[i] = pi/6*rho*pow3(d[i]);
            w[i] = share[i]/(pi/6*pow3(d[i]));
        }

        checkMoments("two nodes", generator(), w, x, tolerance);

        check
        (
            "two nodes, moment 1 is rho",
            relativeError(generator->moments()(labelList({1})), rho),
            tolerance
        );

        Info<< nl << "A node of zero diameter" << nl;

        generator->updateMoments
        (
            dictionary
            (
                IStringStream
                (
                    "node0 { diameter uniform 1e-3; alpha uniform 0.5; }"
                    "node1 { diameter uniform 0; alpha uniform 0.5; }"
                )()
            )
        );

        const scalar x0 = pi/6*rho*pow3(1e-3);
        const scalarList wz({0.5/(pi/6*pow3(1e-3)), 0});
        const scalarList xz({x0, 0});

        checkMoments("zero diameter", generator(), wz, xz, tolerance);
    }

    // * * * * * * * * * * * * * * * Length-based  * * * * * * * * * * * * //

    Info<< nl << "Length-based, no density and no thermophysical model"
        << nl;
    {
        autoPtr<momentGenerationModel> generator
        (
            newGenerator
            (
                mesh,
                "type alphaAndDiameter;"
                "weightDimension [0 -3 0 0 0 0 0];"
                "abscissaDimension [0 1 0 0 0 0 0];"
                "massBased off;"
            )
        );

        generator->updateMoments
        (
            dictionary
            (
                IStringStream
                (
                    "node0 { diameter uniform 1e-5; alpha uniform 1e-3; }"
                    "node1 { diameter uniform 4e-5; alpha uniform 2e-3; }"
                )()
            )
        );

        const scalarList x({1e-5, 4e-5});
        const scalarList w
        ({
            1e-3/(pi/6*pow3(1e-5)),
            2e-3/(pi/6*pow3(4e-5))
        });

        checkMoments("length", generator(), w, x, tolerance);

        check
        (
            "length, moment 3 is 6/pi times the volume fraction",
            relativeError(generator->moments()(labelList({3})), 6/pi*3e-3),
            tolerance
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
