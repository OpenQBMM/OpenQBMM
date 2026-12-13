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
    Test-BubblePhases

Description
    Checks the two phases of kineticBubbleFoam, the bubbles and the
    liquid they are dispersed in, on a column of cells: the fields of the
    bubbles against their quadrature nodes, the liquid against the volume
    the bubbles leave, and the registration of the objects of the liquid.

    The bubbles are three nodes of air of 1, 2 and 3 mm at one density, each
    with its own velocity, whose number densities are a cosine bump along
    the column, so that every field of the phase is known in closed form.
    The fields agree with it to a relative 1e-12, the round-off of the
    inversion (1e-10 for the fields of the nodes), unless stated otherwise.

    - Registration: the thermo and the turbulence model of the liquid are
      registered under the name of its phase.
    - Fields: the volume fraction and the diameter of every node are those
      it was built from; the volume fraction of the phase is the first mass
      moment over the density of the gas; the mean velocity is the first
      velocity moment of the mass over the first mass moment; the mean
      diameter lies within those of the nodes.
    - Liquid: the volume fractions sum to one (to 1e-15), and the flux of
      the liquid is the interpolated volume fraction times the flux of its
      velocity, exactly.
    - New velocities of the nodes: the moments rebuilt from the nodes carry
      them, the moments of the size are unchanged to the last bit, and the
      mean velocity is the volume-weighted mean of the new velocities.
    - Transport: a step of the population balance, the time step that of
      half a cell at 0.7 m/s, faster than every node, conserves the volume
      of gas, none of which reaches the top of the column.
    - Density: a density of the gas lowered by a tenth leaves the mass of
      the bubbles unchanged, and their volume fraction is their mass over
      the new density.

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "continuousPhase.H"
#include "dispersedPhase.H"
#include "PhaseCompressibleTurbulenceModel.H"
#include "fluidThermo.H"
#include "turbulenceModel.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- The bump of the number densities at a height y of the unit column
scalar bump(const scalar y)
{
    const scalar centre = 0.4;
    const scalar width = 0.4;
    const scalar d = y - centre;

    if (mag(d) >= 0.5*width)
    {
        return 0;
    }

    return sqr(Foam::cos(constant::mathematical::pi*d/width));
}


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

    const wordList phases(phaseProperties.get<wordList>("phases"));

    continuousPhase liquid(mesh, phaseProperties, phases[1]);
    dispersedPhase bubbles(mesh, phaseProperties, phases[0]);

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


    Info<< nl << "Registration" << endl;

    check
    (
        mesh.foundObject<fluidThermo>
        (
            IOobject::groupName(basicThermo::dictName, liquid.name())
        ),
        "the thermo of the liquid is registered under its phase"
    );

    check
    (
        mesh.foundObject<turbulenceModel>
        (
            IOobject::groupName
            (
                turbulenceModel::propertiesName,
                liquid.name()
            )
        ),
        "the turbulence model of the liquid is registered under its phase"
    );


    // The nodes: 1, 2 and 3 mm of air, rising at velocities of their own
    const scalar rhoGas = bubbles.rho()[0];
    const scalarList diameters({1e-3, 2e-3, 3e-3});
    const scalarList alphas({0.033, 0.034, 0.033});
    const List<vector> velocities
    ({
        vector(0.01, 0.15, -0.02),
        vector(-0.01, 0.25, 0),
        vector(0.02, 0.3, 0.01)
    });

    scalarList masses(3);
    scalarList numbers(3);

    forAll(diameters, nodei)
    {
        const scalar V = constant::mathematical::pi/6.0*pow3(diameters[nodei]);
        masses[nodei] = rhoGas*V;
        numbers[nodei] = alphas[nodei]/V;
    }

    velocityQuadratureApproximation& quadrature =
        mesh.lookupObjectRef<velocityQuadratureApproximation>
        (
            IOobject::groupName("quadratureProperties", bubbles.name())
        );

    volVelocityMomentFieldSet& moments = quadrature.moments();
    const labelListList& orders = quadrature.momentOrders();

    auto indexOf = [&orders](const labelList& order)
    {
        forAll(orders, mi)
        {
            if (orders[mi] == order)
            {
                return mi;
            }
        }

        return label(-1);
    };

    // The number densities along the column, the bump of the height of a
    // cell over that of the column
    const scalar yMin = gMin(mesh.points().component(vector::Y)());
    const scalar yMax = gMax(mesh.points().component(vector::Y)());

    forAll(mesh.C(), celli)
    {
        const scalar b = bump((mesh.C()[celli].y() - yMin)/(yMax - yMin));

        forAll(moments, mi)
        {
            const labelList& order = orders[mi];
            scalar m = 0;

            forAll(numbers, nodei)
            {
                scalar mi2 = b*numbers[nodei]*pow(masses[nodei], order[0]);

                for (label cmpt = 0; cmpt < 3; cmpt++)
                {
                    mi2 *= pow(velocities[nodei][cmpt], order[cmpt + 1]);
                }

                m += mi2;
            }

            moments[mi][celli] = m;
        }
    }

    forAll(moments, mi)
    {
        moments[mi].correctBoundaryConditions();
    }

    quadrature.updateQuadrature();
    bubbles.correct();

    const label m1 = indexOf({1, 0, 0, 0});


    Info<< nl << "The fields of the bubbles" << endl;

    {
        // In the cells where every node carries enough to be compared node
        // by node
        scalar alphaError = 0;
        scalar diameterError = 0;
        label nCompared = 0;

        forAll(mesh.C(), celli)
        {
            const scalar b =
                bump((mesh.C()[celli].y() - yMin)/(yMax - yMin));

            if (b < 1e-6)
            {
                continue;
            }

            nCompared++;

            forAll(quadrature.nodes(), nodei)
            {
                // The node of the construction with the mass of this node
                label i = 0;

                forAll(masses, j)
                {
                    if
                    (
                        mag
                        (
                            quadrature.nodes()[nodei].abscissae()[0][celli]
                          - masses[j]
                        ) < 1e-6*masses[j]
                    )
                    {
                        i = j;
                    }
                }

                alphaError =
                    max
                    (
                        alphaError,
                        mag(bubbles.alpha(nodei)[celli] - b*alphas[i])
                       /(b*alphas[i])
                    );

                diameterError =
                    max
                    (
                        diameterError,
                        mag(bubbles.d(nodei)[celli] - diameters[i])
                       /diameters[i]
                    );
            }
        }

        Info<< "    " << nCompared << " cells: largest relative error of "
            << "the volume fraction of a node " << alphaError
            << ", of a diameter " << diameterError << endl;

        check(nCompared > 0, "cells to compare");
        check(alphaError < 1e-10, "the volume fraction of every node");
        check(diameterError < 1e-10, "the diameter of every node");

        const scalar phaseError =
            relative
            (
                bubbles.primitiveField(),
                moments[m1].primitiveField()/bubbles.rho().primitiveField()
            );

        Info<< "    volume fraction of the phase against m1/rho "
            << phaseError << endl;

        check
        (
            phaseError < 1e-12,
            "the volume fraction of the phase is the first moment of the "
            "mass over the density of the gas"
        );

        // The mean velocity, weighted by the volume, is the first velocity
        // moment of the mass over the first mass moment, in the cells with
        // gas; its error is relative to the fastest node, 0.3 m/s
        scalar velocityError = 0;

        forAll(mesh.C(), celli)
        {
            if (moments[m1][celli] <= 0)
            {
                continue;
            }

            const vector expected
            (
                vector
                (
                    moments[indexOf({1, 1, 0, 0})][celli],
                    moments[indexOf({1, 0, 1, 0})][celli],
                    moments[indexOf({1, 0, 0, 1})][celli]
                )/moments[m1][celli]
            );

            velocityError =
                max
                (
                    velocityError,
                    mag(bubbles.U()[celli] - expected)/0.3
                );
        }

        Info<< "    mean velocity against the moments " << velocityError
            << endl;

        check
        (
            velocityError < 1e-12,
            "the mean velocity is the first velocity moment of the mass over "
            "the first moment of the mass"
        );

        const scalar dMax = gMax(bubbles.d().primitiveField());
        const scalar dMin = gMin(bubbles.d().primitiveField());

        check
        (
            dMax <= max(diameters)*(1 + 1e-12) && dMin >= 0,
            "the mean diameter is within the diameters of the nodes"
        );
    }


    Info<< nl << "The liquid" << endl;

    {
        liquid.setAlpha(bubbles);

        const scalarField sum
        (
            liquid.primitiveField() + bubbles.primitiveField()
        );

        const scalar sumError = gMax(mag(sum - 1.0));

        Info<< "    largest difference of the sum of the volume fractions "
            << "from one " << sumError << endl;

        check
        (
            sumError < 1e-15,
            "the liquid takes the volume the bubbles leave"
        );

        const surfaceScalarField expected
        (
            fvc::interpolate(liquid)*liquid.phi()
        );

        check
        (
            gMax(mag(liquid.alphaPhi().primitiveField() - expected))
         <= 0,
            "the flux of the liquid is that of its velocity times its "
            "volume fraction"
        );
    }


    Info<< nl << "New velocities of the nodes" << endl;

    {
        List<scalarField> sizeBefore;

        forAll(orders, mi)
        {
            if (orders[mi][1] + orders[mi][2] + orders[mi][3] == 0)
            {
                sizeBefore.append(moments[mi].primitiveField());
            }
        }

        forAll(quadrature.nodes(), nodei)
        {
            bubbles.U(nodei).primitiveFieldRef() +=
                vector(0, 0.1*scalar(nodei + 1), 0);
        }

        // The volume-weighted mean of the new velocities, before the
        // moments are rebuilt from them
        volVectorField expected
        (
            IOobject("expected", runTime.timeName(), mesh),
            mesh,
            dimensionedVector(dimVelocity, Zero)
        );

        forAll(quadrature.nodes(), nodei)
        {
            expected += bubbles.alpha(nodei)*bubbles.U(nodei);
        }

        expected /= max(bubbles, dimensionedScalar(dimless, VSMALL));

        bubbles.correctMoments();

        bool sizeUnchanged = true;
        label si = 0;

        forAll(orders, mi)
        {
            if (orders[mi][1] + orders[mi][2] + orders[mi][3] == 0)
            {
                sizeUnchanged =
                    sizeUnchanged
                 && moments[mi].primitiveField() == sizeBefore[si++];
            }
        }

        check
        (
            sizeUnchanged,
            "the moments of the size are not changed by the velocities, to "
            "the last bit"
        );

        const scalar meanError =
            gMax(mag(bubbles.U().primitiveField() - expected))/0.6;

        Info<< "    mean velocity against the new velocities " << meanError
            << endl;

        check
        (
            meanError < 1e-12,
            "the mean velocity is the one of the new velocities"
        );
    }


    Info<< nl << "Transport" << endl;

    {
        const scalar volumeBefore =
            gSum(bubbles.primitiveField()*mesh.V());

        runTime.setDeltaT
        (
            0.5*(yMax - yMin)/scalar(mesh.nCells())/0.7
        );
        runTime++;

        bubbles.solve();
        liquid.setAlpha(bubbles);

        const scalar volumeAfter =
            gSum(bubbles.primitiveField()*mesh.V());

        const scalar volumeError =
            mag(volumeAfter - volumeBefore)/volumeBefore;

        Info<< "    change of the volume of gas " << volumeError << endl;

        check
        (
            volumeError < 1e-12,
            "a step conserves the volume of gas while none of it reaches the "
            "top"
        );

        check
        (
            gMax(mag(liquid.primitiveField() + bubbles.primitiveField() - 1.0))
          < 1e-15,
            "the liquid still takes the volume the bubbles leave"
        );
    }

    Info<< nl << "The gas at another density" << endl;

    {
        // The density of the gas lowered by a tenth, as a fall of the
        // pressure lowers it: the mass of the bubbles is in their moments
        // and is unchanged, the volume they take grows
        const volScalarField alphaBefore(bubbles);
        const volScalarField rhoBefore(bubbles.rho());

        const scalar massBefore =
            gSum
            (
                alphaBefore.primitiveField()*rhoBefore.primitiveField()
               *mesh.V()
            );

        bubbles.thermo().correctRho(-0.1*rhoBefore);
        bubbles.correct();

        const scalar massAfter =
            gSum
            (
                bubbles.primitiveField()*bubbles.rho().primitiveField()
               *mesh.V()
            );

        // Relative to the largest mass in a cell, since many cells hold
        // none
        const scalarField massCellBefore
        (
            alphaBefore.primitiveField()*rhoBefore.primitiveField()
        );

        const scalar expansionError =
            gMax
            (
                mag
                (
                    bubbles.primitiveField()*bubbles.rho().primitiveField()
                  - massCellBefore
                )
            )/gMax(massCellBefore);

        Info<< "    change of the mass of gas "
            << mag(massAfter - massBefore)/massBefore
            << ", largest error of the volume fraction " << expansionError
            << endl;

        check
        (
            mag(massAfter - massBefore)/massBefore < 1e-12,
            "the mass of gas does not change with its density"
        );

        check
        (
            expansionError < 1e-12,
            "the volume fraction of the gas is its mass over its density"
        );

        bubbles.thermo().correctRho(rhoBefore - bubbles.rho());
        bubbles.correct();
    }

    Info<< nl;

    if (nFailed)
    {
        Info<< nFailed << " of " << nTested << " checks FAILED" << nl << endl;
        return 1;
    }

    Info<< "All " << nTested << " checks passed" << nl << endl;

    return 0;
}


// ************************************************************************* //
