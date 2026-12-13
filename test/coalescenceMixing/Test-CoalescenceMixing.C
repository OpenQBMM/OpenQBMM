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
    Test-CoalescenceMixing

Description
    Checks the coalescence of bubbles that carry their enthalpy, their
    composition and their velocity, conditioned on their mass. The bubble
    two bubbles make has the sum of their masses and the mass-weighted mean
    of their enthalpies, compositions and velocities, so that coalescence
    conserves the mass, the enthalpy, every species and the momentum of
    the bubbles.

    Bubbles of carbon dioxide and nitrogen, of 1, 2 and 3 mm, pure carbon
    dioxide, half and half, and a tenth of it, at 290, 330 and 360 K and at
    velocities of their own, coalesce at a constant rate Ca. In every cell
    with bubbles, the source of

    - the moment of the mass, \<m\>,
    - the enthalpy of the bubbles, \<m h\>,
    - the mass of every species, \<m Y_j\>,
    - every component of the momentum, \<m u_i\>,

    is zero to 1e-13 of sum_i sum_j n_i n_j Ca m_i |phi_i|, with phi_i the
    quantity of node i the moment carries (one for the mass), what the
    pairs carry of it with no cancellation: round-off. The source of the
    number of bubbles, <1>, is -1/2 sum_i sum_j n_i n_j Ca to a relative
    1e-13: every coalescence makes one bubble of two.

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "continuousPhase.H"
#include "dispersedPhase.H"
#include "aggregationKernel.H"
#include "thermodynamicConstants.H"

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

    // The bubbles: their masses, enthalpies, compositions and velocities
    const scalarList W({44.01, 28.0134});
    const scalarList Cps({846, 1040});
    const scalar Tstd = 298.15;
    const scalar RR = constant::thermodynamic::RR;
    const scalar p0 = bubbles.thermo().p()[0];

    const scalarList diameters({1e-3, 2e-3, 3e-3});
    const scalarList alphas({0.033, 0.034, 0.033});
    const scalarList temperatures({290, 330, 360});
    const scalarList YCO2({1.0, 0.5, 0.1});
    const List<vector> velocities
    ({
        vector(0.01, 0.15, -0.02),
        vector(-0.01, 0.25, 0),
        vector(0.02, 0.3, 0.01)
    });

    scalarList masses(3);
    scalarList numbers(3);
    scalarList enthalpies(3);

    forAll(diameters, nodei)
    {
        const scalar V = constant::mathematical::pi/6.0*pow3(diameters[nodei]);
        const scalar Y1 = YCO2[nodei];

        masses[nodei] =
            p0/(RR*temperatures[nodei]*(Y1/W[0] + (1 - Y1)/W[1]))*V;
        numbers[nodei] = alphas[nodei]/V;
        enthalpies[nodei] =
            (Y1*Cps[0] + (1 - Y1)*Cps[1])*(temperatures[nodei] - Tstd);
    }

    velocityQuadratureApproximation& quadrature =
        mesh.lookupObjectRef<velocityQuadratureApproximation>
        (
            IOobject::groupName("quadratureProperties", bubbles.name())
        );

    volVelocityMomentFieldSet& moments = quadrature.moments();
    const labelListList& orders = quadrature.momentOrders();

    const scalar yMin = gMin(mesh.points().component(vector::Y)());
    const scalar yMax = gMax(mesh.points().component(vector::Y)());

    auto bumpOf = [&](const label celli)
    {
        return bump((mesh.C()[celli].y() - yMin)/(yMax - yMin));
    };

    forAll(mesh.C(), celli)
    {
        const scalar b = bumpOf(celli);

        forAll(moments, mi)
        {
            const labelList& order = orders[mi];
            scalar m = 0;

            forAll(numbers, nodei)
            {
                scalar mi2 =
                    b*numbers[nodei]
                   *pow(masses[nodei], order[0])
                   *pow(enthalpies[nodei], order[1])
                   *pow(YCO2[nodei], order[2])
                   *pow(1 - YCO2[nodei], order[3]);

                for (label cmpt = 0; cmpt < 3; cmpt++)
                {
                    mi2 *= pow(velocities[nodei][cmpt], order[cmpt + 4]);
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

    // Coalescence at a constant rate
    const scalar Ca = 1e-10;

    dictionary kernelDict;
    kernelDict.add("aggregationKernel", "constant");
    kernelDict.add("Ca", dimensionedScalar("Ca", dimVolume/dimTime, Ca));

    autoPtr<populationBalanceSubModels::aggregationKernel> kernel
    (
        populationBalanceSubModels::aggregationKernel::New(kernelDict, mesh)
    );

    // The orders of the conserved moments: the mass, the enthalpy, the two
    // species and the three components of the momentum
    const List<labelList> conserved
    ({
        {1, 0, 0, 0, 0, 0, 0},
        {1, 1, 0, 0, 0, 0, 0},
        {1, 0, 1, 0, 0, 0, 0},
        {1, 0, 0, 1, 0, 0, 0},
        {1, 0, 0, 0, 1, 0, 0},
        {1, 0, 0, 0, 0, 1, 0},
        {1, 0, 0, 0, 0, 0, 1}
    });

    const wordList names
    ({
        "mass", "enthalpy", "carbon dioxide", "nitrogen",
        "x momentum", "y momentum", "z momentum"
    });

    scalarList largest(conserved.size(), Zero);
    scalar numberError = 0;
    label nCells = 0;

    forAll(mesh.C(), celli)
    {
        if (bumpOf(celli) < 1e-6)
        {
            continue;
        }

        nCells++;

        // The rates of the pairs, and the scale of each conserved moment:
        // what the rates would carry of it if nothing cancelled
        scalar pairs = 0;
        scalarList scale(conserved.size(), Zero);

        forAll(quadrature.nodes(), i)
        {
            const volVelocityNode& nodei = quadrature.nodes()[i];
            const scalar ni = nodei.weight()[celli];
            const scalar mi = nodei.abscissae()[0][celli];

            forAll(quadrature.nodes(), j)
            {
                const scalar nj = quadrature.nodes()[j].weight()[celli];
                const scalar rate = ni*nj*Ca;

                pairs += rate;

                const scalarList values
                ({
                    1.0,
                    mag(nodei.abscissae()[1][celli]),
                    nodei.abscissae()[2][celli],
                    nodei.abscissae()[3][celli],
                    mag(nodei.velocityAbscissae()[celli].x()),
                    mag(nodei.velocityAbscissae()[celli].y()),
                    mag(nodei.velocityAbscissae()[celli].z())
                });

                forAll(scale, k)
                {
                    scale[k] += rate*mi*values[k];
                }
            }
        }

        forAll(conserved, k)
        {
            const scalar source =
                kernel->aggregationSource(conserved[k], celli, quadrature, 0);

            largest[k] =
                max(largest[k], mag(source)/max(scale[k], VSMALL));
        }

        const scalar numberSource =
            kernel->aggregationSource
            (
                labelList({0, 0, 0, 0, 0, 0, 0}),
                celli,
                quadrature,
                0
            );

        numberError =
            max(numberError, mag(numberSource + 0.5*pairs)/(0.5*pairs));
    }

    Info<< nl << "Coalescence in " << nCells << " cells with bubbles" << nl
        << "    largest source of a conserved moment, relative to what its "
        << "pairs carry:" << endl;

    bool allConserved = true;

    forAll(conserved, k)
    {
        Info<< "      " << names[k].c_str() << " " << largest[k] << endl;
        allConserved = allConserved && largest[k] < 1e-13;
    }

    Info<< "    relative error of the loss of bubbles " << numberError << endl;

    check
    (
        nCells > 0 && allConserved,
        "coalescence conserves the mass, the enthalpy, every species and the "
        "momentum of the bubbles"
    );

    check
    (
        numberError < 1e-13,
        "every coalescence makes one bubble of two"
    );

    Info<< nl << nTested - nFailed << " of " << nTested << " checks passed"
        << nl << endl;

    return nFailed ? 1 : 0;
}


// ************************************************************************* //
