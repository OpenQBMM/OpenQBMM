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
    Test-PopulationBalanceSubModels

Description
    Checks the source terms of the aggregation, breakup, growth and
    nucleation models on a quadrature of three sizes, which reproduces its
    six moments exactly.

    Every expected value is computed here from the nodes, independently of
    the models: the sums over pairs of nodes of the birth and death of
    aggregates, the moments of the fragments of each daughter distribution,
    and the rate of change of a moment under growth, k Kg x^(k-1) summed
    over the nodes within the bounds of the model. The properties of the
    models are checked as well: breakup and aggregation conserve the volume
    of the particles, binary breakup adds one particle per event, constant
    aggregation removes Ca m0^2/2 particles, constant growth changes the
    moment of order k by k Cg m_(k-1), and a daughter distribution conserves
    volume on a length coordinate and mass on a mass coordinate. Every
    comparison is relative to the magnitude of the terms that make up the
    expected value, with a tolerance of 1e-10, round-off on sums of a few
    terms; a value that is not finite fails.

    The Brownian kernel of Smoluchowski,
    (2 k T/(3 mu)) (d1 + d2)^2/(d1 d2), and the same with the turbulent
    shear of Saffman and Turner, (4/3) (d1 + d2)^3 (3 pi eps/(10 nu))^(1/2),
    are checked against these closed forms, to a relative 1e-12, for two
    particles of 10 nm, of 5 and 50 nm, the colloids the kernel is for, and
    of 2 um. The source of a quadrature with an empty node, of zero weight
    and size, is finite and is the one of the other two nodes, and so is
    the source with a node of weight and no size, which holds no particles;
    the same holds for a quadrature of the size and the velocity, in which
    the particle born of a pair has the velocity of the two weighted by
    their volumes.

    Five quadratures of particles of 1, 2 and 4 mm check the convention of
    quadratureNode: the weights are volume fractions with the size a
    length, a volume or a mass, or number densities with the size a volume
    or a mass, at a density of 800 kg/m^3. A particle is a sphere, and its
    share in the moment of order k is x^k for number densities and v x^k
    for volume fractions, v its volume. The expected sources are the sums
    over the particles, from the number densities and diameters computed
    here, of the rate of change of their shares: for aggregation, of pairs
    that meet at the rate n_i n_j K into a particle of the volume of the
    two; for growth, of a rate of the diameter dd/dt, of constant growth,
    of LageCondensation with its default and a given Cg, of
    diffusionControlledGrowth and of the two evaporation models; for
    breakup, of the kernels of the diameter, powerLaw and exponential, and
    of the fragments of erosion and fullFragmentation, whose primary
    particle is given by its diameter and which leave a particle no larger
    than a primary particle as it is. Aggregation conserves the volume
    fraction, the volume or the mass, constant growth the number of
    particles, and it changes the volume fraction or the volume of the
    particles by A/2 dd/dt and their mass by rho A/2 dd/dt, A their area
    per unit volume; linearEvaporation changes the moment of order k of
    volumes by -k Cg m_k. On particles of 10, 20 and 40 nm, set on the
    nodes of the number densities on a volume and a mass, linearEvaporation
    changes the moment of order k by -k Cg m_k and nonLinearEvaporation
    follows dv/dt = -Cg d/4. A quadrature of the size, a mass, and the
    velocity, of volume fractions, checks constant aggregation, whose
    particle born of a pair has the mass of the two and their velocity
    weighted by their masses and which conserves the volume and the
    momentum of the particles, and constant growth. A daughter distribution
    with a primary particle leaves a particle of 0.8 times its diameter as
    it is, on a length, a volume and a mass.

    Constant nucleation forms J particles of the size x_0 per unit volume
    and time, the distribution J delta(x - x_0), whose moment of order k is
    J x_0^k: the orders 0 to 8 are checked for a size written as a length,
    as a mass and without dimensions, the size being in the units of the
    abscissa of the case. The source is the same in every environment, and
    that of the model none is zero. A negative rate and a size that is
    zero or negative stop the construction of the model.

    Run from the testCase directory, which holds a one-cell mesh, the
    moments, the fluid and its turbulence, and the dictionaries of the
    models in subModelProperties.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "psiThermo.H"
#include "turbulentFluidThermoModel.H"
#include "fundamentalConstants.H"
#include "quadratureApproximations.H"
#include "aggregationKernel.H"
#include "breakupKernel.H"
#include "growthModel.H"
#include "nucleationModel.H"
#include "daughterDistribution.H"

using namespace Foam;
using namespace Foam::populationBalanceSubModels;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

label nChecks = 0;
label nFailed = 0;


//- Compare a computed value with the one expected, relative to a scale
void compare
(
    const scalar computed,
    const scalar expected,
    const scalar scale,
    const string& what,
    const scalar tolerance = 1.0e-10
)
{
    nChecks++;

    const scalar error = mag(computed - expected)/max(mag(scale), VSMALL);

    // A value that is not a number fails the first comparison and an
    // infinite one the second
    if (computed == computed && mag(computed) <= VGREAT && error <= tolerance)
    {
        Info<< "  OK: \"" << what.c_str() << "\" (relative error "
            << error << ")" << nl;

        return;
    }

    nFailed++;

    Info<< "  FAILED: \"" << what.c_str() << "\"" << nl
        << "      computed " << computed << ", expected " << expected
        << ", relative error " << error << nl;
}


//- The moment of order k of the fragments a particle of size x breaks
//  into, derived from the fragments each distribution describes rather than
//  taken from its implementation
scalar fragments
(
    const word& distribution,
    const label k,
    const scalar x,
    const scalar primarySize
)
{
    // The global scope carries a second set of these, which makes a call
    // with plain scalars ambiguous
    using Foam::pow;
    using Foam::cbrt;
    using Foam::exp;

    if (distribution == "symmetricFragmentation")
    {
        // Two halves of the volume
        return 2.0*pow(x/cbrt(2.0), k);
    }
    else if (distribution == "uniform")
    {
        // Two fragments whose volume is uniform between zero and the parent
        return 6.0*pow(x, k)/(k + 3.0);
    }
    else if (distribution == "oneQuarterMassRatio")
    {
        // Four fifths and one fifth of the volume
        return (pow(0.8, k/3.0) + pow(0.2, k/3.0))*pow(x, k);
    }
    else if (distribution == "fullFragmentation")
    {
        // As many primary particles as the volume holds, if the particle is
        // larger than one
        if (x <= primarySize)
        {
            return pow(x, k);
        }

        return pow3(x/primarySize)*pow(primarySize, k);
    }
    else if (distribution == "erosion")
    {
        // One primary particle and what remains, if there is anything to
        // erode
        if (x <= primarySize)
        {
            return pow(x, k);
        }

        return pow(primarySize, k) + pow(pow3(x) - pow3(primarySize), k/3.0);
    }

    FatalErrorInFunction
        << "No expected fragments for " << distribution << exit(FatalError);

    return 0;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    // The global scope carries a second set of these, which makes a call
    // with plain scalars ambiguous
    using Foam::pow;
    using Foam::cbrt;
    using Foam::exp;
    using Foam::sqrt;

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    // The fluid of the Brownian kernels, whose turbulence is not solved
    autoPtr<psiThermo> pThermo(psiThermo::New(mesh));
    psiThermo& thermo = pThermo();

    volScalarField rho
    (
        IOobject
        (
            "rho",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        thermo.rho()
    );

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
        dimensionedVector("zero", dimVelocity, Zero),
        thermo.p().boundaryField().types()
    );

    #include "createPhi.H"

    autoPtr<compressible::turbulenceModel> turbulence
    (
        compressible::turbulenceModel::New(rho, U, phi, thermo)
    );

    turbulence->validate();

    scalarQuadratureApproximation quadrature
    (
        "populationBalance",
        mesh,
        List<supportType>(1, supportType::RPlus)
    );

    quadrature.updateQuadrature();

    IOdictionary subModels
    (
        IOobject
        (
            "subModelProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const label celli = 0;

    // The nodes every model sees, in increasing size
    const label nNodes = quadrature.nodes().size();
    scalarList w(nNodes);
    scalarList x(nNodes);

    forAll(w, nodei)
    {
        w[nodei] = quadrature.nodes()[nodei].weight()[celli];
        x[nodei] = quadrature.nodes()[nodei].abscissae()[0][celli];
    }

    auto moment = [&](const scalar k)
    {
        scalar m = 0;

        forAll(w, i)
        {
            m += w[i]*pow(x[i], k);
        }

        return m;
    };

    Info<< "\nThe quadrature" << endl;
    {
        labelList order;
        sortedOrder(x, order);

        const scalarList xCase({1.0e-5, 2.0e-5, 4.0e-5});
        const scalarList wCase({2.0e11, 5.0e11, 3.0e11});

        forAll(order, i)
        {
            compare
            (
                x[order[i]], xCase[i], xCase[i],
                "size " + Foam::name(i) + " is the one the case was built of",
                1.0e-8
            );

            compare
            (
                w[order[i]], wCase[i], wCase[i],
                "weight " + Foam::name(i) + " is the one the case was built of",
                1.0e-8
            );
        }
    }


    // * * * * * * * * * * * * * * * Aggregation * * * * * * * * * * * * * //

    Info<< "\nAggregation" << endl;

    for (const word kernelName : {"constantAggregation", "sumAggregation"})
    {
        const dictionary& dict = subModels.subDict(kernelName);
        autoPtr<aggregationKernel> kernel(aggregationKernel::New(dict, mesh));

        const scalar Ca = dimensionedScalar("Ca", dict).value();
        const bool sum = (kernelName == "sumAggregation");

        auto Ka = [&](const scalar xi, const scalar xj)
        {
            return sum ? Ca*(pow3(xi) + pow3(xj)) : Ca;
        };

        for (label k = 0; k <= 5; k++)
        {
            scalar birth = 0;
            scalar death = 0;

            forAll(w, i)
            {
                forAll(w, j)
                {
                    birth +=
                        w[i]*w[j]*Ka(x[i], x[j])
                       *0.5*pow(pow3(x[i]) + pow3(x[j]), k/3.0);

                    death += w[i]*w[j]*Ka(x[i], x[j])*pow(x[i], k);
                }
            }

            compare
            (
                kernel->aggregationSource
                (
                    labelList(1, k), celli, quadrature, 0
                ),
                birth - death,
                max(birth, death),
                kernelName + ", moment of order " + Foam::name(k)
            );
        }

        const scalar m0 = moment(0);
        const scalar m3 = moment(3);

        compare
        (
            kernel->aggregationSource(labelList(1, 3), celli, quadrature, 0),
            0,
            (sum ? Ca*sqr(m3) : Ca*m0*m3),
            kernelName + " conserves the volume of the particles"
        );

        compare
        (
            kernel->aggregationSource(labelList(1, 0), celli, quadrature, 0),
            (sum ? -Ca*m0*m3 : -0.5*Ca*sqr(m0)),
            (sum ? Ca*m0*m3 : 0.5*Ca*sqr(m0)),
            kernelName + " removes the particles of the pairs that meet"
        );
    }


    // * * * * * * * * * * * * * * * * Breakup  * * * * * * * * * * * * * * //

    Info<< "\nBreakup" << endl;

    // Each daughter distribution, with a constant kernel and no smallest
    // size, so that every size breaks
    for (const entry& e : subModels.subDict("breakup"))
    {
        const dictionary& dict = e.dict();
        autoPtr<breakupKernel> kernel(breakupKernel::New(dict, mesh));

        const dictionary& daughterDict = dict.subDict("daughterDistribution");
        const word distribution(daughterDict.get<word>("daughterDistribution"));

        const scalar primarySize =
            daughterDict.found("primarySize")
          ? dimensionedScalar("primarySize", daughterDict).value()
          : scalar(0);

        const scalar Cb = dimensionedScalar("Cb", dict).value();

        for (label k = 0; k <= 5; k++)
        {
            scalar expected = 0;
            scalar scale = 0;

            forAll(w, i)
            {
                expected +=
                    w[i]*Cb
                   *(
                        fragments(distribution, k, x[i], primarySize)
                      - pow(x[i], k)
                    );

                scale += w[i]*Cb*pow(x[i], k);
            }

            compare
            (
                kernel->breakupSource(labelList(1, k), celli, quadrature),
                expected,
                scale,
                distribution + ", moment of order " + Foam::name(k)
            );
        }

        compare
        (
            kernel->breakupSource(labelList(1, 3), celli, quadrature),
            0,
            Cb*moment(3),
            distribution + " conserves the volume of the particles"
        );

        if (fragments(distribution, 0, x[0], primarySize) == 2)
        {
            compare
            (
                kernel->breakupSource(labelList(1, 0), celli, quadrature),
                Cb*moment(0),
                Cb*moment(0),
                distribution + " adds one particle per event"
            );
        }

        // The distribution alone, on either coordinate, including a size
        // below that of a primary particle
        autoPtr<daughterDistribution> daughters
        (
            daughterDistribution::New(daughterDict)
        );

        // A particle of 0.8 times the diameter of a primary particle does
        // not break: its daughters are the particle itself, of moments x^k,
        // on a length, on a volume without its diameter, and on a mass at
        // 800 kg/m^3 with it
        if (primarySize > 0)
        {
            const scalar dSmall = 0.8*primarySize;
            const scalar vSmall = constant::mathematical::pi/6.0*pow3(dSmall);
            const scalar mSmall = 800*vSmall;

            scalarList worst(3, Zero);

            for (label k = 0; k <= 5; k++)
            {
                worst[0] =
                    max
                    (
                        worst[0],
                        mag(daughters->mD(k, dSmall) - pow(dSmall, k))
                       /pow(dSmall, k)
                    );

                worst[1] =
                    max
                    (
                        worst[1],
                        mag(daughters->mDMass(k, vSmall) - pow(vSmall, k))
                       /pow(vSmall, k)
                    );

                worst[2] =
                    max
                    (
                        worst[2],
                        mag
                        (
                            daughters->cellMDMass(k, mSmall, dSmall, celli)
                          - pow(mSmall, k)
                        )
                       /pow(mSmall, k)
                    );
            }

            const wordList coordinates({"length", "volume", "mass"});

            forAll(worst, i)
            {
                compare
                (
                    worst[i],
                    0,
                    1,
                    distribution + " leaves a particle no larger than a "
                  + "primary particle as it is on a " + coordinates[i]
                  + ", every order to 5"
                );
            }
        }

        for (const scalar size : {2.0e-6, 1.0e-5, 4.0e-5})
        {
            compare
            (
                daughters->mD(3, size),
                pow3(size),
                pow3(size),
                distribution + " conserves volume on a length coordinate, "
              + "size " + Foam::name(size)
            );

            compare
            (
                daughters->mDMass(1, size),
                size,
                size,
                distribution + " conserves mass on a mass coordinate, "
              + "size " + Foam::name(size)
            );
        }
    }

    // A smallest size between the nodes, then the other two kernels
    {
        const dictionary& dict = subModels.subDict("gatedBreakup");
        autoPtr<breakupKernel> kernel(breakupKernel::New(dict, mesh));

        const scalar Cb = dimensionedScalar("Cb", dict).value();
        const scalar minAbscissa = dict.get<scalar>("minAbscissa");

        for (label k = 0; k <= 5; k++)
        {
            scalar expected = 0;
            scalar scale = 0;

            forAll(w, i)
            {
                if (x[i] >= minAbscissa)
                {
                    expected +=
                        w[i]*Cb
                       *(fragments("symmetricFragmentation", k, x[i], 0)
                       - pow(x[i], k));
                }

                scale += w[i]*Cb*pow(x[i], k);
            }

            compare
            (
                kernel->breakupSource(labelList(1, k), celli, quadrature),
                expected,
                scale,
                "only the sizes above minAbscissa break, moment of order "
              + Foam::name(k)
            );
        }
    }

    for (const word kernelName : {"powerLawBreakup", "exponentialBreakup"})
    {
        const dictionary& dict = subModels.subDict(kernelName);
        autoPtr<breakupKernel> kernel(breakupKernel::New(dict, mesh));

        const scalar Cb = dimensionedScalar("Cb", dict).value();
        const bool powerLaw = (kernelName == "powerLawBreakup");

        auto Kb = [&](const scalar size)
        {
            if (powerLaw)
            {
                return Cb*pow(size, dict.get<scalar>("abscissaExponent"));
            }

            return
                Cb*exp(dimensionedScalar("expCoeff", dict).value()*pow3(size));
        };

        for (label k = 0; k <= 5; k++)
        {
            scalar expected = 0;
            scalar scale = 0;

            forAll(w, i)
            {
                expected +=
                    w[i]*Kb(x[i])
                   *(fragments("symmetricFragmentation", k, x[i], 0)
                   - pow(x[i], k));

                scale += w[i]*Kb(x[i])*pow(x[i], k);
            }

            compare
            (
                kernel->breakupSource(labelList(1, k), celli, quadrature),
                expected,
                scale,
                kernelName + ", moment of order " + Foam::name(k)
            );
        }
    }


    // * * * * * * * * * * * * * * * * Growth * * * * * * * * * * * * * * * //

    Info<< "\nGrowth" << endl;

    {
        const dictionary& dict = subModels.subDict("constantGrowth");
        autoPtr<growthModel> model(growthModel::New(dict, mesh));

        const scalar Cg = dict.get<scalar>("Cg");

        compare
        (
            model->phaseSpaceConvection(labelList(1, 0), celli, quadrature),
            0,
            Cg*moment(0),
            "constant growth leaves the number of particles unchanged"
        );

        for (label k = 1; k <= 5; k++)
        {
            compare
            (
                model->phaseSpaceConvection(labelList(1, k), celli, quadrature),
                k*Cg*moment(k - 1),
                k*Cg*moment(k - 1),
                "constant growth changes the moment of order "
              + Foam::name(k) + " by its order times the one below"
            );
        }
    }

    // The bounds minAbscissa and maxAbscissa of the growth rate
    for (const word modelName : {"gatedGrowth", "boundedEvaporation"})
    {
        const dictionary& dict = subModels.subDict(modelName);
        autoPtr<growthModel> model(growthModel::New(dict, mesh));

        const scalar Cg = dict.get<scalar>("Cg");
        const scalar minAbscissa = dict.getOrDefault<scalar>("minAbscissa", 0);
        const scalar maxAbscissa =
            dict.getOrDefault<scalar>("maxAbscissa", GREAT);

        const bool evaporation = (modelName == "boundedEvaporation");

        // The linear evaporation rate of a length, from the rate of change
        // of the volume of a sphere
        auto Kg = [&](const scalar d)
        {
            if (evaporation)
            {
                return
                   -Cg*constant::mathematical::pi/6.0*pow3(d)
                   *2.0/(constant::mathematical::pi*sqr(d));
            }

            return Cg;
        };

        for (label k = 1; k <= 5; k++)
        {
            scalar expected = 0;
            scalar scale = 0;

            forAll(w, i)
            {
                const scalar term = w[i]*Kg(x[i])*k*pow(x[i], k - 1);

                if (x[i] >= minAbscissa && x[i] <= maxAbscissa)
                {
                    expected += term;
                }

                scale += mag(term);
            }

            compare
            (
                model->phaseSpaceConvection(labelList(1, k), celli, quadrature),
                expected,
                scale,
                modelName + " grows only the sizes within its bounds, "
              + "moment of order " + Foam::name(k)
            );
        }
    }

    // Bounds and a coefficient written as dimensioned entries, with a name
    // and dimensions, which the model reads as well
    {
        const dictionary& dict = subModels.subDict("legacyGrowth");
        autoPtr<growthModel> model(growthModel::New(dict, mesh));

        compare
        (
            model->phaseSpaceConvection(labelList(1, 1), celli, quadrature),
            moment(0),
            moment(0),
            "a dictionary written with names and dimensions is read"
        );
    }


    // * * * * * * * * * * * * * * * Nucleation * * * * * * * * * * * * * * //

    Info<< "\nNucleation" << endl;

    // The moments of J delta(x - x_0), with the size written as a length,
    // as a mass and without dimensions
    for
    (
        const word modelName
      : {"constantNucleation", "massNucleation", "plainNucleation"}
    )
    {
        const dictionary& dict = subModels.subDict(modelName);
        autoPtr<nucleationModel> model(nucleationModel::New(dict, mesh));

        const scalar J = dimensionedScalar("nucleationRate", dict).value();
        const scalar x0 = dimensionedScalar("nucleationSize", dict).value();

        compare
        (
            model->nucleationSource(0, celli),
            J,
            J,
            modelName + " forms J particles per unit volume and time"
        );

        // J x_0^k by repeated product
        scalar expected = J;

        for (label k = 1; k <= 8; k++)
        {
            expected *= x0;

            compare
            (
                model->nucleationSource(k, celli),
                expected,
                expected,
                modelName + " adds J x_0^k to the moment of order "
              + Foam::name(k)
            );
        }

        compare
        (
            model->nucleationSource(3, celli, 1),
            model->nucleationSource(3, celli, 0),
            J*pow3(x0),
            modelName + " has the same source in every environment"
        );
    }

    {
        autoPtr<nucleationModel> model
        (
            nucleationModel::New(subModels.subDict("noNucleation"), mesh)
        );

        for (label k = 0; k <= 5; k++)
        {
            compare
            (
                model->nucleationSource(k, celli),
                0,
                1,
                "no nucleation leaves the moment of order " + Foam::name(k)
              + " unchanged"
            );
        }
    }

    // A rate or a size no nucleus can have stops the construction
    for
    (
        const word modelName
      : {
            "negativeRateNucleation",
            "zeroSizeNucleation",
            "negativeSizeNucleation"
        }
    )
    {
        const bool oldThrowing = FatalIOError.throwing(true);
        bool refused = false;

        try
        {
            nucleationModel::New(subModels.subDict(modelName), mesh);
        }
        catch (const Foam::error&)
        {
            refused = true;
        }

        FatalIOError.throwing(oldThrowing);

        compare
        (
            refused,
            1,
            1,
            modelName + " is refused"
        );
    }


    // * * * * * * * * * Volumes, masses and volume fractions * * * * * * * //

    Info<< "\nSizes as volumes and masses, weights as volume fractions"
        << endl;

    {
        const scalar pi = constant::mathematical::pi;

        // The density of the particles of the quadratures on a mass, which
        // a node finds at its construction
        const scalar rhoP = 800;
        const wordList massQuadratures
        ({
            "volumeFractionMass",
            "numberMass",
            "sizeVelocityMass"
        });

        PtrList<volScalarField> densities(massQuadratures.size());

        forAll(densities, i)
        {
            densities.set
            (
                i,
                new volScalarField
                (
                    IOobject
                    (
                        IOobject::groupName("thermo:rho", massQuadratures[i]),
                        runTime.timeName(),
                        mesh,
                        IOobject::NO_READ,
                        IOobject::NO_WRITE
                    ),
                    mesh,
                    dimensionedScalar("rho", dimDensity, rhoP)
                )
            );
        }

        const dictionary& mmModels = subModels.subDict("millimetre");

        // The particles every quadrature is built of
        const scalarList dCase({1.0e-3, 2.0e-3, 4.0e-3});
        const scalarList nCase({2.0e5, 5.0e5, 3.0e5});

        for
        (
            const word qName
          : {
                "volumeFractionLength",
                "volumeFractionVolume",
                "volumeFractionMass",
                "numberVolume",
                "numberMass"
            }
        )
        {
            Info<< nl << qName << endl;

            scalarQuadratureApproximation q
            (
                qName,
                mesh,
                List<supportType>(1, supportType::RPlus)
            );

            q.updateQuadrature();

            const bool fractions = qName.starts_with("volumeFraction");
            const bool onLength = qName.ends_with("Length");
            const bool onMass = qName.ends_with("Mass");

            // The volume of a particle of size y and its derivative
            auto volume = [&](const scalar y)
            {
                return onLength ? pi/6.0*pow3(y) : onMass ? y/rhoP : y;
            };

            auto dVolume = [&](const scalar y)
            {
                return onLength ? pi/2.0*sqr(y) : onMass ? 1.0/rhoP : 1.0;
            };

            // The derivative of the size of a particle of diameter dp with
            // respect to its diameter
            auto dSizedD = [&](const scalar dp)
            {
                return onLength ? 1.0 : (onMass ? rhoP : 1.0)*pi/2.0*sqr(dp);
            };

            // The share of a particle of size y in the moment of order k,
            // and its derivative
            auto share = [&](const label k, const scalar y)
            {
                return (fractions ? volume(y) : 1.0)*pow(y, k);
            };

            auto dShare = [&](const label k, const scalar y)
            {
                const scalar dyk = (k > 0 ? k*pow(y, k - 1) : 0.0);

                return fractions ? dVolume(y)*pow(y, k) + volume(y)*dyk : dyk;
            };

            // The sizes, diameters and number densities of the nodes, in
            // increasing size, checked against the particles of the case
            const label nq = q.nodes().size();
            scalarList xNode(nq);
            scalarList dNode(nq);
            scalarList nNode(nq);

            {
                scalarList sizes(nq);

                forAll(sizes, i)
                {
                    sizes[i] = q.nodes()[i].abscissae()[0][celli];
                }

                labelList order;
                sortedOrder(sizes, order);

                forAll(order, i)
                {
                    const scalar weight = q.nodes()[order[i]].weight()[celli];

                    xNode[i] = sizes[order[i]];
                    dNode[i] =
                        onLength ? xNode[i] : cbrt(6.0*volume(xNode[i])/pi);
                    nNode[i] = fractions ? weight/volume(xNode[i]) : weight;

                    compare
                    (
                        dNode[i], dCase[i], dCase[i],
                        "diameter " + Foam::name(i)
                      + " is the one the case was built of",
                        1.0e-8
                    );

                    compare
                    (
                        nNode[i], nCase[i], nCase[i],
                        "number density " + Foam::name(i)
                      + " is the one the case was built of",
                        1.0e-8
                    );
                }
            }

            // Aggregation: the pairs meet at the rate n_i n_j K, and a
            // particle of the volume of the two takes their place
            for
            (
                const word kernelName
              : {"constantAggregation", "sumAggregation"}
            )
            {
                const dictionary& dict = subModels.subDict(kernelName);
                autoPtr<aggregationKernel> kernel
                (
                    aggregationKernel::New(dict, mesh)
                );

                const scalar Ca = dimensionedScalar("Ca", dict).value();
                const bool sum = (kernelName == "sumAggregation");

                // The moment of the volume fraction, of the volume of the
                // particles on a volume and of their mass on a mass
                const label kConserved = fractions ? 0 : 1;

                for (label k = 0; k <= 3; k++)
                {
                    scalar birth = 0;
                    scalar death = 0;

                    forAll(xNode, i)
                    {
                        forAll(xNode, j)
                        {
                            const scalar rate =
                                nNode[i]*nNode[j]
                               *(
                                    sum
                                  ? Ca*(pow3(dNode[i]) + pow3(dNode[j]))
                                  : Ca
                                );

                            const scalar xij =
                                onLength
                              ? cbrt(pow3(xNode[i]) + pow3(xNode[j]))
                              : xNode[i] + xNode[j];

                            birth += rate*0.5*share(k, xij);
                            death += rate*share(k, xNode[i]);
                        }
                    }

                    const scalar source =
                        kernel->aggregationSource
                        (
                            labelList(1, k), celli, q, 0
                        );

                    compare
                    (
                        source,
                        birth - death,
                        max(birth, death),
                        kernelName + ", moment of order " + Foam::name(k)
                    );

                    if (k == kConserved)
                    {
                        compare
                        (
                            source,
                            0,
                            max(birth, death),
                            kernelName + " conserves the "
                          + string(onMass && !fractions ? "mass" : "volume")
                          + " of the particles"
                        );
                    }
                }
            }

            // Growth: the sum over the particles of the rate of their share
            // in the moment, from the rate dDdt of their diameter
            auto growthCheck =
                [&](const word& modelName, const dictionary& dict, auto dDdt)
            {
                autoPtr<growthModel> model(growthModel::New(dict, mesh));

                for (label k = 0; k <= 3; k++)
                {
                    scalar expected = 0;
                    scalar scale = 0;

                    forAll(xNode, i)
                    {
                        const scalar term =
                            nNode[i]*dShare(k, xNode[i])
                           *dSizedD(dNode[i])*dDdt(dNode[i]);

                        expected += term;
                        scale += mag(term);
                    }

                    compare
                    (
                        model->phaseSpaceConvection
                        (
                            labelList(1, k), celli, q
                        ),
                        expected,
                        scale,
                        modelName + ", moment of order " + Foam::name(k)
                    );
                }

                return model;
            };

            // dd/dt = Cg: the number of particles is constant, and the
            // volume of the particles, or their volume fraction, changes by
            // A/2 dd/dt, A the area of the particles per unit volume
            {
                const dictionary& dict = subModels.subDict("constantGrowth");
                const scalar Cg = dict.get<scalar>("Cg");

                autoPtr<growthModel> model
                (
                    growthCheck
                    (
                        "constant growth",
                        dict,
                        [&](const scalar) { return Cg; }
                    )
                );

                scalar A = 0;
                scalar n = 0;

                forAll(xNode, i)
                {
                    A += nNode[i]*pi*sqr(dNode[i]);
                    n += nNode[i];
                }

                if (fractions)
                {
                    compare
                    (
                        model->phaseSpaceConvection
                        (
                            labelList(1, 0), celli, q
                        ),
                        0.5*A*Cg,
                        0.5*A*Cg,
                        "constant growth changes the volume fraction by "
                        "A/2 dd/dt"
                    );
                }
                else
                {
                    compare
                    (
                        model->phaseSpaceConvection
                        (
                            labelList(1, 0), celli, q
                        ),
                        0,
                        n*Cg,
                        "constant growth leaves the number of particles "
                        "unchanged"
                    );

                    const scalar rate = (onMass ? rhoP : 1.0)*0.5*A*Cg;

                    compare
                    (
                        model->phaseSpaceConvection
                        (
                            labelList(1, 1), celli, q
                        ),
                        rate,
                        rate,
                        "constant growth changes the "
                      + string
                        (
                            onMass
                          ? "mass of the particles by rho A/2 dd/dt"
                          : "volume of the particles by A/2 dd/dt"
                        )
                    );
                }
            }

            // dd/dt = Cg d, with the default Cg of 0.5 1/s and with one
            // given
            for
            (
                const word modelName
              : {"LageCondensation", "LageCondensationCg"}
            )
            {
                const dictionary& dict = mmModels.subDict(modelName);
                const scalar Cg =
                    dict.found("Cg")
                  ? dimensionedScalar("Cg", dict).value()
                  : 0.5;

                growthCheck
                (
                    modelName,
                    dict,
                    [&](const scalar dp) { return Cg*dp; }
                );
            }

            // dv/dt = -Cg v, dd/dt = -Cg d/3: on a volume, the moment of
            // order k changes by -k Cg m_k
            {
                const dictionary& dict = mmModels.subDict("linearEvaporation");
                const scalar Cg = dimensionedScalar("Cg", dict).value();

                autoPtr<growthModel> model
                (
                    growthCheck
                    (
                        "linearEvaporation",
                        dict,
                        [&](const scalar dp) { return -Cg*dp/3.0; }
                    )
                );

                if (qName == "numberVolume")
                {
                    for (label k = 1; k <= 3; k++)
                    {
                        scalar mk = 0;

                        forAll(xNode, i)
                        {
                            mk += nNode[i]*pow(xNode[i], k);
                        }

                        compare
                        (
                            model->phaseSpaceConvection
                            (
                                labelList(1, k), celli, q
                            ),
                           -k*Cg*mk,
                            k*Cg*mk,
                            "linearEvaporation changes the moment of order "
                          + Foam::name(k) + " of volumes by -k Cg m_k"
                        );
                    }
                }
            }

            // dd/dt = Cg/d, and dd/dt = -Cg/(2 pi d) of dv/dt = -Cg d/4
            {
                const dictionary& dict =
                    mmModels.subDict("diffusionControlledGrowth");
                const scalar Cg = dimensionedScalar("Cg", dict).value();

                growthCheck
                (
                    "diffusionControlledGrowth",
                    dict,
                    [&](const scalar dp) { return Cg/dp; }
                );
            }

            {
                const dictionary& dict =
                    mmModels.subDict("nonLinearEvaporation");
                const scalar Cg = dimensionedScalar("Cg", dict).value();

                growthCheck
                (
                    "nonLinearEvaporation",
                    dict,
                    [&](const scalar dp) { return -Cg/(2.0*pi*dp); }
                );
            }

            // Breakup: kernels of the diameter, and primary particles of a
            // diameter, 1.5 mm for erosion and the coarse full
            // fragmentation, which the particles of 1 mm are no larger than
            // and do not break, and 0.5 mm for full fragmentation. The
            // source is the sum over the particles that break of the shares
            // of their fragments less their own
            auto size = [&](const scalar dp)
            {
                return onLength ? dp : (onMass ? rhoP : 1.0)*pi/6.0*pow3(dp);
            };

            // The size of the particle of the volume of one of size y less
            // that of one of size y0
            auto remainder = [&](const scalar y, const scalar y0)
            {
                return onLength ? cbrt(pow3(y) - pow3(y0)) : y - y0;
            };

            for
            (
                const word kernelName
              : {
                    "powerLawBreakup",
                    "exponentialBreakup",
                    "erosion",
                    "fullFragmentation",
                    "fullFragmentationCoarse"
                }
            )
            {
                const dictionary& dict = mmModels.subDict(kernelName);
                autoPtr<breakupKernel> kernel(breakupKernel::New(dict, mesh));

                const scalar Cb = dimensionedScalar("Cb", dict).value();

                const dictionary& daughterDict =
                    dict.subDict("daughterDistribution");

                const word distribution
                (
                    daughterDict.get<word>("daughterDistribution")
                );

                const scalar d0 =
                    daughterDict.found("primarySize")
                  ? dimensionedScalar("primarySize", daughterDict).value()
                  : scalar(0);

                auto Kb = [&](const scalar dp)
                {
                    if (kernelName == "powerLawBreakup")
                    {
                        return Cb*pow(dp, dict.get<scalar>("abscissaExponent"));
                    }
                    else if (kernelName == "exponentialBreakup")
                    {
                        return
                            Cb
                           *exp
                            (
                                dimensionedScalar("expCoeff", dict).value()
                               *pow3(dp)
                            );
                    }

                    return Cb;
                };

                // The sum of the shares in the moment of order k of the
                // fragments of a particle of node i: a particle no larger
                // than a primary particle is its own fragment
                auto fragmentShare = [&](const label k, const label i)
                {
                    const scalar y = xNode[i];

                    if (d0 > 0 && dNode[i] <= d0)
                    {
                        return share(k, y);
                    }

                    if (distribution == "erosion")
                    {
                        // One primary particle and what remains
                        return
                            share(k, size(d0))
                          + share(k, remainder(y, size(d0)));
                    }
                    else if (distribution == "fullFragmentation")
                    {
                        // As many primary particles as the volume holds
                        return pow3(dNode[i]/d0)*share(k, size(d0));
                    }

                    // Two halves of the volume
                    return 2.0*share(k, onLength ? y/cbrt(2.0) : y/2.0);
                };

                for (label k = 0; k <= 3; k++)
                {
                    scalar expected = 0;
                    scalar scale = 0;

                    forAll(xNode, i)
                    {
                        expected +=
                            nNode[i]*Kb(dNode[i])
                           *(fragmentShare(k, i) - share(k, xNode[i]));

                        scale += nNode[i]*Kb(dNode[i])*share(k, xNode[i]);
                    }

                    compare
                    (
                        kernel->breakupSource(labelList(1, k), celli, q),
                        expected,
                        scale,
                        kernelName + ", moment of order " + Foam::name(k)
                    );
                }
            }

            if (fractions || onLength)
            {
                continue;
            }

            // Particles of 10, 20 and 40 nm, set on the nodes of the number
            // densities on a volume and a mass, where pi d^2 is below SMALL:
            // the rate of the volume or the mass of evaporation is that of
            // its law. linearEvaporation, dv/dt = -Cg v, changes the moment
            // of order k by -k Cg m_k; nonLinearEvaporation, dv/dt =
            // -Cg d/4, by the sum of n k x^(k - 1) dx/dt
            const scalarList dNano({10.0e-9, 20.0e-9, 40.0e-9});

            forAll(q.nodes(), i)
            {
                xNode[i] = size(dNano[i]);
                dNode[i] = dNano[i];
                nNode[i] = nCase[i];

                q.nodes()[i].weight()[celli] = nNode[i];
                q.nodes()[i].abscissae()[0][celli] = xNode[i];
            }

            {
                const dictionary& dict = mmModels.subDict("linearEvaporation");
                const scalar Cg = dimensionedScalar("Cg", dict).value();

                autoPtr<growthModel> model(growthModel::New(dict, mesh));

                for (label k = 1; k <= 3; k++)
                {
                    scalar mk = 0;

                    forAll(xNode, i)
                    {
                        mk += nNode[i]*pow(xNode[i], k);
                    }

                    compare
                    (
                        model->phaseSpaceConvection(labelList(1, k), celli, q),
                       -k*Cg*mk,
                        k*Cg*mk,
                        "linearEvaporation of particles of 10 to 40 nm "
                        "changes the moment of order " + Foam::name(k)
                      + " by -k Cg m_k"
                    );
                }
            }

            {
                const dictionary& dict =
                    mmModels.subDict("nonLinearEvaporation");
                const scalar Cg = dimensionedScalar("Cg", dict).value();

                autoPtr<growthModel> model(growthModel::New(dict, mesh));

                for (label k = 1; k <= 3; k++)
                {
                    scalar expected = 0;

                    forAll(xNode, i)
                    {
                        const scalar dxdt =
                            (onMass ? rhoP : 1.0)*(-Cg*dNode[i]/4.0);

                        expected += nNode[i]*k*pow(xNode[i], k - 1)*dxdt;
                    }

                    compare
                    (
                        model->phaseSpaceConvection(labelList(1, k), celli, q),
                        expected,
                        mag(expected),
                        "nonLinearEvaporation of particles of 10 to 40 nm, "
                        "dv/dt = -Cg d/4, moment of order " + Foam::name(k)
                    );
                }
            }
        }

        // A quadrature of the size, a mass, and the velocity, of volume
        // fractions: constant aggregation, whose particle born of a pair
        // has the mass of the two and their velocity weighted by their
        // masses, and constant growth, of the moments of order k in the size
        // and l in the velocity
        Info<< nl << "sizeVelocityMass" << endl;

        {
            velocityQuadratureApproximation q
            (
                "sizeVelocityMass",
                mesh,
                List<supportType>({supportType::RPlus, supportType::R})
            );

            q.updateQuadrature();

            const scalarList uCase({0.1, 0.2, 0.3});
            const label nq = q.nodes().size();

            scalarList xNode(nq);
            scalarList dNode(nq);
            scalarList nNode(nq);
            scalarList uNode(nq);

            {
                scalarList sizes(nq);

                forAll(sizes, i)
                {
                    sizes[i] = q.nodes()[i].abscissae()[0][celli];
                }

                labelList order;
                sortedOrder(sizes, order);

                forAll(order, i)
                {
                    const volVelocityNode& node = q.nodes()[order[i]];

                    xNode[i] = sizes[order[i]];
                    dNode[i] = cbrt(6.0*xNode[i]/(pi*rhoP));
                    nNode[i] = node.weight()[celli]/(xNode[i]/rhoP);
                    uNode[i] = node.velocityAbscissae()[celli].x();

                    compare
                    (
                        dNode[i], dCase[i], dCase[i],
                        "diameter " + Foam::name(i)
                      + " is the one the case was built of",
                        1.0e-8
                    );

                    compare
                    (
                        nNode[i], nCase[i], nCase[i],
                        "number density " + Foam::name(i)
                      + " is the one the case was built of",
                        1.0e-8
                    );

                    compare
                    (
                        uNode[i], uCase[i], uCase[i],
                        "velocity " + Foam::name(i)
                      + " is the one the case was built of",
                        1.0e-8
                    );
                }
            }

            // The share of a particle of mass y in the moment of order k in
            // the size, its volume y/rho times y^k
            auto share = [&](const label k, const scalar y)
            {
                return y/rhoP*pow(y, k);
            };

            const List<Pair<label>> orders
            ({
                Pair<label>(0, 0), Pair<label>(1, 0), Pair<label>(2, 0),
                Pair<label>(0, 1), Pair<label>(1, 1)
            });

            {
                const dictionary& dict =
                    subModels.subDict("constantAggregation");

                autoPtr<aggregationKernel> kernel
                (
                    aggregationKernel::New(dict, mesh)
                );

                const scalar Ca = dimensionedScalar("Ca", dict).value();

                for (const Pair<label>& kl : orders)
                {
                    const label k = kl.first();
                    const label l = kl.second();

                    scalar birth = 0;
                    scalar death = 0;

                    forAll(xNode, i)
                    {
                        forAll(xNode, j)
                        {
                            const scalar rate = nNode[i]*nNode[j]*Ca;
                            const scalar xij = xNode[i] + xNode[j];
                            const scalar uij =
                                (xNode[i]*uNode[i] + xNode[j]*uNode[j])/xij;

                            birth += rate*0.5*share(k, xij)*pow(uij, l);
                            death += rate*share(k, xNode[i])*pow(uNode[i], l);
                        }
                    }

                    const scalar source =
                        kernel->aggregationSource
                        (
                            labelList({k, l}), celli, q, 0
                        );

                    const word orderName
                    (
                        Foam::name(k) + " " + Foam::name(l)
                    );

                    compare
                    (
                        source,
                        birth - death,
                        max(mag(birth), mag(death)),
                        "constantAggregation, moment of order " + orderName
                    );

                    if (k == 0)
                    {
                        compare
                        (
                            source,
                            0,
                            max(mag(birth), mag(death)),
                            "constantAggregation conserves the "
                          + word(l == 0 ? "volume" : "momentum")
                          + " of the particles, moment of order " + orderName
                        );
                    }
                }
            }

            {
                const dictionary& dict = subModels.subDict("constantGrowth");
                const scalar Cg = dict.get<scalar>("Cg");

                autoPtr<growthModel> model(growthModel::New(dict, mesh));

                for (const Pair<label>& kl : orders)
                {
                    const label k = kl.first();
                    const label l = kl.second();

                    // n (k + 1) y^k/rho dx/dd dd/dt, with dx/dd = rho pi d^2/2
                    scalar expected = 0;
                    scalar scale = 0;

                    forAll(xNode, i)
                    {
                        const scalar term =
                            nNode[i]*(k + 1)*pow(xNode[i], k)/rhoP
                           *rhoP*pi/2.0*sqr(dNode[i])*Cg
                           *pow(uNode[i], l);

                        expected += term;
                        scale += mag(term);
                    }

                    compare
                    (
                        model->phaseSpaceConvection
                        (
                            labelList({k, l}), celli, q
                        ),
                        expected,
                        scale,
                        "constant growth, moment of order "
                      + Foam::name(k) + " " + Foam::name(l)
                    );
                }
            }
        }
    }


    // * * * * * * * * * * * * * * * Brownian * * * * * * * * * * * * * * //

    Info<< "\nBrownian aggregation" << endl;

    {
        const scalar T = thermo.T()[celli];
        const scalar mu = thermo.mu()()[celli];
        const scalar nu = mu/rho[celli];
        const scalar epsilon = turbulence->epsilon()()[celli];

        const scalar kB = constant::physicoChemical::k.value();
        const scalar pi = constant::mathematical::pi;

        // The closed forms of Smoluchowski and of Saffman and Turner
        auto KBrownian = [&](const scalar d1, const scalar d2)
        {
            return 2.0*kB*T/(3.0*mu)*sqr(d1 + d2)/(d1*d2);
        };

        auto KTurbulent = [&](const scalar d1, const scalar d2)
        {
            return 4.0/3.0*pow3(d1 + d2)*sqrt(3.0*pi*epsilon/(10.0*nu));
        };

        autoPtr<aggregationKernel> Brownian
        (
            aggregationKernel::New(subModels.subDict("Brownian"), mesh)
        );

        autoPtr<aggregationKernel> turbulentBrownian
        (
            aggregationKernel::New
            (
                subModels.subDict("turbulentBrownian"),
                mesh
            )
        );

        turbulentBrownian->preUpdate();

        const List<Pair<scalar>> pairs
        ({
            Pair<scalar>(10.0e-9, 10.0e-9),
            Pair<scalar>(5.0e-9, 50.0e-9),
            Pair<scalar>(2.0e-6, 2.0e-6)
        });

        for (const Pair<scalar>& ds : pairs)
        {
            const scalar d1 = ds.first();
            const scalar d2 = ds.second();
            const word sizes(Foam::name(d1) + " and " + Foam::name(d2) + " m");

            compare
            (
                Brownian->Ka(d1, d2, Zero, celli),
                KBrownian(d1, d2),
                KBrownian(d1, d2),
                "Brownian kernel of particles of " + sizes,
                1.0e-12
            );

            const scalar expected = KBrownian(d1, d2) + KTurbulent(d1, d2);

            compare
            (
                turbulentBrownian->Ka(d1, d2, Zero, celli),
                expected,
                expected,
                "turbulentBrownian kernel of particles of " + sizes,
                1.0e-12
            );
        }

        // The nodes are set here: two of 10 and 50 nm and an empty one
        PtrList<volScalarNode>& nodes = quadrature.nodes();

        const scalarList wNodes({1.0e18, 1.0e17, 0});
        const scalarList xNodes({10.0e-9, 50.0e-9, 0});

        forAll(nodes, nodei)
        {
            nodes[nodei].weight()[celli] = wNodes[nodei];
            nodes[nodei].abscissae()[0][celli] = xNodes[nodei];
        }

        // The source of the two nodes of particles alone
        auto pairSource = [&](const label k)
        {
            scalar birth = 0;
            scalar death = 0;

            for (label i = 0; i < 2; i++)
            {
                for (label j = 0; j < 2; j++)
                {
                    const scalar rate =
                        wNodes[i]*wNodes[j]*KBrownian(xNodes[i], xNodes[j]);

                    birth +=
                        rate*0.5
                       *pow(pow3(xNodes[i]) + pow3(xNodes[j]), k/3.0);

                    death += rate*pow(xNodes[i], k);
                }
            }

            return Pair<scalar>(birth, death);
        };

        for (label k = 0; k <= 5; k++)
        {
            const Pair<scalar> bd = pairSource(k);

            compare
            (
                Brownian->aggregationSource
                (
                    labelList(1, k), celli, quadrature, 0
                ),
                bd.first() - bd.second(),
                max(bd.first(), bd.second()),
                "Brownian source with an empty node is that of the other "
                "two, moment of order " + Foam::name(k)
            );
        }

        // A weight on a node of no size, which holds no particles
        nodes[2].weight()[celli] = 1.0e18;

        for (label k = 0; k <= 5; k++)
        {
            const Pair<scalar> bd = pairSource(k);

            compare
            (
                Brownian->aggregationSource
                (
                    labelList(1, k), celli, quadrature, 0
                ),
                bd.first() - bd.second(),
                max(bd.first(), bd.second()),
                "Brownian source with a node of weight and no size is that "
                "of the other two, moment of order " + Foam::name(k)
            );
        }

        // The same two nodes and an empty one in a quadrature of the size
        // and the velocity, each node moving at its own velocity
        velocityQuadratureApproximation sizeVelocity
        (
            "sizeVelocity",
            mesh,
            List<supportType>({supportType::RPlus, supportType::R})
        );

        sizeVelocity.updateQuadrature();

        mappedPtrList<volVelocityNode>& vNodes = sizeVelocity.nodes();

        const scalarList uNodes({0.1, 0.3, 0.5});

        forAll(vNodes, nodei)
        {
            vNodes[nodei].weight()[celli] = wNodes[nodei];
            vNodes[nodei].abscissae()[0][celli] = xNodes[nodei];
            vNodes[nodei].velocityAbscissae()[celli] =
                vector(uNodes[nodei], 0, 0);
        }

        // The source of the moment of order k in the size and l in the
        // velocity of the two nodes of particles alone: the particle born
        // of a pair has the volume of the two and their velocity weighted
        // by their volumes
        auto velocityPairSource = [&](const label k, const label l)
        {
            scalar birth = 0;
            scalar death = 0;

            for (label i = 0; i < 2; i++)
            {
                for (label j = 0; j < 2; j++)
                {
                    const scalar rate =
                        wNodes[i]*wNodes[j]*KBrownian(xNodes[i], xNodes[j]);

                    const scalar vi = pow3(xNodes[i]);
                    const scalar vj = pow3(xNodes[j]);
                    const scalar uij = (vi*uNodes[i] + vj*uNodes[j])/(vi + vj);

                    birth +=
                        rate*0.5*pow(vi + vj, k/3.0)*pow(uij, scalar(l));

                    death +=
                        rate*pow(xNodes[i], k)*pow(uNodes[i], scalar(l));
                }
            }

            return Pair<scalar>(birth, death);
        };

        const List<Pair<label>> velocityOrders
        ({
            Pair<label>(0, 0), Pair<label>(3, 0), Pair<label>(5, 0),
            Pair<label>(0, 1), Pair<label>(3, 1), Pair<label>(2, 2)
        });

        // The third node empty, then with a weight and no size
        for (const scalar w3 : {0.0, 1.0e18})
        {
            vNodes[2].weight()[celli] = w3;

            const word nodeCase
            (
                w3 > 0 ? "a node of weight and no size" : "an empty node"
            );

            for (const Pair<label>& kl : velocityOrders)
            {
                const Pair<scalar> bd =
                    velocityPairSource(kl.first(), kl.second());

                compare
                (
                    Brownian->aggregationSource
                    (
                        labelList({kl.first(), kl.second()}),
                        celli,
                        sizeVelocity,
                        0
                    ),
                    bd.first() - bd.second(),
                    max(mag(bd.first()), mag(bd.second())),
                    "Brownian source of size and velocity with " + nodeCase
                  + " is that of the other two, moment of order "
                  + Foam::name(kl.first()) + " " + Foam::name(kl.second())
                );
            }
        }
    }


    // * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

    Info<< nl;

    if (nFailed > 0)
    {
        FatalErrorInFunction
            << nFailed << " of " << nChecks << " checks failed."
            << exit(FatalError);
    }

    Info<< nChecks << " checks passed." << nl << endl;

    Info<< "End" << endl;

    return 0;
}


// ************************************************************************* //
