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
    Test-BubbleKernels

Description
    Checks the coalescence and breakup kernels of bubbles in a turbulent
    liquid against their formulas, written out independently here, and the
    sources of the population balance of kineticBubbleFoam built on
    them. The column of cells has a dissipation rate, a volume fraction and
    a shear of the liquid velocity that vary from cell to cell; the kernels
    are evaluated on pairs of diameters from 0.5 to 4 mm in every cell, and
    agree with their formulas to a relative 1e-12, the round-off of the
    evaluation.

    - Coalescence, the kernel of a pair being the product of a collision
      frequency and an efficiency, each with its coefficients in the
      dictionary of the kernel and its own sub-dictionary:
      Coulaloglou and Tavlarides; Prince and Blanch, with its turbulent,
      buoyant and laminar shear collisions (the two cells at each end left
      out, where the gradient of the shear takes the boundary); Saffman and
      Turner, collisions of particles smaller than the Kolmogorov scale on
      the dissipation rate and the viscosity of the liquid; the sum of the
      frequencies of Saffman and Turner and of the shear rate; Luo, as a
      frequency alone and with the inertial drainage of its film, symmetric
      in the two bubbles; the frequency of Prince and Blanch and the
      efficiency of Luo, each with the C1 of its own sub-dictionary, and a
      C1 of the dictionary of the kernel taken by each model whose
      sub-dictionary has none; Lehr, Millies and Mewes, on pairs whose
      characteristic velocity lies on either side of the critical one.
    - Breakup frequency of Laakkonen, Alopaeus and Aittamaa, on the diameter
      of a bubble and the density of its gas.
    - Breakup of bubbles of carbon dioxide and nitrogen that carry their
      enthalpy, composition and velocity, conditioned on their mass, into
      daughters with the values of their mother: the sources of the mass,
      the enthalpy, the two species and the momentum vanish (to 1e-13 of
      what the breakups carry of each), and the source of the number is the
      breakup rate, one bubble more for each breakup into two.
    - The share of every cell on which coalescence and breakup act,
      sourceShare.\<bubbles\>: zero below 0.4 of the column height, where a
      step leaves every moment unchanged (to 1e-12), one above, where it
      changes the number of bubbles.

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "continuousPhase.H"
#include "dispersedPhase.H"
#include "aggregationKernel.H"
#include "breakupKernel.H"
#include "thermodynamicConstants.H"
#include "uniformDimensionedFields.H"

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
    #include "readGravitationalAcceleration.H"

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

    const scalar pi = constant::mathematical::pi;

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
        const scalar V = pi/6.0*pow3(diameters[nodei]);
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

    auto height = [&](const label celli)
    {
        return (mesh.C()[celli].y() - yMin)/(yMax - yMin);
    };

    forAll(mesh.C(), celli)
    {
        const scalar b = bump(height(celli));

        forAll(moments, mi)
        {
            const labelList& order = orders[mi];
            scalar m = 0;

            forAll(numbers, nodei)
            {
                scalar mi2 =
                    b*numbers[nodei]
                   *Foam::pow(masses[nodei], order[0])
                   *Foam::pow(enthalpies[nodei], order[1])
                   *Foam::pow(YCO2[nodei], order[2])
                   *Foam::pow(1 - YCO2[nodei], order[3]);

                for (label cmpt = 0; cmpt < 3; cmpt++)
                {
                    mi2 *= Foam::pow(velocities[nodei][cmpt], order[cmpt + 4]);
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


    // The state of the liquid the kernels read: a dissipation rate, a
    // volume fraction and a shear of its velocity that vary along the
    // column
    const scalar shear = 2;

    volScalarField& epsilon =
        mesh.lookupObjectRef<volScalarField>("epsilon.water");

    volScalarField& alphac = liquid;
    volVectorField& Uc = liquid.U();

    forAll(mesh.C(), celli)
    {
        const scalar y = height(celli);

        epsilon[celli] = 0.01*(1 + 9*y);
        alphac[celli] = 1 - 0.3*y;
        Uc[celli] = vector(shear*mesh.C()[celli].y(), 0, 0);
    }

    epsilon.correctBoundaryConditions();
    alphac.correctBoundaryConditions();
    Uc.correctBoundaryConditions();

    const volScalarField rhoc(liquid.thermo().rho());
    const volScalarField muc(liquid.thermo().mu());
    const scalar sigma = 0.07;
    const scalar magg = mag(g.value());

    // The diameters of the pairs the kernels are checked on, in every cell
    // (but the two at each end for the laminar shear, whose gradient takes
    // the boundary there), and the relative velocity of the nodes
    const scalarList ds({0.5e-3, 1e-3, 2e-3, 4e-3});
    vector Ur(0.01, 0.1, 0);
    const label nCells = mesh.nCells();

    auto relative = [](const scalar a, const scalar b)
    {
        return mag(a - b)/max(mag(b), VSMALL);
    };

    auto largestError = [&]
    (
        populationBalanceSubModels::aggregationKernel& kernel,
        const auto& formula,
        const label first,
        const label last
    )
    {
        kernel.preUpdate();

        scalar largest = 0;

        for (label celli = first; celli < last; celli++)
        {
            forAll(ds, i)
            {
                forAll(ds, j)
                {
                    largest =
                        max
                        (
                            largest,
                            relative
                            (
                                kernel.Ka(ds[i], ds[j], Ur, celli),
                                formula(ds[i], ds[j], celli)
                            )
                        );
                }
            }
        }

        return largest;
    };

    auto coalescenceKernel = [&]
    (
        const word& frequency,
        const word& efficiency,
        const dictionary& coeffs
    )
    {
        dictionary dict(coeffs);
        dict.add("aggregationKernel", "coalescence");
        dict.add("continuousPhase", liquid.name());
        dict.add("frequency", frequency);
        dict.add("efficiency", efficiency);
        dict.add("sigma", sigma);

        return populationBalanceSubModels::aggregationKernel::New(dict, mesh);
    };


    Info<< nl << "Coalescence of Coulaloglou and Tavlarides" << endl;

    {
        const scalar C1 = 2.8;
        const scalar C2 = 1.83e9;

        dictionary frequencyCoeffs;
        frequencyCoeffs.add("C1", C1);

        dictionary coeffs;
        coeffs.add("frequencyCoeffs", frequencyCoeffs);
        coeffs.add("C2", C2);

        autoPtr<populationBalanceSubModels::aggregationKernel> kernel
        (
            coalescenceKernel
            (
                "CoulaloglouTavlarides",
                "CoulaloglouTavlarides",
                coeffs
            )
        );

        auto formula = [&](const scalar di, const scalar dj, const label c)
        {
            const scalar vi = pi*pow3(di)/6.0;
            const scalar vj = pi*pow3(dj)/6.0;
            const scalar alphad = 1 - alphac[c];

            const scalar frequency =
                C1*(Foam::pow(vi, 2.0/3.0) + Foam::pow(vj, 2.0/3.0))
               *Foam::sqrt(Foam::pow(vi, 2.0/9.0) + Foam::pow(vj, 2.0/9.0))
               *Foam::pow(epsilon[c], 1.0/3.0)/(1 + alphad);

            const scalar efficiency =
                Foam::exp
                (
                  - C2*muc[c]*rhoc[c]*epsilon[c]
                   /(sqr(sigma)*Foam::pow(1 + alphad, 3))
                   *pow
                    (
                        Foam::pow(vi, 1.0/3.0)*Foam::pow(vj, 1.0/3.0)
                       /(Foam::pow(vi, 1.0/3.0) + Foam::pow(vj, 1.0/3.0)),
                        4
                    )
                );

            return frequency*efficiency;
        };

        const scalar error = largestError(kernel(), formula, 0, nCells);

        Info<< "    largest relative error of the kernel " << error << endl;

        check
        (
            error < 1e-12,
            "the frequency of the collisions by the turbulence, damped by "
            "the volume fraction of the gas, times the efficiency of the "
            "drainage of the film"
        );
    }


    Info<< nl << "Coalescence of Prince and Blanch" << endl;

    {
        const scalar C1 = 0.356;
        const scalar h0 = 1e-4;
        const scalar hf = 1e-8;

        dictionary coeffs;
        coeffs.add("laminarShear", true);

        autoPtr<populationBalanceSubModels::aggregationKernel> kernel
        (
            coalescenceKernel("PrinceBlanch", "PrinceBlanch", coeffs)
        );

        auto rise = [&](const scalar d, const label c)
        {
            return Foam::sqrt(2.14*sigma/(rhoc[c]*d) + 0.505*magg*d);
        };

        auto formula = [&](const scalar di, const scalar dj, const label c)
        {
            const scalar turbulent =
                C1*pi*sqr(di + dj)*Foam::pow(epsilon[c], 1.0/3.0)
               *Foam::sqrt(Foam::pow(di, 2.0/3.0) + Foam::pow(dj, 2.0/3.0));

            const scalar buoyant =
                pi/4.0*sqr(di + dj)*mag(rise(di, c) - rise(dj, c));

            const scalar laminar = pow3(di + dj)/6.0*shear;

            const scalar rij = di*dj/(di + dj);

            const scalar efficiency =
                Foam::exp
                (
                  - Foam::sqrt(pow3(rij)*rhoc[c]/(16*sigma))*Foam::log(h0/hf)
                   *Foam::pow(epsilon[c], 1.0/3.0)/Foam::pow(rij, 2.0/3.0)
                );

            return (turbulent + buoyant + laminar)*efficiency;
        };

        const scalar error =
            largestError(kernel(), formula, 2, nCells - 2);

        Info<< "    largest relative error of the kernel " << error << endl;

        check
        (
            error < 1e-12,
            "the collisions by the turbulence, by the rise velocities and "
            "by the laminar shear, times the efficiency of the drainage of "
            "the film"
        );
    }


    Info<< nl << "Coalescence of Saffman and Turner" << endl;

    {
        dictionary coeffs;
        coeffs.add("Ceff", 1.0);

        autoPtr<populationBalanceSubModels::aggregationKernel> kernel
        (
            coalescenceKernel("SaffmanTurner", "constant", coeffs)
        );

        auto formula = [&](const scalar di, const scalar dj, const label c)
        {
            return
                0.1618*pow3(di + dj)*Foam::sqrt(epsilon[c]*rhoc[c]/muc[c]);
        };

        const scalar error = largestError(kernel(), formula, 0, nCells);

        Info<< "    largest relative error of the kernel " << error << endl;

        check
        (
            error < 1e-12,
            "the collisions by the strain of the viscous subrange, on the "
            "dissipation rate and the viscosity of the liquid"
        );
    }


    Info<< nl << "Sum of the frequencies of Saffman and Turner and of the "
        << "shear rate" << endl;

    {
        List<dictionary> frequencies(2);
        frequencies[0].add("frequency", "SaffmanTurner");
        frequencies[1].add("frequency", "shearRate");

        dictionary coeffs;
        coeffs.add("Ceff", 1.0);
        coeffs.add("frequencies", frequencies);

        autoPtr<populationBalanceSubModels::aggregationKernel> kernel
        (
            coalescenceKernel("sum", "constant", coeffs)
        );

        auto formula = [&](const scalar di, const scalar dj, const label c)
        {
            return
                0.1618*pow3(di + dj)*Foam::sqrt(epsilon[c]*rhoc[c]/muc[c])
              + pi/4.0*sqr(di + dj)*mag(Ur);
        };

        const scalar error = largestError(kernel(), formula, 0, nCells);

        Info<< "    largest relative error of the kernel " << error << endl;

        check
        (
            error < 1e-12,
            "the sum of the collisions by the strain of the viscous "
            "subrange and by the relative velocity of the nodes, each "
            "frequency from its own sub-dictionary"
        );
    }


    Info<< nl << "Coalescence of Luo" << endl;

    {
        const scalar beta = 2.05;

        dictionary coeffs;
        coeffs.add("Ceff", 1.0);

        autoPtr<populationBalanceSubModels::aggregationKernel> kernel
        (
            coalescenceKernel("Luo", "constant", coeffs)
        );

        auto formula = [&](const scalar di, const scalar dj, const label c)
        {
            return
                pi/4.0*sqr(di + dj)*Foam::sqrt(beta)*Foam::pow(epsilon[c], 1.0/3.0)
               *Foam::sqrt(Foam::pow(di, 2.0/3.0) + Foam::pow(dj, 2.0/3.0));
        };

        const scalar error = largestError(kernel(), formula, 0, nCells);

        Info<< "    largest relative error of the frequency " << error
            << endl;

        check
        (
            error < 1e-12,
            "the cross-section of the collision times the approach velocity "
            "of eddies of the size of the bubbles, sqrt(beta) of the "
            "velocity of each"
        );
    }


    Info<< nl << "Coalescence of Luo, with the drainage of the film" << endl;

    {
        const scalar beta = 2.05;
        const scalar C1 = 1.0;
        const scalar Cvm = 0.5;

        const volScalarField rhod(bubbles.thermo().rho());

        dictionary coeffs;
        coeffs.add("dispersedPhase", bubbles.name());

        autoPtr<populationBalanceSubModels::aggregationKernel> kernel
        (
            coalescenceKernel("Luo", "LuoFilmDrainage", coeffs)
        );

        auto formula = [&](const scalar di, const scalar dj, const label c)
        {
            const scalar xi = di/dj;

            const scalar uij =
                Foam::sqrt(beta)*Foam::pow(epsilon[c], 1.0/3.0)
               *Foam::sqrt(Foam::pow(di, 2.0/3.0) + Foam::pow(dj, 2.0/3.0));

            const scalar frequency = pi/4.0*sqr(di + dj)*uij;

            const scalar efficiency =
                Foam::exp
                (
                  - C1*Foam::sqrt(0.75*(1 + sqr(xi))*(1 + Foam::pow(xi, 3)))
                   /(
                        Foam::sqrt(rhod[c]/rhoc[c] + Cvm)
                       *Foam::pow(1 + xi, 3)
                    )
                   *Foam::sqrt(rhoc[c]*di*sqr(uij)/sigma)
                );

            return frequency*efficiency;
        };

        const scalar error = largestError(kernel(), formula, 0, nCells);

        // The efficiency is the same whichever of the two bubbles is first
        scalar asymmetry = 0;

        forAll(ds, i)
        {
            forAll(ds, j)
            {
                asymmetry =
                    max
                    (
                        asymmetry,
                        relative
                        (
                            kernel->Ka(ds[i], ds[j], Ur, 0),
                            kernel->Ka(ds[j], ds[i], Ur, 0)
                        )
                    );
            }
        }

        Info<< "    largest relative error of the kernel " << error
            << "; of its symmetry in the two bubbles " << asymmetry << endl;

        check
        (
            error < 1e-12 && asymmetry < 1e-12,
            "the collisions by the turbulence times the inertial drainage of "
            "the film in the time of the contact, the same for either bubble "
            "first"
        );
    }


    Info<< nl << "The C1 of the frequency of Prince and Blanch and of the "
        << "efficiency of Luo" << endl;

    {
        const scalar beta = 2.05;
        const scalar Cvm = 0.5;
        const scalar C1Frequency = 0.5;
        const scalar C1Efficiency = 2;

        const volScalarField rhod(bubbles.thermo().rho());

        auto rise = [&](const scalar d, const label c)
        {
            return Foam::sqrt(2.14*sigma/(rhoc[c]*d) + 0.505*magg*d);
        };

        // The kernel of the frequency with C1f and the efficiency with C1e
        auto kernelFormula = [&](const scalar C1f, const scalar C1e)
        {
            return [&, C1f, C1e]
            (
                const scalar di,
                const scalar dj,
                const label c
            )
            {
                const scalar frequency =
                    C1f*pi*sqr(di + dj)*Foam::pow(epsilon[c], 1.0/3.0)
                   *Foam::sqrt
                    (
                        Foam::pow(di, 2.0/3.0) + Foam::pow(dj, 2.0/3.0)
                    )
                  + pi/4.0*sqr(di + dj)*mag(rise(di, c) - rise(dj, c));

                const scalar xi = di/dj;

                const scalar uij =
                    Foam::sqrt(beta)*Foam::pow(epsilon[c], 1.0/3.0)
                   *Foam::sqrt
                    (
                        Foam::pow(di, 2.0/3.0) + Foam::pow(dj, 2.0/3.0)
                    );

                const scalar efficiency =
                    Foam::exp
                    (
                      - C1e
                       *Foam::sqrt(0.75*(1 + sqr(xi))*(1 + Foam::pow(xi, 3)))
                       /(
                            Foam::sqrt(rhod[c]/rhoc[c] + Cvm)
                           *Foam::pow(1 + xi, 3)
                        )
                       *Foam::sqrt(rhoc[c]*di*sqr(uij)/sigma)
                    );

                return frequency*efficiency;
            };
        };

        auto C1Dict = [](const scalar C1)
        {
            dictionary dict;
            dict.add("C1", C1);
            return dict;
        };

        // Each model with its own C1
        dictionary ownCoeffs;
        ownCoeffs.add("dispersedPhase", bubbles.name());
        ownCoeffs.add("frequencyCoeffs", C1Dict(C1Frequency));
        ownCoeffs.add("efficiencyCoeffs", C1Dict(C1Efficiency));

        autoPtr<populationBalanceSubModels::aggregationKernel> own
        (
            coalescenceKernel("PrinceBlanch", "LuoFilmDrainage", ownCoeffs)
        );

        const scalar ownError =
            largestError
            (
                own(),
                kernelFormula(C1Frequency, C1Efficiency),
                0,
                nCells
            );

        // A C1 of the dictionary of the kernel alone, which both take, and
        // one beside the C1 of the frequency, which the efficiency takes
        dictionary sharedCoeffs;
        sharedCoeffs.add("dispersedPhase", bubbles.name());
        sharedCoeffs.add("C1", C1Frequency);

        autoPtr<populationBalanceSubModels::aggregationKernel> shared
        (
            coalescenceKernel("PrinceBlanch", "LuoFilmDrainage", sharedCoeffs)
        );

        dictionary mixedCoeffs;
        mixedCoeffs.add("dispersedPhase", bubbles.name());
        mixedCoeffs.add("C1", C1Efficiency);
        mixedCoeffs.add("frequencyCoeffs", C1Dict(C1Frequency));

        autoPtr<populationBalanceSubModels::aggregationKernel> mixed
        (
            coalescenceKernel("PrinceBlanch", "LuoFilmDrainage", mixedCoeffs)
        );

        const scalar sharedError =
            max
            (
                largestError
                (
                    shared(),
                    kernelFormula(C1Frequency, C1Frequency),
                    0,
                    nCells
                ),
                largestError
                (
                    mixed(),
                    kernelFormula(C1Frequency, C1Efficiency),
                    0,
                    nCells
                )
            );

        Info<< "    largest relative error of the kernel with the C1 of "
            << "each model in its own sub-dictionary " << ownError
            << ", with a C1 of the dictionary of the kernel " << sharedError
            << endl;

        check
        (
            ownError < 1e-12,
            "the frequency and the efficiency take the C1 of their own "
            "sub-dictionaries, " + Foam::name(C1Frequency) + " and "
          + Foam::name(C1Efficiency)
        );

        check
        (
            sharedError < 1e-12,
            "a C1 of the dictionary of the kernel goes to each model whose "
            "sub-dictionary has none"
        );
    }


    Info<< nl << "Coalescence of Lehr, Millies and Mewes" << endl;

    {
        const scalar uCrit = 0.08;
        const scalar alphaMax = 0.6;

        // A relative velocity of the nodes below the critical one, so that
        // the characteristic velocity of the pairs falls on both sides of it
        const vector UrOthers(Ur);
        Ur = vector(0.005, 0.02, 0);

        dictionary coeffs;

        autoPtr<populationBalanceSubModels::aggregationKernel> kernel
        (
            coalescenceKernel("LehrMilliesMewes", "LehrMilliesMewes", coeffs)
        );

        label nBelow = 0;
        label nAbove = 0;

        auto formula = [&](const scalar di, const scalar dj, const label c)
        {
            const scalar uChar =
                max
                (
                    Foam::sqrt(2.0)*Foam::pow(epsilon[c], 1.0/3.0)
                   *Foam::sqrt
                    (
                        Foam::pow(di, 2.0/3.0) + Foam::pow(dj, 2.0/3.0)
                    ),
                    mag(Ur)
                );

            uChar < uCrit ? nBelow++ : nAbove++;

            const scalar alphad = 1 - alphac[c];

            return
                pi/4.0*sqr(di + dj)*min(uChar, uCrit)
               *Foam::exp
                (
                  - sqr
                    (
                        Foam::pow(alphaMax, 1.0/3.0)
                       /Foam::pow(alphad, 1.0/3.0)
                      - 1
                    )
                );
        };

        const scalar error = largestError(kernel(), formula, 0, nCells);

        Info<< "    largest relative error of the kernel " << error << ", "
            << nBelow << " pairs and cells below the critical velocity and "
            << nAbove << " above" << endl;

        Ur = UrOthers;

        check
        (
            error < 1e-12 && nBelow > 0 && nAbove > 0,
            "the cross-section of the collision times the characteristic "
            "velocity, no more than the critical one, over the packing of the "
            "bubbles"
        );
    }


    Info<< nl << "Breakup of Laakkonen, Alopaeus and Aittamaa" << endl;

    dictionary breakupDict;
    breakupDict.add("breakupKernel", "LaakkonenAlopaeusAittamaa");
    breakupDict.add("continuousPhase", liquid.name());
    breakupDict.add("sigma", sigma);

    {
        dictionary daughters;
        daughters.add("daughterDistribution", "uniform");
        breakupDict.add("daughterDistribution", daughters);
    }

    autoPtr<populationBalanceSubModels::breakupKernel> breakup
    (
        populationBalanceSubModels::breakupKernel::New(breakupDict, mesh)
    );

    breakup->preUpdate();

    {
        const scalar C1 = 6.0;
        const scalar C2 = 0.04;
        const scalar C3 = 0.01;
        const scalar rhod = 1.2;

        scalar largest = 0;

        forAll(mesh.C(), celli)
        {
            forAll(ds, i)
            {
                const scalar d = ds[i];
                const scalar e = epsilon[celli];

                const scalar expected =
                    C1*Foam::pow(e, 1.0/3.0)
                   *Foam::erfc
                    (
                        Foam::sqrt
                        (
                            C2*sigma
                           /(rhoc[celli]*Foam::pow(e, 2.0/3.0)*Foam::pow(d, 5.0/3.0))
                          + C3*muc[celli]
                           /(
                                Foam::sqrt(rhoc[celli]*rhod)*Foam::pow(e, 1.0/3.0)
                               *Foam::pow(d, 4.0/3.0)
                            )
                        )
                    );

                largest =
                    max
                    (
                        largest,
                        relative
                        (
                            breakup->nodeKb
                            (
                                rhod*pi*pow3(d)/6.0,
                                d,
                                rhod,
                                celli
                            ),
                            expected
                        )
                    );
            }
        }

        Info<< "    largest relative error of the frequency " << largest
            << endl;

        check
        (
            largest < 1e-12,
            "the eddies of the size of a bubble break it where their stress "
            "overcomes its surface tension and the viscous resistance"
        );
    }


    Info<< nl << "Breakup of bubbles that carry their enthalpy, composition "
        << "and velocity" << endl;

    {
        // The orders of the conserved moments: the mass, the enthalpy, the
        // two species and the three components of the momentum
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

        scalar largest = 0;
        scalar numberError = 0;
        label nCellsWithBubbles = 0;

        forAll(mesh.C(), celli)
        {
            if (bump(height(celli)) < 1e-6)
            {
                continue;
            }

            nCellsWithBubbles++;

            // The scale of the source of every conserved moment, what the
            // breakups carry of it, and the number of bubbles they add
            scalarList scale(conserved.size(), Zero);
            scalar added = 0;

            forAll(quadrature.nodes(), nodei)
            {
                const volVelocityNode& node = quadrature.nodes()[nodei];
                const scalar n = node.weight()[celli];
                const scalar m = node.abscissae()[0][celli];
                const scalar d = node.d(celli, m);

                const scalar rate =
                    n*breakup->nodeKb(m, d, node.rho(celli), celli);

                added += rate;

                const scalarList values
                ({
                    1.0,
                    mag(node.abscissae()[1][celli]),
                    node.abscissae()[2][celli],
                    node.abscissae()[3][celli],
                    mag(node.velocityAbscissae()[celli].x()),
                    mag(node.velocityAbscissae()[celli].y()),
                    mag(node.velocityAbscissae()[celli].z())
                });

                forAll(scale, k)
                {
                    scale[k] += rate*m*values[k];
                }
            }

            forAll(conserved, k)
            {
                largest =
                    max
                    (
                        largest,
                        mag
                        (
                            breakup->breakupSource
                            (
                                conserved[k],
                                celli,
                                quadrature
                            )
                        )
                       /max(scale[k], VSMALL)
                    );
            }

            const scalar numberSource =
                breakup->breakupSource
                (
                    labelList({0, 0, 0, 0, 0, 0, 0}),
                    celli,
                    quadrature
                );

            numberError =
                max(numberError, relative(numberSource, added));
        }

        Info<< "    in " << nCellsWithBubbles << " cells with bubbles: "
            << "largest source of a conserved moment, relative to what the "
            << "breakups carry, " << largest << "; relative error of the "
            << "bubbles added " << numberError << endl;

        check
        (
            nCellsWithBubbles > 0 && largest < 1e-13,
            "breakup conserves the mass, the enthalpy, every species and the "
            "momentum of the bubbles"
        );

        check
        (
            numberError < 1e-12,
            "every breakup into two makes one bubble more"
        );
    }


    Info<< nl << "The share of the cells on which the sources act" << endl;

    {
        // No sources below 0.4 of the height of the column, all of them
        // above, the bubbles on both sides
        volScalarField sourceShare
        (
            IOobject
            (
                IOobject::groupName("sourceShare", bubbles.name()),
                runTime.timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE
            ),
            mesh,
            dimensionedScalar(dimless, 1)
        );

        forAll(mesh.C(), celli)
        {
            sourceShare[celli] = pos0(height(celli) - 0.4);
        }

        label numberMoment = -1;

        forAll(orders, mi)
        {
            if (sum(orders[mi]) == 0)
            {
                numberMoment = mi;
            }
        }

        PtrList<scalarField> before(moments.size());

        forAll(moments, mi)
        {
            before.set(mi, new scalarField(moments[mi].primitiveField()));
        }

        runTime++;
        bubbles.integrateSources();

        scalar largestUnshared = 0;
        scalar smallestShared = GREAT;
        label nShared = 0;
        label nUnshared = 0;

        forAll(mesh.C(), celli)
        {
            if (bump(height(celli)) < 1e-6)
            {
                continue;
            }

            if (sourceShare[celli] < 0.5)
            {
                nUnshared++;

                forAll(moments, mi)
                {
                    largestUnshared =
                        max
                        (
                            largestUnshared,
                            relative(moments[mi][celli], before[mi][celli])
                        );
                }
            }
            else
            {
                nShared++;

                smallestShared =
                    min
                    (
                        smallestShared,
                        relative
                        (
                            moments[numberMoment][celli],
                            before[numberMoment][celli]
                        )
                    );
            }
        }

        Info<< "    over a step of " << runTime.deltaTValue() << " s: the "
            << "largest relative change of a moment where the share is zero "
            << largestUnshared << " (" << nUnshared << " cells); the "
            << "smallest of the number of bubbles where it is one "
            << smallestShared << " (" << nShared << " cells)" << endl;

        check
        (
            nUnshared > 0 && largestUnshared < 1e-12,
            "where the share is zero, the moments stay as they were"
        );

        check
        (
            nShared > 0 && smallestShared > 1e-6,
            "where it is one, coalescence and breakup change the number of "
            "bubbles"
        );
    }

    Info<< nl << nTested - nFailed << " of " << nTested << " checks passed"
        << nl << endl;

    return nFailed ? 1 : 0;
}


// ************************************************************************* //
