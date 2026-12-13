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
    Test-BubbleNucleation

Description
    Checks the nucleation of bubbles from a supersaturated liquid in
    kineticBubbleFoam: the rates and diameters of the nucleation
    models, and the moments the nuclei add to the bubbles.

    - Supersaturation model: the rate is C (S - S_c)^n above the threshold
      (to 1e-14) and zero at or below it; the critical diameter is
      4 sigma/((S - 1) p) (to 1e-14), held to the smallest and the largest
      diameter of the bubbles where it lies outside them, which the model
      reports; a fixed diameter is the one given.
    - Classical theory: the factor phi of the spherical cap of the contact
      angle is 1, 1/2 and 0 at 0, 90 and 180 degrees (to 1e-15) and its
      formula at 150 degrees. The rate is
      \f[
          J = N_L f_0 \exp\left(-\frac{16 \pi \sigma^3 \phi}
              {3 k T ((S - 1) p)^2}\right),
      \f]
      N_L the dissolved molecules per unit volume, against this formula
      (to 1e-12) over supersaturations, pressures and temperatures,
      homogeneous, with a contact angle or with phi given, and with the
      frequency factor of Blander and Katz or one given. There are no
      nuclei at or below saturation; homogeneous nucleation of carbon
      dioxide at atmospheric pressure gives less than 1e-30 1/m^3/s at
      S = 2 and more than 1 at S = 1500; the rate does not decrease with
      the supersaturation.
    - Nuclei joining the bubbles: bubbles of carbon dioxide and nitrogen of
      1, 2 and 3 mm, carrying enthalpy, composition and velocity, along a
      cosine bump of a column of cells, the cells beyond it empty, receive
      1e6 1/m^3/s nuclei of 0.2 mm of pure carbon dioxide at 300 K. Every
      moment gains N dt m^k h^a u^c of the nuclei (to 1e-12 of the larger of
      the moment and the gain), the moments of nitrogen nothing. The higher
      moments of a species on the size, which the clipping of the
      compositions to [0, 1] in the inversion leaves to the closure, are
      reported, not checked. In the cells without bubbles the node of
      largest weight has the number, mass, composition, temperature,
      diameter and velocity of the nuclei (to 1e-10).

    Run from the case directory.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "continuousPhase.H"
#include "dispersedPhase.H"
#include "basicSpecieMixture.H"
#include "bubbleNucleationModel.H"
#include "classicalNucleation.H"
#include "unitConversion.H"
#include "fundamentalConstants.H"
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

    auto relative = [](const scalar a, const scalar b)
    {
        return mag(a - b)/max(mag(b), VSMALL);
    };

    const scalar pi = constant::mathematical::pi;


    Info<< nl << "The supersaturation model" << endl;

    {
        const scalar C = 1e9;
        const scalar Sc = 1.5;
        const scalar n = 2;
        const scalar sigma = 0.07;
        const scalar p = 1e5;
        const scalar dMin = 1e-5;
        const scalar dMax = 1e-2;

        dictionary dict;
        dict.add("type", "supersaturation");
        dict.add("species", "CO2");
        dict.add("C", C);
        dict.add("Sc", Sc);
        dict.add("n", n);
        dict.add("diameter", "critical");
        dict.add("sigma", sigma);

        autoPtr<interfacialTransfer::bubbleNucleationModel> model
        (
            interfacialTransfer::bubbleNucleationModel::New(dict)
        );

        scalar rateError = 0;
        scalar belowRate = 0;

        for (const scalar S : {0.5, 1.0, 1.2, 1.5, 1.6, 2.0, 5.0, 50.0})
        {
            const scalar expected =
                S > Sc ? C*Foam::pow(S - Sc, n) : scalar(0);

            if (expected > 0)
            {
                rateError =
                    max
                    (
                        rateError,
                        relative(model->J(S, p, 300, 1, 44.01), expected)
                    );
            }
            else
            {
                belowRate =
                    max(belowRate, mag(model->J(S, p, 300, 1, 44.01)));
            }
        }

        Info<< "    largest relative error of the rate " << rateError
            << "; largest rate at or below the threshold " << belowRate
            << endl;

        check
        (
            rateError < 1e-14 && belowRate == 0,
            "the rate is C (S - Sc)^n above the threshold and nothing at or "
            "below it"
        );

        // The critical diameter where it lies within the limits, and the
        // limits where it does not: a high supersaturation gives nuclei
        // below the smallest bubbles, one close to saturation nuclei beyond
        // the largest
        bool clamped = false;
        const scalar S = 1.02;
        const scalar dCritical = model->diameter(S, p, dMin, dMax, clamped);
        const scalar dExpected = 4*sigma/((S - 1)*p);
        const bool inside = !clamped;

        bool clampedHigh = false;
        const scalar dHigh = model->diameter(1e3, p, dMin, dMax, clampedHigh);

        bool clampedLow = false;
        const scalar dLow = model->diameter(1.00001, p, dMin, dMax, clampedLow);

        Info<< "    critical diameter at S = 1.02: " << dCritical << " m, "
            << "expected " << dExpected << "; at S = 1000: " << dHigh
            << " m; at S = 1.00001: " << dLow << " m" << endl;

        check
        (
            inside && relative(dCritical, dExpected) < 1e-14,
            "the critical diameter is 4 sigma/((S - 1) p)"
        );

        check
        (
            clampedHigh && dHigh == dMin && clampedLow && dLow == dMax,
            "the critical diameter is held to the smallest and the largest "
            "diameter of the bubbles, and says so"
        );

        dictionary fixedDict(dict);
        fixedDict.set("diameter", "fixed");
        fixedDict.add("d", 2e-4);

        autoPtr<interfacialTransfer::bubbleNucleationModel> fixedModel
        (
            interfacialTransfer::bubbleNucleationModel::New(fixedDict)
        );

        bool clampedFixed = true;

        check
        (
            fixedModel->diameter(3.0, p, dMin, dMax, clampedFixed) == 2e-4
         && !clampedFixed,
            "the fixed diameter is the one given"
        );
    }


    Info<< nl << "The classical theory of nucleation" << endl;

    {
        typedef interfacialTransfer::bubbleNucleationModels::classical
            classicalModel;

        const scalar sigma = 0.072;
        const scalar W = 44.01;
        const scalar kB = constant::physicoChemical::k.value();
        const scalar NA = constant::physicoChemical::NA.value();
        const scalar m = W/(1e3*NA);

        // The factor of the spherical cap of a contact angle measured
        // through the liquid, (2 - cos theta)(1 + cos theta)^2/4: one
        // (homogeneous) on a surface the liquid wets, a half at a right
        // angle, zero where the gas wets it
        const scalar phi150 =
            (2 - Foam::cos(degToRad(150.0)))
           *sqr(1 + Foam::cos(degToRad(150.0)))/4;

        Info<< "    phi at 0, 90, 150 and 180 degrees: "
            << classicalModel::phi(0) << " " << classicalModel::phi(90)
            << " " << classicalModel::phi(150) << " "
            << classicalModel::phi(180) << endl;

        check
        (
            mag(classicalModel::phi(0) - 1) < 1e-15
         && mag(classicalModel::phi(90) - 0.5) < 1e-15
         && relative(classicalModel::phi(150), phi150) < 1e-14
         && mag(classicalModel::phi(180)) < 1e-15,
            "the barrier of a surface is that of the cap of its contact "
            "angle, whole where the liquid wets it, none where the gas does"
        );

        auto makeModel = [&](const word& key, const scalar value)
        {
            dictionary dict;
            dict.add("type", "classical");
            dict.add("species", "CO2");
            dict.add("sigma", sigma);
            dict.add("diameter", "critical");

            if (key.size())
            {
                dict.add(key, value);
            }

            return interfacialTransfer::bubbleNucleationModel::New(dict);
        };

        const autoPtr<interfacialTransfer::bubbleNucleationModel>
            homogeneous(makeModel("", 0));

        const autoPtr<interfacialTransfer::bubbleNucleationModel>
            byAngle(makeModel("contactAngle", 150));

        const autoPtr<interfacialTransfer::bubbleNucleationModel>
            byPhi(makeModel("phi", phi150));

        const autoPtr<interfacialTransfer::bubbleNucleationModel>
            byF0(makeModel("f0", 1e11));

        // The rate from its formula: the dissolved molecules c/m, the
        // frequency factor, and the barrier of the critical nucleus, whose
        // excess pressure is (S - 1) p
        auto expected = [&]
        (
            const scalar S,
            const scalar p,
            const scalar T,
            const scalar c,
            const scalar phi,
            const scalar f0
        )
        {
            if (S <= 1)
            {
                return scalar(0);
            }

            const scalar dp = (S - 1)*p;

            return
                c/m*f0
               *Foam::exp
                (
                   -16*pi*pow3(sigma)*phi/(3*sqr(dp)*kB*T)
                );
        };

        const scalar f0BK = Foam::sqrt(2*sigma/(pi*m));

        scalar rateError = 0;
        label nPositive = 0;

        for (const scalar S : {3.0, 10.0, 30.0, 300.0, 1500.0, 3000.0})
        {
            for (const scalar p : {1e5, 3e5})
            {
                for (const scalar T : {280.0, 300.0, 340.0})
                {
                    const scalar c = 1.5*S;

                    const scalar J0 = homogeneous->J(S, p, T, c, W);
                    const scalar J1 = byAngle->J(S, p, T, c, W);
                    const scalar J2 = byPhi->J(S, p, T, c, W);
                    const scalar J3 = byF0->J(S, p, T, c, W);

                    const scalar E0 = expected(S, p, T, c, 1, f0BK);
                    const scalar E1 = expected(S, p, T, c, phi150, f0BK);
                    const scalar E3 = expected(S, p, T, c, 1, 1e11);

                    for
                    (
                        const auto& pair
                      : {
                            std::pair<scalar, scalar>(J0, E0),
                            std::pair<scalar, scalar>(J1, E1),
                            std::pair<scalar, scalar>(J2, E1),
                            std::pair<scalar, scalar>(J3, E3)
                        }
                    )
                    {
                        if (pair.second > 1e-300)
                        {
                            nPositive++;
                            rateError =
                                max
                                (
                                    rateError,
                                    relative(pair.first, pair.second)
                                );
                        }
                        else
                        {
                            rateError = max(rateError, mag(pair.first));
                        }
                    }
                }
            }
        }

        Info<< "    largest relative error of the rate " << rateError
            << " over " << nPositive << " rates that do not vanish" << endl;

        check
        (
            nPositive > 0 && rateError < 1e-12,
            "the rate is N_L f0 exp(-16 pi sigma^3 phi/(3 k T ((S - 1) p)^2)), "
            "with the frequency factor of Blander and Katz or the one given, "
            "the barrier of the contact angle or of phi"
        );

        check
        (
            homogeneous->J(1.0, 1e5, 300, 1.5, W) == 0
         && homogeneous->J(0.5, 1e5, 300, 0.75, W) == 0
         && byAngle->J(1.0, 1e5, 300, 1.5, W) == 0,
            "no nuclei at or below saturation"
        );

        // Homogeneous nucleation of carbon dioxide in water at atmospheric
        // pressure needs a supersaturation of order a thousand
        const scalar J2 = homogeneous->J(2, 1e5, 300, 3, W);
        const scalar J1500 = homogeneous->J(1500, 1e5, 300, 2250, W);

        Info<< "    homogeneous rate at S = 2: " << J2 << ", at S = 1500: "
            << J1500 << " 1/m^3/s" << endl;

        check
        (
            J2 < 1e-30 && J1500 > 1,
            "homogeneous nucleation needs a supersaturation of a thousand"
        );

        // The rate grows strictly with the supersaturation wherever it is
        // positive; at the lowest supersaturations it underflows to zero
        bool increasing = true;
        scalar last = 0;

        for (label i = 0; i < 50; i++)
        {
            const scalar S = 50 + 10*i;
            const scalar J = byAngle->J(S, 1e5, 300, 1.5*S, W);

            increasing = increasing && (J > last || (J == 0 && last == 0));
            last = J;
        }

        check
        (
            increasing && last > 0,
            "the rate grows with the supersaturation"
        );
    }


    Info<< nl << "Nuclei joining the bubbles" << endl;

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

            forAll(diameters, nodei)
            {
                const scalar V = pi/6.0*pow3(diameters[nodei]);
                const scalar Y1 = YCO2[nodei];
                const scalar mass =
                    p0/(RR*temperatures[nodei]*(Y1/W[0] + (1 - Y1)/W[1]))*V;
                const scalar h =
                    (Y1*Cps[0] + (1 - Y1)*Cps[1])
                   *(temperatures[nodei] - Tstd);

                scalar term =
                    b*alphas[nodei]/V
                   *Foam::pow(mass, order[0])
                   *Foam::pow(h, order[1])
                   *Foam::pow(Y1, order[2])
                   *Foam::pow(1 - Y1, order[3]);

                for (label cmpt = 0; cmpt < 3; cmpt++)
                {
                    term *= Foam::pow(velocities[nodei][cmpt], order[cmpt + 4]);
                }

                m += term;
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

    // The nuclei: 0.2 mm bubbles of carbon dioxide at 300 K, at the velocity
    // of the liquid, at the rate 1e6 1/m^3/s
    const scalar TL = 300;
    const scalar dN = 2e-4;
    const scalar rhoN = p0*W[0]/(RR*TL);
    const scalar mN = rhoN*pi/6.0*pow3(dN);
    const scalar hN = Cps[0]*(TL - Tstd);
    const vector UL(0, 0.1, 0.02);
    const scalar rate = 1e6;
    const scalar deltaT = runTime.deltaTValue();

    const volScalarField N
    (
        volScalarField::New
        (
            "N",
            mesh,
            dimensionedScalar(inv(dimVolume*dimTime), rate)
        )
    );

    const volScalarField m
    (
        volScalarField::New("m", mesh, dimensionedScalar(dimMass, mN))
    );

    const volScalarField h
    (
        volScalarField::New
        (
            "h",
            mesh,
            dimensionedScalar(dimEnergy/dimMass, hN)
        )
    );

    const volVectorField U
    (
        volVectorField::New("U", mesh, dimensionedVector(dimVelocity, UL))
    );

    PtrList<scalarField> before(moments.size());

    forAll(moments, mi)
    {
        before.set(mi, new scalarField(moments[mi].primitiveField()));
    }

    bubbles.nucleate(N, m, "CO2", h, U);

    // Every moment gains what the nuclei carry. The inversion clips the
    // compositions of the nodes to [0, 1] and keeps the lowest moment of
    // every species, so that the moments of a species of order two or more
    // in the size are those of the closure, not the sum of the two
    // populations: they are reported, every other moment is checked
    scalar momentError = 0;
    scalar closureError = 0;

    forAll(moments, mi)
    {
        const labelList& order = orders[mi];

        scalar gain =
            rate*deltaT*Foam::pow(mN, order[0])*Foam::pow(hN, order[1])
           *(order[3] > 0 ? 0 : 1);

        for (label cmpt = 0; cmpt < 3; cmpt++)
        {
            gain *= Foam::pow(UL[cmpt], order[cmpt + 4]);
        }

        const bool closure = (order[2] > 0 || order[3] > 0) && order[0] > 1;
        scalar& error = closure ? closureError : momentError;

        forAll(mesh.C(), celli)
        {
            const scalar expected = before[mi][celli] + gain;

            error =
                max
                (
                    error,
                    mag(moments[mi][celli] - expected)
                   /max(max(mag(before[mi][celli]), mag(gain)), VSMALL)
                );
        }
    }

    Info<< "    largest error of a moment against what it had and what the "
        << "nuclei carry, relative to the larger of the two " << momentError
        << "; of a higher moment of a species on the size, the closure's, "
        << closureError << endl;

    check
    (
        momentError < 1e-12,
        "every moment gains the number, mass, enthalpy, carbon dioxide and "
        "momentum of the nuclei, and nothing of nitrogen, but for the higher "
        "moments of the species on the size, the closure's"
    );

    // Where there were no bubbles, the node of largest weight has the state
    // of the nuclei
    label nEmpty = 0;
    scalar nucleusError = 0;

    forAll(mesh.C(), celli)
    {
        if (bumpOf(celli) > 0)
        {
            continue;
        }

        nEmpty++;

        label largest = 0;

        forAll(quadrature.nodes(), nodei)
        {
            if
            (
                quadrature.nodes()[nodei].weight()[celli]
              > quadrature.nodes()[largest].weight()[celli]
            )
            {
                largest = nodei;
            }
        }

        const volVelocityNode& node = quadrature.nodes()[largest];

        const scalarList errors
        ({
            relative(node.weight()[celli], rate*deltaT),
            relative(node.abscissae()[0][celli], mN),
            mag(bubbles.Y(largest, 0)[celli] - 1),
            relative(bubbles.T(largest)[celli], TL),
            relative(bubbles.d(largest)[celli], dN),
            mag(node.velocityAbscissae()[celli] - UL)/mag(UL)
        });

        nucleusError = max(nucleusError, max(errors));
    }

    Info<< "    in " << nEmpty << " cells without bubbles: the largest error "
        << "of the number, mass, composition, temperature, diameter and "
        << "velocity of the bubbles against those of the nuclei "
        << nucleusError << endl;

    check
    (
        nEmpty > 0 && nucleusError < 1e-10,
        "where there were no bubbles, the bubbles are the nuclei"
    );

    Info<< nl << nTested - nFailed << " of " << nTested << " checks passed"
        << nl << endl;

    return nFailed ? 1 : 0;
}


// ************************************************************************* //
