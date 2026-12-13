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
    Test-LuoSvendsen

Description
    Checks the breakup kernel and the daughter distribution of Luo and
    Svendsen (1996) for air bubbles in water, in a row of cells whose
    dissipation rate goes from 1e-4 to 100 m2/s3 and whose volume fraction
    of water from 1 to 0.6, on diameters from 0.05 to 20 mm.

    - The frequency and the moments of the daughter distribution against
      the integrals of the paper evaluated here independently, by adaptive
      Simpson quadrature of the integral over the eddy size in ln(xi)
      nested in that over the volume fraction in f^(1/3), to a relative
      1e-11. With the 20 nodes of the defaults the quadrature of the model
      is within 2e-4 of the frequency and 1e-5 of the moments over the
      range of the parameters it is meant for (LuoSvendsenBreakup), and the
      tolerances are 1e-3 and 1e-4; with 64 nodes it is within 4e-8 and
      3e-9, and the tolerances are 1e-7 and 1e-8.
    - The integral over the eddy size against its closed form in the
      incomplete gamma functions of OpenFOAM (Math::incGammaRatio_Q), the
      form of Bannari et al. (2008) that the header of OpenFOAM's
      LuoSvendsen gives, with all three of its terms, to 1e-7, above the
      precision of the series and the continued fraction of the incomplete
      gamma functions, 1e-8.
    - The daughter distribution of Figure 1 of the paper (2 omega over the
      integral of omega, air-water, 3 and 6 mm, 0.5 and 1 m2/s3) and the
      specific breakup rate of its Figure 5, both read off the figures, to
      5%: the precision of the reading and the surface tension the paper
      does not give, taken as 0.072 N/m. Figure 5 plots the integral of
      omega over f from 0 to 1, twice the frequency of Eq. 28.
    - Two daughters per breakup and the volume of the parent conserved, on
      a length and on a volume coordinate, to round-off, 1e-12, including a
      parent smaller than the smallest eddy, whose frequency is zero.
    - The source of the population balance on a quadrature of three
      diameters, the sum over the nodes of the frequency times the moments
      of the daughters less the moment of the parent, to 1e-12, which
      conserves the volume and adds one particle per breakup.
    - The daughter distribution takes the entries of the kernel that holds
      it, gives the same moments with entries of its own under another
      kernel, and the moments of a parent do not depend on the parents
      evaluated before it.

    Run from the case directory.

    References
    \verbatim
        "Theoretical model for drop and bubble breakup in turbulent
        dispersions"
        H Luo, H F Svendsen
        AIChE Journal
        Volume 42, Issue 5, Pages 1225-1233, 1996

        "Three-dimensional mathematical modeling of dispersed two-phase flow
        using class method of population balance in bubble columns"
        R Bannari, F Kerdouss, B Selma, A Bannari, P Proulx
        Computers and Chemical Engineering
        Volume 32, Issue 12, Pages 3224-3237, 2008
    \endverbatim

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "rhoThermo.H"
#include "turbulentFluidThermoModel.H"
#include "quadratureApproximations.H"
#include "breakupKernel.H"
#include "daughterDistribution.H"
#include "LuoSvendsenBreakup.H"
#include "MathFunctions.H"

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
    const scalar tolerance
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


//- One step of adaptive Simpson quadrature on [a, b], with the criterion
//  of Lyness and the Richardson correction
template<class Function>
scalar simpsonStep
(
    const Function& g,
    const scalar a,
    const scalar b,
    const scalar ga,
    const scalar gm,
    const scalar gb,
    const scalar whole,
    const scalar tolerance,
    const label depth
)
{
    const scalar m = 0.5*(a + b);
    const scalar lm = 0.5*(a + m);
    const scalar rm = 0.5*(m + b);
    const scalar glm = g(lm);
    const scalar grm = g(rm);

    const scalar left = (m - a)/6*(ga + 4*glm + gm);
    const scalar right = (b - m)/6*(gm + 4*grm + gb);
    const scalar delta = left + right - whole;

    if (depth <= 0 || mag(delta) <= 15*tolerance)
    {
        return left + right + delta/15;
    }

    return
        simpsonStep(g, a, m, ga, glm, gm, left, 0.5*tolerance, depth - 1)
      + simpsonStep(g, m, b, gm, grm, gb, right, 0.5*tolerance, depth - 1);
}


//- Integral of g on [a, b] to a relative tolerance: a composite rule of 64
//  panels sets the scale, and each panel is refined adaptively
template<class Function>
scalar integrate
(
    const Function& g,
    const scalar a,
    const scalar b,
    const scalar relTol
)
{
    const label nPanels = 64;
    const scalar h = (b - a)/nPanels;

    scalarList x(2*nPanels + 1);
    scalarList gx(2*nPanels + 1);

    forAll(x, i)
    {
        x[i] = a + 0.5*h*i;
        gx[i] = g(x[i]);
    }

    scalarList panels(nPanels);
    scalar total = 0;

    forAll(panels, i)
    {
        panels[i] = h/6*(gx[2*i] + 4*gx[2*i + 1] + gx[2*i + 2]);
        total += mag(panels[i]);
    }

    if (total == 0)
    {
        return 0;
    }

    const scalar tolerance = relTol*total/nPanels;

    scalar sum = 0;

    forAll(panels, i)
    {
        sum +=
            simpsonStep
            (
                g,
                x[2*i], x[2*i + 2],
                gx[2*i], gx[2*i + 1], gx[2*i + 2],
                panels[i], tolerance, 60
            );
    }

    return sum;
}


//- One step of adaptive Simpson quadrature of a vector of integrands on
//  [a, b], refined until every component meets its tolerance
template<class Function>
scalarList simpsonStepList
(
    const Function& g,
    const scalar a,
    const scalar b,
    const scalarList& ga,
    const scalarList& gm,
    const scalarList& gb,
    const scalarList& whole,
    const scalarList& tolerance,
    const label depth
)
{
    const scalar m = 0.5*(a + b);
    const scalarList glm(g(0.5*(a + m)));
    const scalarList grm(g(0.5*(m + b)));

    scalarList left(whole.size());
    scalarList right(whole.size());
    scalarList result(whole.size());

    bool converged = true;

    forAll(whole, c)
    {
        left[c] = (m - a)/6*(ga[c] + 4*glm[c] + gm[c]);
        right[c] = (b - m)/6*(gm[c] + 4*grm[c] + gb[c]);

        const scalar delta = left[c] + right[c] - whole[c];

        result[c] = left[c] + right[c] + delta/15;
        converged = converged && mag(delta) <= 15*tolerance[c];
    }

    if (depth <= 0 || converged)
    {
        return result;
    }

    scalarList halfTolerance(tolerance);

    forAll(halfTolerance, c)
    {
        halfTolerance[c] *= 0.5;
    }

    scalarList sum
    (
        simpsonStepList
        (
            g, a, m, ga, glm, gm, left, halfTolerance, depth - 1
        )
    );

    const scalarList rightSum
    (
        simpsonStepList
        (
            g, m, b, gm, grm, gb, right, halfTolerance, depth - 1
        )
    );

    forAll(sum, c)
    {
        sum[c] += rightSum[c];
    }

    return sum;
}


//- Integrals of a vector of integrands on [a, b] to a relative tolerance
//  each, as integrate
template<class Function>
scalarList integrateList
(
    const Function& g,
    const scalar a,
    const scalar b,
    const scalar relTol
)
{
    const label nPanels = 64;
    const scalar h = (b - a)/nPanels;

    List<scalarList> gx(2*nPanels + 1);

    forAll(gx, i)
    {
        gx[i] = g(a + 0.5*h*i);
    }

    const label n = gx[0].size();

    List<scalarList> panels(nPanels, scalarList(n));
    scalarList tolerance(n, Zero);

    forAll(panels, i)
    {
        for (label c = 0; c < n; c++)
        {
            panels[i][c] =
                h/6*(gx[2*i][c] + 4*gx[2*i + 1][c] + gx[2*i + 2][c]);

            tolerance[c] += mag(panels[i][c]);
        }
    }

    forAll(tolerance, c)
    {
        tolerance[c] *= relTol/nPanels;
    }

    scalarList sum(n, Zero);

    forAll(panels, i)
    {
        const scalarList panel
        (
            simpsonStepList
            (
                g,
                a + h*i, a + h*(i + 1),
                gx[2*i], gx[2*i + 1], gx[2*i + 2],
                panels[i], tolerance, 60
            )
        );

        forAll(sum, c)
        {
            sum[c] += panel[c];
        }
    }

    return sum;
}


//- The model of the paper written out independently of LuoSvendsenBreakup
struct reference
{
    scalar C4;
    scalar beta;
    scalar minEddyRatio;
    scalar sigma;
    scalar rho;
    scalar nu;

    //- Increase coefficient of the surface area, Eq. 22
    static scalar cf(const scalar f)
    {
        return Foam::pow(f, 2.0/3.0) + Foam::pow(1 - f, 2.0/3.0) - 1;
    }

    scalar B(const scalar d, const scalar epsilon) const
    {
        return
            12*sigma
           /(beta*rho*Foam::pow(epsilon, 2.0/3.0)*Foam::pow(d, 5.0/3.0));
    }

    scalar xiMin(const scalar d, const scalar epsilon) const
    {
        return minEddyRatio*Foam::pow(pow3(nu)/epsilon, 0.25)/d;
    }

    //- Integral over xi of Eq. 27, on v = ln(xi)
    static scalar eddyIntegral(const scalar b, const scalar xiMin)
    {
        if (xiMin >= 1)
        {
            return 0;
        }

        auto g = [b](const scalar v)
        {
            const scalar xi = Foam::exp(v);

            return
                sqr(1 + xi)*Foam::pow(xi, -8.0/3.0)
               *Foam::exp(-b*Foam::pow(xi, -11.0/3.0));
        };

        return integrate(g, Foam::log(xiMin), 0, 1e-12);
    }

    //- omega(d, f) over 1 - alpha_d, Eq. 27
    scalar rate(const scalar f, const scalar d, const scalar epsilon) const
    {
        return
            C4*Foam::pow(epsilon/sqr(d), 1.0/3.0)
           *eddyIntegral(cf(f)*B(d, epsilon), xiMin(d, epsilon));
    }

    //- Integrals over f from 0 to 1/2 of omega (f^p + (1 - f)^p) for each
    //  power p, on s = f^(1/3)
    scalarList fractionIntegrals
    (
        const scalarList& powers,
        const scalar d,
        const scalar epsilon
    ) const
    {
        auto g = [&](const scalar s)
        {
            const scalar f = pow3(s);
            const scalar w = rate(f, d, epsilon)*3*sqr(s);

            scalarList values(powers.size());

            forAll(powers, i)
            {
                values[i] =
                    w*(Foam::pow(f, powers[i]) + Foam::pow(1 - f, powers[i]));
            }

            return values;
        };

        return integrateList(g, 0, Foam::cbrt(0.5), 1e-11);
    }
};


//- The integral over xi in the incomplete gamma functions of OpenFOAM:
//  3/(11 b^(8/11)) of the sum over a = 8/11, 5/11, 2/11 with coefficients
//  1, 2 b^(3/11), b^(6/11) of Gamma(a, b) - Gamma(a, b xiMin^(-11/3))
scalar closedForm(const scalar b, const scalar xiMin)
{
    const scalar tMin = b*Foam::pow(xiMin, -11.0/3.0);

    auto Gamma = [](const scalar a, const scalar z)
    {
        return Math::incGammaRatio_Q(a, z)*std::tgamma(a);
    };

    return
        3/(11*Foam::pow(b, 8.0/11.0))
       *(
            (Gamma(8.0/11.0, b) - Gamma(8.0/11.0, tMin))
          + 2*Foam::pow(b, 3.0/11.0)
           *(Gamma(5.0/11.0, b) - Gamma(5.0/11.0, tMin))
          + Foam::pow(b, 6.0/11.0)
           *(Gamma(2.0/11.0, b) - Gamma(2.0/11.0, tMin))
        );
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    // The global scope carries a second set of these, which makes a call
    // with plain scalars ambiguous
    using Foam::pow;
    using Foam::cbrt;

    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    // The water: its thermo and its turbulence, whose dissipation rate is
    // the one of the case
    autoPtr<rhoThermo> pThermo(rhoThermo::New(mesh, "water"));
    rhoThermo& thermo = pThermo();

    volScalarField rho
    (
        IOobject
        (
            "rho.water",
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
            "U.water",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );

    surfaceScalarField phi
    (
        IOobject
        (
            "phi.water",
            runTime.timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        fvc::interpolate(rho*U) & mesh.Sf()
    );

    autoPtr<compressible::turbulenceModel> turbulence
    (
        compressible::turbulenceModel::New(rho, U, phi, thermo)
    );

    volScalarField alpha
    (
        IOobject
        (
            "alpha.water",
            runTime.timeName(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        ),
        mesh
    );

    const volScalarField epsilon(turbulence->epsilon());

    IOdictionary breakupProperties
    (
        IOobject
        (
            "breakupProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const dictionary& dict = breakupProperties.subDict("LuoSvendsen");
    const dictionary& convergedDict = breakupProperties.subDict("converged");

    autoPtr<breakupKernel> kernel(breakupKernel::New(dict, mesh));
    autoPtr<breakupKernel> converged(breakupKernel::New(convergedDict, mesh));

    kernel->preUpdate();
    converged->preUpdate();

    // The daughter distributions alone, the first two taking their entries
    // from the kernels that hold them, the third with entries of its own
    autoPtr<daughterDistribution> daughters
    (
        daughterDistribution::New(dict.subDict("daughterDistribution"), mesh)
    );

    autoPtr<daughterDistribution> convergedDaughters
    (
        daughterDistribution::New
        (
            convergedDict.subDict("daughterDistribution"),
            mesh
        )
    );

    autoPtr<daughterDistribution> ownDaughters
    (
        daughterDistribution::New
        (
            breakupProperties.subDict("ownEntries")
           .subDict("daughterDistribution"),
            mesh
        )
    );

    daughters->preUpdate();
    convergedDaughters->preUpdate();
    ownDaughters->preUpdate();

    LuoSvendsenBreakup model(convergedDict, mesh);
    model.update();

    const scalar rhoc = thermo.rho()()[0];
    const scalar nuc = thermo.mu()()[0]/rhoc;

    const reference paper{0.923, 2.05, 11.4, 0.072, rhoc, nuc};

    const scalarList diameters({5e-5, 5e-4, 1e-3, 3e-3, 6e-3, 1e-2, 2e-2});

    auto volume = [](const scalar d)
    {
        return constant::mathematical::pi/6*pow3(d);
    };


    // * * * * * * * * * * * * * Against the integrals  * * * * * * * * * * //

    Info<< "\nThe frequency and the daughter distribution against the "
        << "integrals" << endl;

    forAll(mesh.C(), celli)
    {
        const scalar eps = epsilon[celli];

        for (const scalar d : diameters)
        {
            const word where
            (
                "epsilon " + Foam::name(eps) + ", d " + Foam::name(d)
            );

            const scalar Kb = kernel->nodeKb(volume(d), d, 0, celli);
            const scalar KbConverged =
                converged->nodeKb(volume(d), d, 0, celli);

            if (paper.xiMin(d, eps) >= 1)
            {
                compare
                (
                    Kb + KbConverged, 0, 1,
                    where + ": smaller than the smallest eddy, no breakup", 0
                );

                continue;
            }

            // The powers of f of the moments of the daughters on the
            // diameter, k/3 for k = 0 to 6, then those on the volume, 2 and 3
            const scalarList powers
            ({
                0, 1.0/3.0, 2.0/3.0, 1, 4.0/3.0, 5.0/3.0, 2, 2, 3
            });

            const scalarList integrals
            (
                paper.fractionIntegrals(powers, d, eps)
            );

            // The power 0 gives the integral of omega over f from 0 to 1:
            // Kb is half of it (Eq. 28), and the daughter distribution is
            // 2 omega over it (Eq. 29)
            const scalar KbRef = alpha[celli]*0.5*integrals[0];

            Info<< "    B = " << paper.B(d, eps)
                << ", xiMin = " << paper.xiMin(d, eps)
                << ", Kb = " << KbRef << endl;

            compare(Kb, KbRef, KbRef, where + ": Kb, 20 nodes", 1e-3);
            compare
            (
                KbConverged, KbRef, KbRef, where + ": Kb, 64 nodes", 1e-7
            );

            for (label k = 0; k <= 6; k++)
            {
                const scalar mRef = 2*integrals[k]/integrals[0];

                compare
                (
                    daughters->cellMD(k, d, d, celli)/pow(d, k),
                    mRef, mRef,
                    where + ": daughter moment of order " + Foam::name(k)
                  + " of the diameter, 20 nodes",
                    1e-4
                );

                compare
                (
                    convergedDaughters->cellMD(k, d, d, celli)/pow(d, k),
                    mRef, mRef,
                    where + ": daughter moment of order " + Foam::name(k)
                  + " of the diameter, 64 nodes",
                    1e-8
                );
            }

            for (label k = 2; k <= 3; k++)
            {
                const scalar v = volume(d);
                const scalar mRef = 2*integrals[k + 5]/integrals[0];

                compare
                (
                    daughters->cellMDMass(k, v, d, celli)/pow(v, k),
                    mRef, mRef,
                    where + ": daughter moment of order " + Foam::name(k)
                  + " of the volume, 20 nodes",
                    1e-4
                );
            }
        }
    }


    // * * * * * * * * * * * * * Against the closed form * * * * * * * * * * //

    Info<< "\nThe integral over the eddy size against its closed form"
        << endl;

    for (const scalar b : {1e-4, 1e-2, 0.3, 1.0, 3.0, 10.0})
    {
        for (const scalar xiMin : {0.005, 0.05, 0.3, 0.8})
        {
            const scalar I = closedForm(b, xiMin);

            const word where
            (
                "b " + Foam::name(b) + ", xiMin " + Foam::name(xiMin)
            );

            compare
            (
                model.eddyIntegral(b, xiMin), I, I,
                where + ", 64 nodes", 1e-7
            );

            compare
            (
                reference::eddyIntegral(b, xiMin), I, I,
                where + ", adaptive", 1e-7
            );
        }
    }


    // * * * * * * * * * * * * * * Against the paper  * * * * * * * * * * * //

    Info<< "\nThe figures of the paper, air-water" << endl;

    // Figure 1: 2 omega/(integral of omega over f), at f = 0.2, 0.3, 0.5,
    // for 3 and 6 mm in the cells of 0.5 and 1 m2/s3
    {
        const scalarList f({0.2, 0.3, 0.5});
        const List<Tuple2<label, scalar>> curves
        ({
            {1, 3e-3}, {1, 6e-3}, {2, 3e-3}, {2, 6e-3}
        });
        const List<scalarList> read
        ({
            scalarList({0.734, 0.456, 0.33}),
            scalarList({1.467, 1.16, 1.00}),
            scalarList({1.114, 0.790, 0.624}),
            scalarList({1.586, 1.323, 1.176})
        });

        forAll(curves, curvei)
        {
            const label celli = curves[curvei].first();
            const scalar d = curves[curvei].second();

            forAll(f, i)
            {
                // 2 omega/(2 Kb), the volume fraction of the water dividing
                // out
                const scalar h =
                    model.fractionRate(f[i], d, celli)
                   /model.specificRate(d, celli);

                compare
                (
                    h, read[curvei][i], read[curvei][i],
                    "Figure 1, d " + Foam::name(d) + ", epsilon "
                  + Foam::name(epsilon[celli]) + ", f " + Foam::name(f[i]),
                    0.05
                );
            }
        }
    }

    // Figure 5: the integral of omega/(1 - alpha_d) over f from 0 to 1, at
    // 5, 10 and 15 mm, in the cells of 0.25, 0.5 and 1 m2/s3
    {
        const scalarList d({5e-3, 1e-2, 1.5e-2});
        const List<scalarList> read
        ({
            scalarList({5.2, 14.9, 22.0}),
            scalarList({12.5, 29.8, 41.0}),
            scalarList({28.5, 56.5, 72.9})
        });

        for (label celli = 0; celli < 3; celli++)
        {
            forAll(d, i)
            {
                compare
                (
                    2*model.specificRate(d[i], celli),
                    read[celli][i], read[celli][i],
                    "Figure 5, d " + Foam::name(d[i]) + ", epsilon "
                  + Foam::name(epsilon[celli]),
                    0.05
                );
            }
        }
    }


    // * * * * * * * * * * * * Daughters and volume * * * * * * * * * * * * //

    Info<< "\nTwo daughters, the volume of the parent" << endl;

    forAll(mesh.C(), celli)
    {
        for (const scalar d : diameters)
        {
            const scalar v = volume(d);

            const word where
            (
                "epsilon " + Foam::name(epsilon[celli]) + ", d "
              + Foam::name(d)
            );

            compare
            (
                daughters->cellMD(0, d, d, celli), 2, 2,
                where + ": two daughters, length", 1e-12
            );

            compare
            (
                daughters->cellMD(3, d, d, celli), pow3(d), pow3(d),
                where + ": the volume of the parent, length", 1e-12
            );

            compare
            (
                daughters->cellMDMass(0, v, d, celli), 2, 2,
                where + ": two daughters, volume", 1e-12
            );

            compare
            (
                daughters->cellMDMass(1, v, d, celli), v, v,
                where + ": the volume of the parent, volume", 1e-12
            );
        }
    }

    // * * * * * * * * * * * The source of the moments  * * * * * * * * * * //

    Info<< "\nThe source of the population balance" << endl;

    scalarQuadratureApproximation quadrature
    (
        "populationBalance",
        mesh,
        List<supportType>(1, supportType::RPlus)
    );

    quadrature.updateQuadrature();

    {
        const PtrList<volScalarNode>& nodes = quadrature.nodes();

        labelList order;
        scalarList x(nodes.size());

        forAll(nodes, nodei)
        {
            x[nodei] = nodes[nodei].abscissae()[0][0];
        }

        sortedOrder(x, order);

        const scalarList xCase({2e-3, 4e-3, 8e-3});
        const scalarList wCase({3e6, 1e6, 2e5});

        forAll(order, i)
        {
            compare
            (
                x[order[i]], xCase[i], xCase[i],
                "size " + Foam::name(i) + " is the one the case was built of",
                1e-8
            );

            compare
            (
                nodes[order[i]].weight()[0], wCase[i], wCase[i],
                "weight " + Foam::name(i) + " is the one the case was built of",
                1e-8
            );
        }
    }

    forAll(mesh.C(), celli)
    {
        const PtrList<volScalarNode>& nodes = quadrature.nodes();
        const word where("epsilon " + Foam::name(epsilon[celli]));

        scalar number = 0;
        scalar volumeScale = 0;

        for (label k = 0; k <= 5; k++)
        {
            scalar expected = 0;
            scalar scale = 0;

            forAll(nodes, nodei)
            {
                const scalar w = nodes[nodei].weight()[celli];
                const scalar xi = nodes[nodei].abscissae()[0][celli];
                const scalar K = kernel->nodeKb(xi, xi, 0, celli);

                expected +=
                    w*K*(daughters->cellMD(k, xi, xi, celli) - pow(xi, k));

                scale += w*K*pow(xi, k);

                if (k == 0)
                {
                    number += w*K;
                }
                else if (k == 3)
                {
                    volumeScale += w*K*pow3(xi);
                }
            }

            compare
            (
                kernel->breakupSource(labelList(1, k), celli, quadrature),
                expected, scale,
                where + ": source of the moment of order " + Foam::name(k),
                1e-12
            );
        }

        compare
        (
            kernel->breakupSource(labelList(1, 0), celli, quadrature),
            number, max(number, VSMALL),
            where + ": one particle more per breakup", 1e-12
        );

        compare
        (
            kernel->breakupSource(labelList(1, 3), celli, quadrature),
            0, max(volumeScale, VSMALL),
            where + ": the volume of the particles conserved", 1e-12
        );
    }


    // * * * * * * * * * * * * * Entries and parents  * * * * * * * * * * * //

    Info<< "\nThe entries of the distribution and the parents before"
        << endl;

    {
        const label celli = 3;
        const scalar d = 4e-3;

        // The moments of a parent alone, then after parents of other sizes
        // and cells: the same
        scalarList alone(7);
        forAll(alone, k)
        {
            alone[k] = daughters->cellMD(k, d, d, celli);
        }

        daughters->cellMD(2, 1e-2, 1e-2, celli);
        daughters->cellMD(2, d, d, 2);
        daughters->cellMD(2, 2e-3, 2e-3, celli);

        forAll(alone, k)
        {
            compare
            (
                daughters->cellMD(k, d, d, celli), alone[k], alone[k],
                "moment of order " + Foam::name(k)
              + " after other parents", 0
            );

            compare
            (
                ownDaughters->cellMD(k, d, d, celli), alone[k], alone[k],
                "moment of order " + Foam::name(k)
              + " with entries of its own", 0
            );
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
