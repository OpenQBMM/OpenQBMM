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
    Test-CrystalAgglomerate

Description
    Checks the population balances of single crystals and agglomerates,
    crystalAgglomerate, against the equations of their moments that are
    closed, in four cells that differ in supersaturation and temperature.

    With rates of growth G_s and G_a that do not depend on the size, constant
    aggregation kernels, nuclei of length x_0 formed at the rate J and
    particles of volume k_s L^3 and k_a L^3,

    \f[
        \frac{d s_k}{d t} = k G_s s_{k - 1} + J x_0^k
            - (\beta_{ss} s_0 + \beta_{sa} a_0) s_k,
        \qquad
        \frac{d a_0}{d t} = \frac{1}{2} \left( \beta_{ss} s_0^2
            - \beta_{aa} a_0^2 \right).
    \f]

    Without growth the volume of the crystals closes a_3, and without
    collisions every moment of the agglomerates has the equation of growth.
    The solute is C = M - rho_c (k_s s_3 + k_a a_3). The test integrates the
    closed set with a classical fourth-order Runge-Kutta scheme on short
    steps, and the moments have to meet it to a relative 1e-6.

    - growing: growth, dissolution and nucleation with no collisions; every
      moment of the two populations and the solute.
    - colliding: the three collisions with no growth, in a solution whose
      solute is not described, from no agglomerates in the first cell; the
      moments of the single crystals, and the number and the volume of the
      agglomerates.
    - oneSize: single crystals of one size that collide with each other
      alone, so that all the agglomerates have the size of two of them and
      every moment is closed. The agglomerates are at first too few for the
      inversion, which is given a high smallM0, and none may be lost.
    - growingColliding: the two together, with no nucleation. The solute is
      not closed; the numbers of the two populations are.
    - vanishing: crystals that dissolve below minD, and collide, in an
      undersaturated solution: none is left at the end, and the solute is
      all in the solution.

    In every case the mass of the solute and the crystals has to stay the same
    to 1e-12. With a solute the exchange gives it by its formula, and the check
    is on the shape factors; in the cases colliding and oneSize it is on the
    volume of the particles the collisions make. The total moments have to be
    those of the two populations, and every other step is solved twice, as by a
    solver with outer iterations, with the same result to 1e-10, the second
    solution starting from another local step.

    Run from the directory of the case.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "populationBalanceModel.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

//- Report a check and return the number of failures, zero or one
label check
(
    const string& name,
    const scalar value,
    const scalar expected,
    const scalar scale,
    const scalar tolerance
)
{
    const scalar error = mag(value - expected)/scale;
    const bool failed = !(error <= tolerance);

    Info<< (failed ? "    FAILED: " : "    passed: ") << name.c_str()
        << ": " << value << ", expected " << expected
        << ", relative error " << error << endl;

    return failed;
}


//- Density of the solution of the cases
const scalar rho = 1080;


//- Concentration at saturation of potassium sulfate
scalar saturation(const scalar T)
{
    const scalar w =
        1e-3*(-688.302247 + 3.59000071*T - 0.00294146913*sqr(T));

    return rho*w/(1 + w);
}


//- The laws of a case
struct laws
{
    //- Growth and dissolution of the two populations, Cg and CgDiss, of
    //  exponents 1.5 and 1; zero without growth
    FixedList<scalar, 2> Cg;
    FixedList<scalar, 2> CgDiss;

    //- Nucleation, of exponent 2, and size of the nuclei
    scalar kb;
    scalar x0;

    //- Aggregation of the pairs ss, sa and aa
    FixedList<scalar, 3> beta;

    //- Mass of the crystals over the third moment, for the two populations
    FixedList<scalar, 2> crystalMass;

    //- Whether the solute is described
    bool solute;

    //- Whether the single crystals have one size and collide with each other
    //  alone, without growth
    bool oneSize;
};


//- Rate of growth of a population
scalar growth(const laws& l, const label population, const scalar sigma)
{
    return
        sigma > 0
      ? l.Cg[population]*Foam::pow(sigma, 1.5)
      : l.CgDiss[population]*sigma;
}


//- Rates of the moments of the single crystals, 0 to 5, and of those of the
//  agglomerates, 6 to 11, closed as the description says
scalarField rates
(
    const laws& l,
    const scalarField& y,
    const scalar mass,
    const scalar Csat
)
{
    scalarField f(12, Zero);

    scalar Gs = 0;
    scalar Ga = 0;
    scalar J = 0;

    if (l.solute)
    {
        const scalar C =
            mass - l.crystalMass[0]*y[3] - l.crystalMass[1]*y[9];
        const scalar sigma = (C/(rho - C))/(Csat/(rho - Csat)) - 1;

        Gs = growth(l, 0, sigma);
        Ga = growth(l, 1, sigma);
        J = sigma > 0 ? l.kb*sqr(sigma) : 0;
    }

    const scalar loss = l.beta[0]*y[0] + l.beta[1]*y[6];

    for (label k = 0; k < 6; k++)
    {
        f[k] = J*Foam::pow(l.x0, k) - loss*y[k];

        if (k > 0)
        {
            f[k] += k*Gs*y[k - 1];
            f[6 + k] = k*Ga*y[6 + k - 1];
        }
    }

    f[6] = 0.5*(l.beta[0]*sqr(y[0]) - l.beta[2]*sqr(y[6]));
    f[9] += loss*y[3]*l.crystalMass[0]/l.crystalMass[1];

    if (l.oneSize)
    {
        // Every agglomerate is made of two crystals of the same size
        const scalar L =
            y[1]/y[0]*Foam::cbrt(2*l.crystalMass[0]/l.crystalMass[1]);

        for (label k = 0; k < 6; k++)
        {
            f[6 + k] = f[6]*Foam::pow(L, k);
        }
    }

    return f;
}


//- Advance the reference over a time
void advance
(
    const laws& l,
    scalarField& y,
    const scalar mass,
    const scalar Csat,
    const scalar time
)
{
    const label nSteps = 20000;
    const scalar h = time/nSteps;

    for (label i = 0; i < nSteps; i++)
    {
        const scalarField k1(rates(l, y, mass, Csat));
        const scalarField k2(rates(l, y + 0.5*h*k1, mass, Csat));
        const scalarField k3(rates(l, y + 0.5*h*k2, mass, Csat));
        const scalarField k4(rates(l, y + h*k3, mass, Csat));

        y += h*(k1 + 2*k2 + 2*k3 + k4)/6;
    }
}


// * * * * * * * * * * * * * * * Main Program  * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    label nFailed = 0;

    surfaceScalarField phi
    (
        IOobject("phi", runTime.timeName(), mesh),
        mesh,
        dimensionedScalar(dimVolume/dimTime, Zero)
    );

    IOdictionary populationBalanceProperties
    (
        IOobject
        (
            "populationBalanceProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    );

    const dictionary& coeffs =
        populationBalanceProperties.subDict("crystalAgglomerateCoeffs");

    laws l;
    l.kb = 0;
    l.x0 = 0;
    l.solute = coeffs.found("soluteExchange");

    const scalar rhoCrystal = 2662;
    const wordList populations({"singleCrystal", "agglomerate"});
    bool vanishing = false;

    forAll(populations, i)
    {
        const dictionary& dict = coeffs.subDict(populations[i]);

        l.crystalMass[i] = rhoCrystal*dict.get<scalar>("shapeFactor");
        l.Cg[i] = 0;
        l.CgDiss[i] = 0;

        if (dict.getOrDefault<Switch>("growth", false))
        {
            l.Cg[i] = dict.subDict("growthModel").get<scalar>("Cg");
            l.CgDiss[i] = dict.subDict("growthModel").get<scalar>("CgDiss");
        }

        if (dict.getOrDefault<Switch>("nucleation", false))
        {
            l.kb = dict.subDict("nucleationModel").get<scalar>("kb");
            l.x0 =
                dict.subDict("nucleationModel").get<scalar>("nucleationSize");
        }

        vanishing = vanishing || dict.found("minD");
    }

    const wordList pairs
    ({
        "singleSingle",
        "singleAgglomerate",
        "agglomerateAgglomerate"
    });

    const dictionary& aggregation = coeffs.subOrEmptyDict("aggregation");
    const bool colliding = !aggregation.empty();

    forAll(pairs, i)
    {
        l.beta[i] =
            aggregation.found(pairs[i])
          ? aggregation.subDict(pairs[i]).get<scalar>("Ca")
          : 0;
    }

    const bool growing = l.Cg[0] > 0;
    l.oneSize = colliding && l.beta[1] == 0 && l.beta[2] == 0;

    autoPtr<populationBalanceModel> populationBalance
    (
        populationBalanceModel::New
        (
            "populationBalance",
            populationBalanceProperties,
            phi
        )
    );

    // The moments of the single crystals, then of the agglomerates
    UPtrList<const volScalarField> moments(12);

    forAll(moments, mi)
    {
        moments.set
        (
            mi,
            mesh.cfindObject<volScalarField>
            (
                "moment." + Foam::name(mi % 6) + "." + populations[mi/6]
            )
        );
    }

    const volScalarField* C =
        l.solute ? mesh.cfindObject<volScalarField>("C") : nullptr;
    const volScalarField* T =
        l.solute ? mesh.cfindObject<volScalarField>("T") : nullptr;

    // The solution of a cell, zero where it is not described
    const auto solution = [&](const label celli)
    {
        return C ? (*C)[celli] : scalar(0);
    };

    const auto crystals = [&](const label celli)
    {
        return
            l.crystalMass[0]*moments[3][celli]
          + l.crystalMass[1]*moments[9][celli];
    };

    const label nCells = mesh.nCells();

    List<scalarField> reference(nCells, scalarField(12));
    scalarList mass(nCells);
    scalarList solids(nCells);

    forAll(reference, celli)
    {
        forAll(moments, mi)
        {
            reference[celli][mi] = moments[mi][celli];
        }

        solids[celli] = crystals(celli);
        mass[celli] = solution(celli) + solids[celli];
    }

    // The largest errors over the steps
    scalarList momentError(12, Zero);
    scalar soluteError = 0;
    scalar massError = 0;
    scalar totalError = 0;
    scalar repeatError = 0;
    label stepi = 0;

    while (runTime.loop())
    {
        populationBalance->solve();

        if (stepi++ % 2 == 1)
        {
            List<scalarField> first(nCells, scalarField(12));

            forAll(moments, mi)
            {
                forAll(first, celli)
                {
                    first[celli][mi] = moments[mi][celli];
                }
            }

            populationBalance->solve();

            forAll(moments, mi)
            {
                forAll(first, celli)
                {
                    repeatError = max
                    (
                        repeatError,
                        mag(moments[mi][celli] - first[celli][mi])
                       /max(mag(first[celli][mi]), VSMALL)
                    );
                }
            }
        }

        forAll(reference, celli)
        {
            scalarField& y = reference[celli];

            if (!vanishing)
            {
                advance
                (
                    l,
                    y,
                    mass[celli],
                    T ? saturation((*T)[celli]) : scalar(1),
                    runTime.deltaTValue()
                );
            }

            forAll(moments, mi)
            {
                momentError[mi] = max
                (
                    momentError[mi],
                    mag(moments[mi][celli] - y[mi])
                   /max(mag(y[mi]), mag(y[mi % 6]))
                );
            }

            soluteError = max
            (
                soluteError,
                mag
                (
                    solution(celli)
                  - (
                        mass[celli]
                      - l.crystalMass[0]*y[3]
                      - l.crystalMass[1]*y[9]
                    )
                )/mass[celli]
            );

            massError = max
            (
                massError,
                mag(solution(celli) + crystals(celli) - mass[celli])
               /mass[celli]
            );

            for (label k = 0; k < 4; k++)
            {
                const volScalarField& total =
                    mesh.lookupObject<volScalarField>
                    (
                        "moment." + Foam::name(k) + ".populationBalance"
                    );

                const scalar expected =
                    moments[k][celli]
                  + (k == 3 ? l.crystalMass[1]/l.crystalMass[0] : scalar(1))
                   *moments[6 + k][celli];

                totalError = max
                (
                    totalError,
                    mag(total[celli] - expected)/max(expected, VSMALL)
                );
            }
        }
    }

    Info<< nl << "Single crystals and agglomerates in four cells" << endl;

    nFailed += check("mass", massError, 0, 1, 1e-12);
    nFailed += check("total moments", totalError, 0, 1, 1e-14);
    nFailed += check("step solved twice", repeatError, 0, 1, 1e-10);

    if (vanishing)
    {
        forAll(moments, mi)
        {
            nFailed += check
            (
                moments[mi].name() + " at the end",
                gMax(moments[mi].primitiveField()),
                0,
                1,
                0
            );
        }
    }
    else
    {
        forAll(moments, mi)
        {
            const label k = mi % 6;
            const bool single = mi < 6;

            // The moments that are closed
            const bool closed =
                !colliding
             || k == 0
             || (!growing && (single || k == 3))
             || l.oneSize;

            if (closed)
            {
                nFailed += check
                (
                    moments[mi].name(),
                    momentError[mi],
                    0,
                    1,
                    1e-6
                );
            }
        }

        if (l.solute && !colliding)
        {
            nFailed += check("solute", soluteError, 0, 1, 1e-6);
        }

        // The crystals have to do something
        scalar largest = 0;

        forAll(reference, celli)
        {
            largest = max
            (
                largest,
                max
                (
                    mag(crystals(celli)/solids[celli] - 1),
                    colliding
                  ? moments[6][celli]/moments[0][celli]
                  : scalar(0)
                )
            );
        }

        nFailed += check("change of the crystals", largest > 0.01, 1, 1, 0);
    }

    Info<< nl << (nFailed ? "FAILED: " : "Passed: ") << nFailed
        << " checks failed" << nl << endl;

    return nFailed;
}


// ************************************************************************* //
