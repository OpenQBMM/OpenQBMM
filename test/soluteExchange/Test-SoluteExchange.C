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
    Test-SoluteExchange

Description
    Checks the crystallization laws and the exchange of mass between crystals
    and solute in the univariate population balance.

    1. The rate of every growth, nucleation, aggregation and breakup law
       against its formula, below saturation, at saturation and up to a
       relative supersaturation of 15, and the solubilities at 298.15 K. The
       collisions and the breakup by shear read the dissipation rate and the
       viscosity given in their dictionary, and those of an incompressible
       turbulence model, whose dissipation rate then changes: the kernels
       have to follow it.

    2. Growth, dissolution and nucleation in four cells that exchange mass
       with the solute. With a growth rate G that does not depend on the size
       and nuclei of length x_0 formed at the rate J, the moments of the
       length obey

       \f[
           \frac{d m_k}{d t} = k G(\sigma) m_{k - 1} + J(\sigma) x_0^k,
           \quad
           C = M - \rho_c k_v m_3,
       \f]

       with sigma the supersaturation of C per mass of solvent,

       a closed set, which the test integrates with a classical fourth-order
       Runge-Kutta scheme on steps short enough for its error to be
       negligible. The cells start supersaturated, at saturation,
       undersaturated, and more supersaturated and warmer than the first. The
       relaxation time of the first cell is about 10 s, and the steps of the
       population balance last 60 s: a source limited by the solute of the
       start of the step would pass saturation.

       In every cell the moments have to meet the reference to a relative
       1e-6, the mass of the solute and the crystals has to stay the same to
       1e-12, and the supersaturation must not change sign. The cell at
       saturation has to stay as it is.

       Every other step is solved twice, as by a solver with outer iterations,
       and has to give the same result.

    The case explicitCase integrates the sources with the explicit Euler
    scheme on steps of 0.1 s, and meets the reference to a relative 5e-3.

    The case aggregatingCase is the same with crystals that aggregate and
    break. The moments are then not closed: the mass has to be conserved, the
    supersaturation to keep its sign, and the number of the crystals to
    change, in the cell at saturation by breakup alone.

    The case refusedCase has only the first two moments, without which the
    mass of the crystals is not known: the run must stop with an error.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "populationBalanceModel.H"
#include "growthModel.H"
#include "nucleationModel.H"
#include "aggregationKernel.H"
#include "breakupKernel.H"
#include "solutionSaturationModel.H"
#include "physicoChemicalConstants.H"
#include "singlePhaseTransportModel.H"
#include "turbulentTransportModel.H"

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


//- A dictionary from a string
dictionary dictOf(const string& entries)
{
    return dictionary(IStringStream(entries)());
}


//- Relative supersaturation on the mass of solvent, for the density of the
//  solution of the cases
scalar supersaturation(const scalar C, const scalar Csat)
{
    const scalar rho = 1080;

    return (C/(rho - C))/(Csat/(rho - Csat)) - 1;
}


//- The aggregation and breakup laws against their formulas
label checkKernels(const fvMesh& mesh, volScalarField& sigma)
{
    label nFailed = 0;

    volScalarField m0
    (
        IOobject("m0Test", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(inv(dimVolume), 1e10)
    );

    volScalarField m1
    (
        IOobject("m1Test", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(inv(sqr(dimLength)), 0.9e6)
    );

    volScalarField m2
    (
        IOobject("m2Test", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(inv(dimLength), 400)
    );

    // The flow of an incompressible phase, whose dissipation rate differs
    // from cell to cell
    volVectorField U
    (
        IOobject("U", mesh.time().timeName(), mesh),
        mesh,
        dimensionedVector(dimVelocity, Zero)
    );

    surfaceScalarField phiFlow
    (
        IOobject("phiFlow", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimVolume/dimTime, Zero)
    );

    singlePhaseTransportModel transport(U, phiFlow);

    autoPtr<incompressible::turbulenceModel> turbulence
    (
        incompressible::turbulenceModel::New(U, phiFlow, transport)
    );

    const string shearEntries("epsilon 0.1; nu 1e-6; rho 1000;");

    const string efficiencyEntries
    (
        "supersaturationField sigmaTest;"
        "Lstar_sigmaY 1.25; Mg 1.66; sigmag 1.73;"
        "psi0 0.009; CIlievski 6.25e-19; Utip 0.8;"
        "m0Name m0Test; m1Name m1Test; m2Name m2Test;"
        "psiBoostMax 0.1; alphaAreaAgg 0.002; areaPowerAgg 2; m2Offset 50;"
    );

    const scalar d1 = 3e-5;
    const scalar d2 = 1.2e-4;
    const scalar v1 = pow3(d1);
    const scalar v2 = pow3(d2);

    // The kernels refer to their dictionaries
    PtrList<dictionary> dicts;

    const auto kernel = [&](const string& entries)
    {
        dicts.append(new dictionary(dictOf(entries)));

        return populationBalanceSubModels::aggregationKernel::New
        (
            dicts.last(),
            mesh
        );
    };

    nFailed += check
    (
        "thompsonAggregation",
        kernel("aggregationKernel thompsonAggregation; Ca 2;")
            ->Ka(d1, d2, Zero, 0),
        2*sqr(v1 - v2)/(v1 + v2),
        2*sqr(v1 - v2)/(v1 + v2),
        1e-14
    );

    const scalarList sigmas({-0.3, 0, 0.005, 0.1, 1, 15});

    // Growth at a size, of the law above
    const auto growth = [](const scalar s, const scalar L)
    {
        return
            s > 0
          ? 2e-6*Foam::pow(s, 1.5)/(1 + Foam::pow(L/2e-4, 3.0))
          : scalar(0);
    };

    forAll(sigmas, i)
    {
        const scalar s = sigmas[i];
        sigma = dimensionedScalar(dimless, s);

        const scalar bridges =
            s > 0
          ? 0.7*Foam::exp(-0.1459/(Foam::log(1 + s) + 0.044))
          : scalar(0);

        nFailed += check
        (
            "linnikovAggregation, first order, at sigma = " + Foam::name(s),
            kernel
            (
                "aggregationKernel linnikovAggregation; D1 0.1459; D2 0.044;"
                "K1D3 0.7e-12; supersaturationField sigmaTest;"
            )->Ka(d1, d2, Zero, 0),
            1e-12*bridges,
            max(1e-12*bridges, scalar(1e-30)),
            1e-12
        );

        nFailed += check
        (
            "linnikovAggregation, in full, at sigma = " + Foam::name(s),
            kernel
            (
                "aggregationKernel linnikovAggregation; D1 0.1459; D2 0.044;"
                "K1 1e-12; D3 0.7; supersaturationField sigmaTest;"
            )->Ka(d1, d2, Zero, 0),
            1e-12*(1 - Foam::exp(-bridges)),
            max(1e-12*(1 - Foam::exp(-bridges)), scalar(1e-30)),
            1e-12
        );

        // Collisions at a constant shear rate, and at that of the turbulence
        // model, before and after its dissipation rate changes
        for (label shearCase = 0; shearCase < 3; shearCase++)
        {
            volScalarField& epsilon =
                mesh.lookupObjectRef<volScalarField>("epsilon");

            const volScalarField epsilonOld("epsilonOld", epsilon);

            const wordList names
            ({
                "Hounslow",
                "Ilievski",
                "IlievskiAreaTriggered"
            });

            forAll(names, lawi)
            {
                autoPtr<populationBalanceSubModels::aggregationKernel> law
                (
                    kernel
                    (
                        "aggregationKernel coalescence;"
                        "frequency SaffmanTurner; C 0.15;"
                        "efficiency " + names[lawi] + ";"
                      + (shearCase == 0 ? shearEntries : string("rho 1000;"))
                      + efficiencyEntries
                    )
                );

                law->setGrowthRate
                (
                    [&](const scalar d, const label celli)
                    {
                        return growth(sigma[celli], d);
                    }
                );

                law->preUpdate();

                if (shearCase == 2)
                {
                    epsilon = 4*epsilonOld;
                    law->preUpdate();
                }

                scalar error = 0;
                scalar scale = 0;

                forAll(mesh.C(), celli)
                {
                    const scalar e = shearCase == 0 ? 0.1 : epsilon[celli];
                    const scalar nu = shearCase == 0 ? 1e-6 : 2e-6;
                    const scalar rate = Foam::sqrt(e/nu);
                    const scalar mu = 1000*nu;

                    const scalar G = growth(s, Foam::sqrt(d1*d2));
                    const scalar M = 1.25*G/(sqr(rate)*mu*d1*d2);

                    const scalar L10 = 9e-5;
                    const scalar G10 = growth(s, L10);

                    const scalar Ilievski =
                        G10 > 0
                      ? 0.009
                       /(
                            1
                          + 6.25e-19*Foam::pow(mu, 1.5)
                           *Foam::pow(sqr(rate)/0.8, 2.25)
                           /pow3(G10/L10)
                        )
                      : scalar(0);

                    const scalarList Pc
                    ({
                        G > 0
                      ? 0.5
                       *(
                            1
                          + Foam::erf
                            (
                                Foam::log(M/1.66)
                               /(Foam::sqrt(2.0)*Foam::log(1.73))
                            )
                        )
                      : scalar(0),
                        Ilievski,
                        G10 > 0
                      ? Ilievski + 0.1*(1 - Foam::exp(-sqr(0.002*350)))
                      : scalar(0)
                    });

                    const scalar expected = 0.15*rate*pow3(d1 + d2)*Pc[lawi];

                    error = max
                    (
                        error,
                        mag(law->Ka(d1, d2, Zero, celli) - expected)
                    );

                    scale = max(scale, expected);
                }

                epsilon = epsilonOld;

                nFailed += check
                (
                    names[lawi] + " at sigma = " + Foam::name(s)
                  + ", shear rate " + Foam::name(shearCase),
                    error,
                    0,
                    max(scale, scalar(1e-30)),
                    1e-11
                );
            }
        }
    }

    // A growth rate that vanishes: no crystal aggregates, and nothing
    // overflows
    for (const word& name : wordList({"Hounslow", "Ilievski"}))
    {
        autoPtr<populationBalanceSubModels::aggregationKernel> law
        (
            kernel
            (
                "aggregationKernel coalescence; frequency SaffmanTurner;"
                "efficiency " + name + ";" + shearEntries + efficiencyEntries
            )
        );

        law->setGrowthRate
        (
            [](const scalar, const label)
            {
                return 1e-227;
            }
        );

        law->preUpdate();

        nFailed += check
        (
            name + " as the growth rate vanishes",
            law->Ka(d1, d2, Zero, 0),
            0,
            1,
            1e-30
        );
    }

    // Breakup by shear, with the dissipation rate given and that of the model
    const volScalarField& epsilon =
        mesh.lookupObject<volScalarField>("epsilon");

    for (label shearCase = 0; shearCase < 2; shearCase++)
    {
        const dictionary dict
        (
            dictOf
            (
                "breakupKernel shearPowerLawBreakup; bStar 0.2159;"
                "shearExponent 1.85; sizeExponent 2;"
                "daughterDistribution"
                "{ daughterDistribution symmetricFragmentation; }"
              + (shearCase == 0 ? shearEntries : string())
            )
        );

        autoPtr<populationBalanceSubModels::breakupKernel> law
        (
            populationBalanceSubModels::breakupKernel::New(dict, mesh)
        );

        law->preUpdate();

        forAll(mesh.C(), celli)
        {
            const scalar rate =
                shearCase == 0
              ? Foam::sqrt(0.1/1e-6)
              : Foam::sqrt(epsilon[celli]/2e-6);

            const scalar expected =
                0.2159*Foam::pow(rate, 1.85)*sqr(d2);

            nFailed += check
            (
                "shearPowerLawBreakup, shear rate " + Foam::name(shearCase),
                law->Kb(d2, celli),
                expected,
                expected,
                1e-13
            );
        }
    }

    return nFailed;
}


//- Check 1: the laws against their formulas. Returns the number of failures.
label checkLaws(const fvMesh& mesh)
{
    Info<< nl << "Check 1: growth, nucleation and solubility laws" << endl;

    label nFailed = 0;

    volScalarField sigma
    (
        IOobject("sigmaTest", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimless, Zero)
    );

    volScalarField T
    (
        IOobject("TTest", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimTemperature, 310)
    );

    volScalarField m2
    (
        IOobject("m2Test", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(inv(dimLength), 400)
    );

    volScalarField m3
    (
        IOobject("m3Test", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimless, 0.02)
    );

    const string growthEntries
    (
        "supersaturationField sigmaTest; Cg Cg [0 1 -1 0 0 0 0] 2e-6;"
        "powCoeff 1.5; sigmaGrowthCrit 0.01;"
        "Lc Lc [0 1 0 0 0 0 0] 2e-4; qSize 3;"
        "alphaArea alphaArea [0 1 0 0 0 0 0] 1e-3; areaPower 2;"
        "m2Name m2Test;"
        "CgDiss CgDiss [0 1 -1 0 0 0 0] 5e-6; powCoeffDiss 1.2;"
        "A A [0 1 -1 0 0 0 0] 1e-5; B 0.2;"
    );

    const string nucleationEntries
    (
        "supersaturationField sigmaTest; TField TTest;"
        "nucleationSize nucleationSize [0 1 0 0 0 0 0] 1e-6;"
        "kb kb [0 -3 -1 0 0 0 0] 1e8; powCoeff 2;"
        "alpha alpha [0 1 0 0 0 0 0] 1e-3; m2Name m2Test;"
        "m3Crit 0.01; r 3; m3Name m3Test;"
        "A A [0 -3 -1 0 0 0 0] 1e9; B 0.05;"
        "kp0 kp0 [0 -3 -1 0 0 0 0] 1e12; Ep Ep [1 2 -2 0 -1 0 0] 2e4;"
        "ke 0.03;"
    );

    const scalar R = constant::physicoChemical::R.value();
    const scalarList sigmas({-0.3, 0, 0.005, 0.1, 1, 15});
    const scalar L = 1e-4;

    forAll(sigmas, i)
    {
        const scalar s = sigmas[i];

        // In one cell alone, for a law to read that of the cell
        const label celli = i % mesh.nCells();
        sigma = dimensionedScalar(dimless, -0.7);
        sigma[celli] = s;

        const scalar power = s > 0.01 ? 2e-6*Foam::pow(s - 0.01, 1.5) : 0;

        const wordList growthNames
        ({
            "coolCrysGrowth",
            "coolCrysSizeEffectGrowth",
            "coolCrysAreaInhibitionGrowth",
            "coolCrysGrowthDissolution",
            "coolCrysBCFGrowth",
            "coolCrysBirthSpreadGrowth"
        });

        const scalarList growthRates
        ({
            power,
            power/(1 + 0.125),
            power/(1 + 0.16),
            s < 0 ? -5e-6*Foam::pow(-s, 1.2) : power,
            s > 0 ? 1e-5*sqr(s)*Foam::tanh(0.2/s) : 0,
            s > 0 ? 1e-5*Foam::pow(s, 5.0/6.0)*Foam::exp(-0.2/s) : 0
        });

        forAll(growthNames, lawi)
        {
            const dictionary dict
            (
                dictOf("growthModel " + growthNames[lawi] + ";" + growthEntries)
            );

            nFailed += check
            (
                growthNames[lawi] + " at sigma = " + Foam::name(s),
                populationBalanceSubModels::growthModel::New(dict, mesh)
                    ->Kg(L, celli),
                growthRates[lawi],
                max(mag(growthRates[lawi]), scalar(1e-20)),
                1e-12
            );
        }

        const wordList nucleationNames
        ({
            "deltaNucleation",
            "areaNucleation",
            "solidContentNucleation",
            "CNTNucleation",
            "borsosPrimaryNucleation"
        });

        const scalar J = s > 0 ? 1e8*sqr(s) : 0;

        const scalarList nucleationRates
        ({
            J,
            J*Foam::exp(-0.4),
            J/9,
            s > 0 ? 1e9*Foam::exp(-0.05/sqr(s)) : 0,
            s > 0
          ? 1e12*Foam::exp(-2e4/(R*310))
           *Foam::exp(-0.03/sqr(Foam::log(1 + s)))
          : 0
        });

        forAll(nucleationNames, lawi)
        {
            const dictionary dict
            (
                dictOf
                (
                    "nucleationModel " + nucleationNames[lawi] + ";"
                  + nucleationEntries
                )
            );

            nFailed += check
            (
                nucleationNames[lawi] + " at sigma = " + Foam::name(s),
                populationBalanceSubModels::nucleationModel::New(dict, mesh)
                    ->nucleationSource(3, celli),
                nucleationRates[lawi]*1e-18,
                max(nucleationRates[lawi]*1e-18, scalar(1e-40)),
                1e-9
            );
        }
    }

    nFailed += checkKernels(mesh, sigma);

    const wordList saturationNames({"K2SO4H2O", "LlysineH2O", "KDPH2O"});
    const scalar wK2SO4 =
        1e-3*(-688.302247 + 3.59000071*298.15 - 0.00294146913*sqr(298.15));
    const scalar wLlysine =
        1e-3*(3041.7992 - 30.1725*298.15 + 0.0750*sqr(298.15));
    const scalar wKDP = 9.3027e-5*sqr(25.0) - 9.7629e-5*25.0 + 0.2087;
    const scalarList solubilities
    ({
        1080*wK2SO4/(1 + wK2SO4),
        1080*wLlysine/(1 + wLlysine),
        1080*wKDP/(1 + wKDP)
    });

    forAll(saturationNames, i)
    {
        nFailed += check
        (
            saturationNames[i] + " at 298.15 K",
            solutionSaturationModel::New
            (
                dictOf
                (
                    "solutionSaturationModel " + saturationNames[i]
                  + "; rhoSolution 1080;"
                )
            )->Csat(298.15),
            solubilities[i],
            solubilities[i],
            1e-12
        );
    }

    // The tabulated solubility of potassium sulfate at 20 degrees Celsius,
    // 11.1 g in 100 g of water, and the supersaturation on that basis
    const dictionary K2SO4Dict
    (
        dictOf("solutionSaturationModel K2SO4H2O; rhoSolution 1080;")
    );
    autoPtr<solutionSaturationModel> K2SO4
    (
        solutionSaturationModel::New(K2SO4Dict)
    );

    nFailed += check
    (
        "K2SO4H2O at 20 C against the tabulated value",
        K2SO4->Csat(293.15),
        1080*0.111/1.111,
        1080*0.111/1.111,
        1e-2
    );

    // The tabulated solubility of L-lysine at 40 degrees Celsius, 96 g in 100
    // mL of water
    nFailed += check
    (
        "LlysineH2O at 40 C against the tabulated value",
        solutionSaturationModel::New
        (
            dictOf("solutionSaturationModel LlysineH2O; rhoSolution 1080;")
        )->Csat(313.15),
        1080*0.96/1.96,
        1080*0.96/1.96,
        1e-2
    );

    nFailed += check
    (
        "supersaturation of 0.12 kg/kg over 0.1 kg/kg",
        K2SO4->supersaturation(1080*0.12/1.12, 1080*0.1/1.1),
        0.2,
        1,
        1e-13
    );

    return nFailed;
}


//- The rates of change of the moments in the length for a growth rate and
//  nuclei that depend on the supersaturation only
scalarList momentRates
(
    const scalarList& m,
    const scalar mass,
    const scalar crystalMass,
    const scalar Csat,
    const dictionary& coeffs
)
{
    const dictionary& growthDict = coeffs.subDict("growthModel");
    const dictionary& nucleationDict = coeffs.subDict("nucleationModel");

    const scalar sigma = supersaturation(mass - crystalMass*m[3], Csat);

    const scalar Cg = dimensionedScalar("Cg", growthDict).value();
    const scalar CgDiss = dimensionedScalar("CgDiss", growthDict).value();
    const scalar p = growthDict.get<scalar>("powCoeff");
    const scalar pDiss = growthDict.get<scalar>("powCoeffDiss");

    const scalar kb = dimensionedScalar("kb", nucleationDict).value();
    const scalar b = nucleationDict.get<scalar>("powCoeff");
    const scalar x0 =
        dimensionedScalar("nucleationSize", nucleationDict).value();

    const scalar G =
        sigma > 0
      ? Cg*Foam::pow(sigma, p)
      : -CgDiss*Foam::pow(max(-sigma, 0.0), pDiss);

    const scalar J = sigma > 0 ? kb*Foam::pow(sigma, b) : 0;

    scalarList rates(m.size());

    forAll(rates, k)
    {
        rates[k] = (k > 0 ? k*G*m[k - 1] : 0) + J*Foam::pow(x0, k);
    }

    return rates;
}


//- Integrate the moments of a cell from m over the time given
void integrateReference
(
    scalarList& m,
    const scalar time,
    const label nSteps,
    const scalar mass,
    const scalar crystalMass,
    const scalar Csat,
    const dictionary& coeffs
)
{
    const scalar dt = time/nSteps;

    for (label stepi = 0; stepi < nSteps; stepi++)
    {
        const scalarList start(m);
        const scalarList stage({0.5, 0.5, 1, 0});
        const scalarList weight({1.0/6, 1.0/3, 1.0/3, 1.0/6});
        scalarList y(start);

        forAll(weight, i)
        {
            const scalarList k
            (
                momentRates(y, mass, crystalMass, Csat, coeffs)
            );

            forAll(m, mi)
            {
                m[mi] += weight[i]*dt*k[mi];
                y[mi] = start[mi] + stage[i]*dt*k[mi];
            }
        }
    }
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    label nFailed = checkLaws(mesh);

    Info<< nl << "Check 2: crystals and solute in four cells" << endl;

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

    autoPtr<populationBalanceModel> populationBalance
    (
        populationBalanceModel::New
        (
            "populationBalance",
            populationBalanceProperties,
            phi
        )
    );

    const dictionary& coeffs =
        populationBalanceProperties.subDict("univariateCoeffs");

    const dictionary& exchangeDict = coeffs.subDict("soluteExchange");

    const scalar crystalMass =
        dimensionedScalar("rhoCrystal", exchangeDict).value()
       *exchangeDict.get<scalar>("shapeFactor");

    autoPtr<solutionSaturationModel> saturation
    (
        solutionSaturationModel::New(exchangeDict.subDict("saturationModel"))
    );

    // The fields the exchange has read, the test having none
    const volScalarField& T = mesh.lookupObject<volScalarField>("T");
    const volScalarField& C = mesh.lookupObject<volScalarField>("C");
    const volScalarField& sigma = mesh.lookupObject<volScalarField>("sigma");

    const bool aggregating = coeffs.get<Switch>("aggregation");

    const scalar tolerance =
        coeffs.subDict("odeCoeffs").getOrDefault<Switch>("solveOde", true)
      ? 1e-6
      : 5e-3;

    const label nMoments = 6;

    List<scalarList> moments(mesh.nCells(), scalarList(nMoments));
    scalarList mass(mesh.nCells());
    scalarList sigma0(mesh.nCells());

    forAll(moments, celli)
    {
        for (label k = 0; k < nMoments; k++)
        {
            moments[celli][k] = mesh.lookupObject<volScalarField>
            (
                "moment." + Foam::name(k) + ".populationBalance"
            )[celli];
        }

        mass[celli] = C[celli] + crystalMass*moments[celli][3];
        sigma0[celli] = sigma[celli];
    }

    const List<scalarList> startMoments(moments);

    while (runTime.run())
    {
        runTime++;
        populationBalance->solve();

        // The outer iterations of a solver: the step is the same
        if (runTime.timeIndex() % 2)
        {
            populationBalance->solve();
        }
    }

    const scalar endTime = runTime.value();

    forAll(moments, celli)
    {
        Info<< nl << "  Cell " << celli << ", sigma from " << sigma0[celli]
            << " to " << sigma[celli] << endl;

        if (!aggregating)
        {
            integrateReference
            (
                moments[celli],
                endTime,
                100000,
                mass[celli],
                crystalMass,
                saturation->Csat(T[celli]),
                coeffs
            );

            for (label k = 0; k < nMoments; k++)
            {
                nFailed += check
                (
                    "moment " + Foam::name(k),
                    mesh.lookupObject<volScalarField>
                    (
                        "moment." + Foam::name(k) + ".populationBalance"
                    )[celli],
                    moments[celli][k],
                    moments[celli][k],
                    tolerance
                );
            }
        }
        else
        {
            const scalar change =
                mag
                (
                    mesh.lookupObject<volScalarField>
                    (
                        "moment.0.populationBalance"
                    )[celli]/startMoments[celli][0]
                  - 1
                );

            nFailed += check
            (
                "relative change of the number of crystals above 1e-3",
                min(change, scalar(1e-3)),
                1e-3,
                1,
                0
            );
        }

        nFailed += check
        (
            "mass of the solute and the crystals",
            C[celli]
          + crystalMass
           *mesh.lookupObject<volScalarField>
            (
                "moment.3.populationBalance"
            )[celli],
            mass[celli],
            mass[celli],
            1e-12
        );

        nFailed += check
        (
            "supersaturation on the side it started from",
            min(sigma[celli]*sign(sigma0[celli]), scalar(0)),
            0,
            1,
            mag(sigma0[celli]) < 1e-12 ? 1e-12 : 1e-9
        );
    }

    // The cell at saturation
    for (label k = 0; !aggregating && k < nMoments; k++)
    {
        nFailed += check
        (
            "moment " + Foam::name(k) + " at saturation",
            moments[1][k],
            startMoments[1][k],
            startMoments[1][k],
            1e-9
        );
    }

    if (nFailed)
    {
        FatalErrorInFunction
            << nFailed << " checks failed." << exit(FatalError);
    }

    Info<< nl << "All checks passed." << nl << nl << "End" << endl;

    return 0;
}


// ************************************************************************* //
