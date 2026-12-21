/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 OpenQBMM contributors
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
    Test-CrystallizationModels

Description
    Unit checks for libcrystallizationModels:
    - solutionSaturationModel runtime selection and solubility monotonicity
      (K2SO4H2O, KDPH2O, LlysineH2O);
    - competitiveAdsorption and impurityIncorporationModel (CAM, BPS)
      coverage, inhibition, deposit ratio bounds, and zero-impurity limit;
    - crystallization growthModel, nucleationModel (visibleBoundaryFlux
      selected as the type crystalPopulationBalance recognises), and volume
      conservation of the breakup source breakupKernel::nodeSource;
    - crystallizationPopulationBalanceModel::requiredImpurityFields mapping;
    - realizableOdeSolver explicit Euler hooks (updateMomentsFromQuadrature and
      acceptMomentUpdate);
    - crystalPopulationBalance source conservation (solveSources false, growth,
      speciesConsumptionLimit, standalone breakup, and readIfModified);
    - crysImpurityPopulationBalanceX budget-limited explicit Euler acceptance.

\*---------------------------------------------------------------------------*/

#include "fvCFD.H"
#include "solutionSaturationModel.H"
#include "impurityAdsorptionModel.H"
#include "impurityIncorporationModel.H"
#include "growthModel.H"
#include "nucleationModel.H"
#include "visibleBoundaryFlux.H"
#include "breakupKernel.H"
#include "crystallizationPopulationBalanceModel.H"
#include "quadratureApproximations.H"
#include "realizableOdeSolver.H"

#include <cmath>

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{

label nFailed = 0;

void check(const word& name, const bool ok, const string& detail = "")
{
    if (ok)
    {
        Info<< "    passed: " << name << nl;
    }
    else
    {
        nFailed++;
        Info<< "    FAILED: " << name << " " << detail.c_str() << nl;
    }
}


class eulerHookProbe
:
    public realizableOdeSolver<volScalarMoment, volScalarNode>
{
    bool updateMoments_;
    mutable label updateMomentsCalls_;
    label acceptCalls_;

protected:

    virtual void updateCellMomentSource(const label)
    {}

    virtual bool updateMomentsFromQuadrature() const
    {
        updateMomentsCalls_++;
        return updateMoments_;
    }

    virtual bool acceptMomentUpdate(const label)
    {
        acceptCalls_++;
        return true;
    }

    virtual scalar cellMomentSource
    (
        const labelList& momentOrder,
        const label,
        const scalarQuadratureApproximation&,
        const label
    )
    {
        return momentOrder[0] == 0 ? 1.0e5 : 0.0;
    }

public:

    eulerHookProbe
    (
        const fvMesh& mesh,
        const dictionary& dict,
        const bool updateMoments
    )
    :
        realizableOdeSolver<volScalarMoment, volScalarNode>(mesh, dict),
        updateMoments_(updateMoments),
        updateMomentsCalls_(0),
        acceptCalls_(0)
    {}

    void run(scalarQuadratureApproximation& quadrature)
    {
        this->solve(quadrature, 0);
    }

    label updateMomentsCalls() const
    {
        return updateMomentsCalls_;
    }

    label acceptCalls() const
    {
        return acceptCalls_;
    }
};

} // End anonymous namespace


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    #include "setRootCase.H"
    #include "createTime.H"
    #include "createMesh.H"

    volScalarField T
    (
        IOobject("T", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("T", dimTemperature, 298.15)
    );

    volScalarField C
    (
        IOobject("C", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("C", dimDensity, 150.0)
    );

    volScalarField Ci
    (
        IOobject("Ci", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("Ci", dimDensity, 2.0)
    );

    // 1. Solution saturation models
    {
        const wordList satNames({"K2SO4H2O", "KDPH2O", "LlysineH2O"});

        volScalarField Thigh
        (
            IOobject("Thigh", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
            mesh,
            dimensionedScalar("Thigh", dimTemperature, 323.15)
        );

        forAll(satNames, i)
        {
            dictionary d;
            d.add("solutionSaturationModel", satNames[i]);

            autoPtr<solutionSaturationModel> model
            (
                solutionSaturationModel::New(d, mesh)
            );

            const volScalarField cLow(model->Csat(T));
            const volScalarField cHigh(model->Csat(Thigh));

            check
            (
                satNames[i] + " positive and increasing with T",
                std::isfinite(cLow[0])
             && cLow[0] > 0.0
             && cHigh[0] > cLow[0]
            );

            if (satNames[i] == "K2SO4H2O")
            {
                const scalar expected =
                    -688.302247 + 3.59000071*298.15
                  - 0.00294146913*sqr(298.15);

                check
                (
                    "K2SO4H2O matches default polynomial at 298.15 K",
                    mag(cLow[0] - expected) <= 1e-10*mag(expected)
                );
            }
        }
    }

    // Create supersaturation field for growth/impurity checks
    dictionary k2Dict;
    k2Dict.add("solutionSaturationModel", word("K2SO4H2O"));
    autoPtr<solutionSaturationModel> satModel
    (
        solutionSaturationModel::New(k2Dict, mesh)
    );
    const volScalarField Csat(satModel->Csat(T));

    volScalarField sigma
    (
        IOobject("sigma", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        (C - Csat)/max(Csat, dimensionedScalar("minCsat", dimDensity, SMALL))
    );

    // 2. Competitive adsorption model
    {
        dictionary adsDict
        (
            IStringStream
            (
                "Ki Ki [-1 3 0 0 0 0 0] 0.5;"
                "Ks Ks [-1 3 0 0 0 0 0] 0.01;"
            )()
        );

        autoPtr<populationBalanceSubModels::impurityAdsorptionModel> ads
        (
            populationBalanceSubModels::impurityAdsorptionModel::New
            (
                adsDict,
                mesh
            )
        );

        const scalar expectedTheta =
            0.5*2.0/(1.0 + 0.5*2.0 + 0.01*150.0);

        check
        (
            "competitiveAdsorption Langmuir coverage",
            mag(ads->theta(0) - expectedTheta) <= 1e-12
        );
    }

    // 3. Impurity incorporation models (CAM & BPS)
    {
        const scalar rhoHost = 2000.0;
        const scalar kv = constant::mathematical::pi/6.0;

        dictionary camDict
        (
            IStringStream
            (
                "impurityIncorporationModel CAM;"
                "Ki Ki [-1 3 0 0 0 0 0] 0.5;"
                "Ks Ks [-1 3 0 0 0 0 0] 0.01;"
                "eta 0.01;"
                "rhoi 1200.0;"
            )()
        );

        autoPtr<populationBalanceSubModels::impurityIncorporationModel> cam
        (
            populationBalanceSubModels::impurityIncorporationModel::New
            (
                camDict,
                mesh,
                rhoHost,
                kv
            )
        );

        const scalar fInh = cam->growthFactor(0);
        const scalar rInc = cam->depositRatio(0, 1e-6);

        check
        (
            "CAM growthFactor and depositRatio within physical bounds",
            fInh > 0.0 && fInh < 1.0 && rInc > 0.0 && rInc <= cam->rMax()
        );

        dictionary bpsDict
        (
            IStringStream
            (
                "impurityIncorporationModel BPS;"
                "keq 0.05;"
                "deltaB deltaB [0 1 0 0 0 0 0] 1e-4;"
                "D D [0 2 -1 0 0 0 0] 1e-9;"
                "rMax 0.2;"
            )()
        );

        autoPtr<populationBalanceSubModels::impurityIncorporationModel> bps
        (
            populationBalanceSubModels::impurityIncorporationModel::New
            (
                bpsDict,
                mesh,
                rhoHost,
                kv
            )
        );

        const scalar rSlow = bps->depositRatio(0, 1e-8);
        const scalar rFast = bps->depositRatio(0, 1e-5);

        check
        (
            "BPS effective segregation increases with growth rate",
            rSlow > 0.0 && rFast > rSlow && rFast <= bps->rMax()
        );

        // Zero-impurity limit
        Ci = dimensionedScalar("zeroCi", dimDensity, 0.0);
        cam->correct();
        bps->correct();

        check
        (
            "CAM and BPS zero-impurity limit gives f_inh=1 and r_inc=0",
            mag(cam->growthFactor(0) - 1.0) <= 1e-12
         && mag(cam->depositRatio(0, 1e-6)) <= 1e-12
         && mag(bps->depositRatio(0, 1e-6)) <= 1e-12
        );

        Ci = dimensionedScalar("restoreCi", dimDensity, 2.0);
    }

    // 4. Growth, nucleation (visibleBoundaryFlux), and breakup
    {
        dictionary gDict
        (
            IStringStream
            (
                "growthModel coolCrysGrowth;"
                "Cg Cg [0 1 -1 0 0 0 0] 1e-6;"
                "powCoeff 1.0;"
            )()
        );

        autoPtr<populationBalanceSubModels::growthModel> growth
        (
            populationBalanceSubModels::growthModel::New(gDict, mesh)
        );

        const scalar kg = growth->Kg(1e-4, 0);
        check
        (
            "coolCrysGrowth positive rate at positive supersaturation",
            mag(kg - 1e-6*sigma[0]) <= 1e-14
        );

        dictionary nucDict
        (
            IStringStream
            (
                "nucleationModel visibleBoundaryFlux;"
                "amplitude amplitude [0 -3 -1 0 0 0 0] 1e6;"
                "timeScale 10.0;"
                "inletMedian inletMedian [0 1 0 0 0 0 0] 50e-6;"
                "initialUnresolvedM3 1e-5;"
            )()
        );

        autoPtr<populationBalanceSubModels::nucleationModel> nuc
        (
            populationBalanceSubModels::nucleationModel::New(nucDict, mesh)
        );

        // crystalPopulationBalance leaves this source out of the solute
        // coupling by recognising its type
        check
        (
            "visibleBoundaryFlux is selected as a visibleBoundaryFlux",
            isA<populationBalanceSubModels::nucleationModels::visibleBoundaryFlux>
            (
                nuc()
            )
        );

        dictionary brkDict
        (
            IStringStream
            (
                "breakupKernel tubBreakup;"
                "daughterDistribution { daughterDistribution symmetricFragmentation; }"
                "des des [1 -3 0 0 0 0 0] 1000.0;"
                "vis vis [1 -1 -1 0 0 0 0] 1e-3;"
                "Df Df [0 0 0 0 0 0 0] 2.5;"
                "R0 R0 [0 1 0 0 0 0 0] 5e-6;"
                "useConstantEpsilon true;"
                "constantEpsilon constantEpsilon [0 2 -3 0 0 0 0] 0.1;"
                "Cb Cb [0 0 0 0 0 0 0] 1.0;"
            )()
        );

        autoPtr<populationBalanceSubModels::breakupKernel> brk
        (
            populationBalanceSubModels::breakupKernel::New(brkDict, mesh)
        );

        // The breakup source of a node is the moment of its daughters less
        // that of the parent, zero for the volume
        const scalar L = 2.0e-4;
        const scalar m3Source = brk->nodeSource(L, L, 0, 3);

        check
        (
            "breakupKernel::nodeSource conserves L^3",
            mag(m3Source) <= 1e-12*pow3(L)
        );
    }

    // 5. Required impurity field mapping on crystallizationPopulationBalanceModel
    {
        dictionary emptyDict;

        check
        (
            "requiredImpurityFields for crystal is empty",
            crystallizationPopulationBalanceModel::requiredImpurityFields
            (
                "crystal", emptyDict
            ).empty()
        );

        check
        (
            "requiredImpurityFields for crysImpurityPopulationBalance is (Ci)",
            crystallizationPopulationBalanceModel::requiredImpurityFields
            (
                "crysImpurityPopulationBalance", emptyDict
            ) == wordList(1, "Ci")
        );

        check
        (
            "requiredImpurityFields for crysImpurityPopulationBalanceX is (Ci)",
            crystallizationPopulationBalanceModel::requiredImpurityFields
            (
                "crysImpurityPopulationBalanceX", emptyDict
            ) == wordList(1, "Ci")
        );

        check
        (
            "requiredImpurityFields for crysDualImpurityPopulationBalance is (Ci1 Ci2)",
            crystallizationPopulationBalanceModel::requiredImpurityFields
            (
                "crysDualImpurityPopulationBalance", emptyDict
            ) == wordList({"Ci1", "Ci2"})
        );

        check
        (
            "requiredImpurityFields for twoPopulationBalanceSystem is empty",
            crystallizationPopulationBalanceModel::requiredImpurityFields
            (
                "twoPopulationBalanceSystem", emptyDict
            ).empty()
        );
    }

    // 6. realizableOdeSolver explicit Euler hooks
    surfaceScalarField phi
    (
        IOobject("phi", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar("zero", dimVolume/dimTime, 0.0)
    );

    runTime.setDeltaT(0.2);

    {
        scalarQuadratureApproximation quad
        (
            "uniTest",
            mesh,
            List<supportType>(1, supportType::RPlus)
        );
        const scalar m3Before = quad.moments()(3)[0];

        dictionary probeDict
        (
            IStringStream
            (
                "odeCoeffs"
                "{"
                "    solveSources true;"
                "    solveOde     false;"
                "    ATol         1e-8;"
                "    RTol         1e-4;"
                "    fac          0.9;"
                "    facMin       0.5;"
                "    facMax       2.0;"
                "    minLocalDt   1e-6;"
                "}"
            )()
        );

        eulerHookProbe probe(mesh, probeDict, false);
        probe.run(quad);

        check
        (
            "explicit Euler calls updateMomentsFromQuadrature()",
            probe.updateMomentsCalls() >= 1
        );
        check
        (
            "explicit Euler calls acceptMomentUpdate() per cell",
            probe.acceptCalls() == mesh.nCells()
        );
        check
        (
            "explicit Euler preserves primary moment when updateMoments=false",
            mag(quad.moments()(3)[0] - m3Before) <= 1e-14*m3Before
        );
    }

    // 7. crystalPopulationBalance conservation, limits, breakup, readIfModified
    IOdictionary populationBalanceProperties
    (
        IOobject
        (
            "populationBalanceProperties",
            runTime.constant(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            true
        )
    );

    {
        const scalar rhopVal = 2666.0;
        const scalar kvVal = 0.523598775598;
        const scalar density = rhopVal*kvVal;
        const scalar dt = runTime.deltaTValue();

        auto makeCrystalDict = [&](const string& extraCoeffs, const string& odeExtra)
        {
            return dictionary
            (
                IStringStream
                (
                    "populationBalanceModel crystal;"
                    "crystalCoeffs"
                    "{"
                    "    sizeDefault 1e-6;"
                    "    minM0 1.0;"
                    "    rhop 2666.0;"
                    "    shapeFactor 0.523598775598;"
                    "    saturation on;"
                    "    saturationModel { solutionSaturationModel K2SO4H2O; }"
                    "    aggregation off;"
                    "    nucleation off;"
                    "    diffusionModel { diffusionModel none; }"
                    "    growthModel"
                    "    {"
                    "        growthModel coolCrysSizeEffectGrowth;"
                    "        minAbscissa 1e-9;"
                    "        maxAbscissa 2e-3;"
                    "        CgGrowth CgGrowth [0 1 -1 0 0 0 0] 9e-5;"
                    "        powCoeff 1.95;"
                    "        Lc Lc [0 0 1 0 0 0 0] 400e-6;"
                    "        qSize 4;"
                    "    }"
                    "    breakupKernel"
                    "    {"
                    "        breakupKernel powerLaw;"
                    "        Cb Cb [0 0 -1 0 0 0 0] 1;"
                    "        abscissaExponent 0;"
                    "        daughterDistribution"
                    "        {"
                    "            daughterDistribution symmetricFragmentation;"
                    "        }"
                    "    }"
                  + extraCoeffs
                  + "    odeCoeffs"
                    "    {"
                  + odeExtra
                  + "        ATol 1e-8;"
                    "        RTol 1e-4;"
                    "        fac 0.9;"
                    "        facMin 0.5;"
                    "        facMax 2.0;"
                    "        minLocalDt 1e-6;"
                    "    }"
                    "}"
                )()
            );
        };

        // 7a. solveSources false: no solute loss when supersaturated
        {
            C = dimensionedScalar("C", dimDensity, 200.0);
            sigma = (C - Csat)/max(Csat, dimensionedScalar("minCsat", dimDensity, SMALL));

            populationBalanceProperties.clear();
            populationBalanceProperties.merge
            (
                makeCrystalDict
                (
                    "speciesCoupled on; growth on; breakup off;",
                    "solveSources false;"
                )
            );

            autoPtr<crystallizationPopulationBalanceModel> pb
            (
                crystallizationPopulationBalanceModel::New
                (
                    "uniTest",
                    populationBalanceProperties,
                    phi
                )
            );

            const volScalarField& m3 =
                mesh.lookupObject<volScalarField>("moment.3.uniTest");
            const scalar m3Before = m3[0];

            pb->solve();

            check
            (
                "crystal solveSources=false yields zero SYact",
                mag(pb->SYact()[0]) <= SMALL
            );
            check
            (
                "crystal solveSources=false preserves M3",
                mag(m3[0] - m3Before) <= 1e-14*m3Before
            );
            check
            (
                "crystal readIfModified reads crystalCoeffs/odeCoeffs",
                pb->readIfModified()
            );
        }

        // 7b. Coupled growth: exact discrete M3/SYact mass balance
        {
            populationBalanceProperties.clear();
            populationBalanceProperties.merge
            (
                makeCrystalDict
                (
                    "speciesCoupled on; growth on; breakup off;",
                    "solveSources true;"
                )
            );

            autoPtr<crystallizationPopulationBalanceModel> pb
            (
                crystallizationPopulationBalanceModel::New
                (
                    "uniTest",
                    populationBalanceProperties,
                    phi
                )
            );

            const volScalarField& m3 =
                mesh.lookupObject<volScalarField>("moment.3.uniTest");
            const scalar m3Before = m3[0];

            pb->solve();

            const scalar solidDelta = density*(m3[0] - m3Before);
            const scalar liquidDelta = pb->SYact()[0]*dt;

            check
            (
                "crystal coupled growth produces positive SYact",
                liquidDelta > 0.0
            );
            check
            (
                "crystal coupled growth matches discrete M3 increment",
                mag(liquidDelta - solidDelta) <= 1e-12*max(solidDelta, SMALL)
            );
        }

        // 7c. speciesConsumptionLimit bounds both M3 and SYact conservatively
        {
            populationBalanceProperties.clear();
            populationBalanceProperties.merge
            (
                makeCrystalDict
                (
                    "speciesConsumptionLimit 1e-5; speciesCoupled on; growth on; breakup off;",
                    "solveSources true;"
                )
            );

            autoPtr<crystallizationPopulationBalanceModel> pb
            (
                crystallizationPopulationBalanceModel::New
                (
                    "uniTest",
                    populationBalanceProperties,
                    phi
                )
            );

            const volScalarField& m3 =
                mesh.lookupObject<volScalarField>("moment.3.uniTest");
            const scalar m3Before = m3[0];

            pb->solve();

            const scalar expected = 1e-5*C[0];
            const scalar solidDelta = density*(m3[0] - m3Before);
            const scalar liquidDelta = pb->SYact()[0]*dt;

            check
            (
                "crystal speciesConsumptionLimit caps SYact*dt",
                mag(liquidDelta - expected) <= 1e-10*expected
            );
            check
            (
                "crystal speciesConsumptionLimit conserves solid/liquid mass",
                mag(liquidDelta - solidDelta) <= 1e-12*expected
            );
        }

        // 7d. Standalone breakup increases M0 while conserving M3
        {
            populationBalanceProperties.clear();
            populationBalanceProperties.merge
            (
                makeCrystalDict
                (
                    "speciesCoupled off; growth off; breakup on;",
                    "solveSources true;"
                )
            );

            autoPtr<crystallizationPopulationBalanceModel> pb
            (
                crystallizationPopulationBalanceModel::New
                (
                    "uniTest",
                    populationBalanceProperties,
                    phi
                )
            );

            const volScalarField& m0 =
                mesh.lookupObject<volScalarField>("moment.0.uniTest");
            const volScalarField& m3 =
                mesh.lookupObject<volScalarField>("moment.3.uniTest");
            const scalar m0Before = m0[0];
            const scalar m3Before = m3[0];

            pb->solve();

            check
            (
                "crystal standalone breakup increases M0",
                m0[0] > m0Before
            );
            check
            (
                "crystal standalone breakup conserves M3",
                mag(m3[0] - m3Before) <= 1e-12*m3Before
            );
        }
    }

    // 8. crysImpurityPopulationBalanceX budget-limited explicit Euler acceptance
    {
        C = dimensionedScalar("C", dimDensity, 150.0);
        Ci = dimensionedScalar("Ci", dimDensity, 2.0);
        sigma = (C - Csat)/max(Csat, dimensionedScalar("minCsat", dimDensity, SMALL));
        runTime.setDeltaT(1.0);

        populationBalanceProperties.clear();
        populationBalanceProperties.merge
        (
            dictionary
            (
                IStringStream
                (
                    "populationBalanceModel crysImpurityPopulationBalanceX;"
                    "crysImpurityPopulationBalanceXCoeffs"
                    "{"
                    "    rhop 2666.0;"
                    "    shapeFactor 0.523598775598;"
                    "    speciesCoupled on;"
                    "    speciesConsumptionLimit 1e-5;"
                    "    nucleation off;"
                    "    growth on;"
                    "    aggregation off;"
                    "    breakup off;"
                    "    diffusionModel { diffusionModel none; }"
                    "    growthModel"
                    "    {"
                    "        growthModel coolCrysGrowth;"
                    "        minAbscissa 1e-9;"
                    "        maxAbscissa 1e-2;"
                    "        CgGrowth CgGrowth [0 1 -1 0 0 0 0] 1e-6;"
                    "        powCoeff 1;"
                    "    }"
                    "    impurityCoeffs"
                    "    {"
                    "        impurityIncorporationModel CAM;"
                    "        soluteField C;"
                    "        impurityField Ci;"
                    "        Ki Ki [-1 3 0 0 0 0 0] 0.5;"
                    "        Ks Ks [-1 3 0 0 0 0 0] 0.01;"
                    "        eta 0.01;"
                    "        rhoi 1200.0;"
                    "        surfaceFactor 3.14159265359;"
                    "        xNucleation 0;"
                    "    }"
                    "    odeCoeffs"
                    "    {"
                    "        solveSources true;"
                    "        solveOde false;"
                    "        ATol 1e-8;"
                    "        RTol 1e-4;"
                    "        fac 0.9;"
                    "        facMin 0.5;"
                    "        facMax 2.0;"
                    "        minLocalDt 1e-6;"
                    "    }"
                    "}"
                )()
            )
        );

        autoPtr<crystallizationPopulationBalanceModel> pb
        (
            crystallizationPopulationBalanceModel::New
            (
                "bivXTest",
                populationBalanceProperties,
                phi
            )
        );

        const volScalarField& m30 =
            mesh.lookupObject<volScalarField>("moment.3_0.bivXTest");
        const volScalarField& m31 =
            mesh.lookupObject<volScalarField>("moment.3_1.bivXTest");
        const scalar hostFactor = 2666.0*0.523598775598;
        const scalar dt = runTime.deltaTValue();
        const scalar m31Before = m31[0];
        const scalar initialHostMass = C[0] + hostFactor*m30[0];
        bool allStepsBounded = true;
        bool allStepsConserved = true;
        scalar totalImpurityTransfer = 0.0;

        for (label stepi = 0; stepi < 5; stepi++)
        {
            ++runTime;
            const scalar m30Before = m30[0];
            const scalar hostBudget = 1e-5*C[0];

            pb->solve();

            const scalar hostTransfer = pb->SYact()[0]*dt;
            const scalar hostSolid = hostFactor*(m30[0] - m30Before);
            const scalar hostScale = max(hostBudget, hostFactor*m30Before);

            allStepsBounded =
                allStepsBounded
             && mag(hostTransfer - hostBudget) <= 1e-10*hostBudget;
            allStepsConserved =
                allStepsConserved
             && mag(hostTransfer - hostSolid) <= 1e-12*hostScale;

            C[0] -= hostTransfer;
            Ci[0] -= pb->SIact(0)[0]*dt;
            totalImpurityTransfer += pb->SIact(0)[0]*dt;
            sigma =
                (C - Csat)
               /max(Csat, dimensionedScalar("minCsat", dimDensity, SMALL));
        }

        const scalar finalHostMass = C[0] + hostFactor*m30[0];

        check
        (
            "crysImpurityX explicit Euler accepts 5 budget-limited steps",
            allStepsBounded
        );
        check
        (
            "crysImpurityX explicit Euler conserves host mass across steps",
            allStepsConserved
         && mag(finalHostMass - initialHostMass) <= 1e-12*initialHostMass
        );
        check
        (
            "crysImpurityX explicit Euler transfers positive impurity",
            totalImpurityTransfer > 0.0 && m31[0] > m31Before
        );
    }

    if (nFailed > 0)
    {
        FatalErrorInFunction
            << nFailed << " check(s) failed." << exit(FatalError);
    }

    Info<< "\nEnd\n" << endl;

    return 0;
}


// ************************************************************************* //
