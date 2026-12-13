/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2015-2018 by Alberto Passalacqua
    Contributed 2018-07-31 to the OpenFOAM Foundation
    Copyright (C) 2018 OpenFOAM Foundation
    Copyright (C) 2019-2026 Alberto Passalacqua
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

\*---------------------------------------------------------------------------*/

#include "mixingPopulationBalance.H"
#include "addToRunTimeSelectionTable.H"
#include "supportType.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace PDFTransportModels
{
namespace populationBalanceModels
{
    defineTypeNameAndDebug(mixingPopulationBalance, 0);
    addToRunTimeSelectionTable
    (
        populationBalanceModel,
        mixingPopulationBalance,
        dictionary
    );
}
}
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::PDFTransportModels::populationBalanceModels::mixingPopulationBalance
::mixingPopulationBalance
(
    const word& name,
    const dictionary& dict,
    const surfaceScalarField& phi
)
:
    populationBalanceModel(name, dict, phi),
    odeType(phi.mesh(), dict),
    mixingModel_
    (
        new Foam::PDFTransportModels::mixingModels::turbulentMixing
        (
            "mixing",
            dict.subDict("mixing"),
            phi
        )
    ),
    minMixtureFractionVariance_
    (
        dict.lookupOrDefault<scalar>("minMixtureFractionVariance", 1.0e-4)
    ),
    minEnvironmentWeight_
    (
        dict.lookupOrDefault<scalar>("minEnvironmentWeight", 1.0e-6)
    ),
    p1_
    (
        mixingModel_().quadrature().nodes()[0].weight()
    ),
    xi1_
    (
        mixingModel_().quadrature().nodes()[0].abscissae()[0]
    ),
    p2_
    (
        mixingModel_().quadrature().nodes()[1].weight()
    ),
    xi2_
    (
        mixingModel_().quadrature().nodes()[1].abscissae()[0]
    ),
    meanXi_
    (
        mixingModel_().quadrature().moments()[1]
    ),
    meanMomentsQuadrature_
    (
        name + "MeanMoments",
        phi_.mesh(),
        List<supportType>(1, supportType::RPlus)
    ),
    meanMomentsVarianceQuadrature_
    (
        name + "MeanMomentsVariance",
        phi_.mesh(),
        List<supportType>(1, supportType::RPlus)
    ),
    meanMomentsAdvection_
    (
        univariateMomentAdvection::New
        (
            meanMomentsQuadrature_.subDict("momentAdvection"),
            meanMomentsQuadrature_,
            phi_,
            supportType::RPlus
        )
    ),
    meanMomentsVarianceAdvection_
    (
        univariateMomentAdvection::New
        (
            meanMomentsVarianceQuadrature_.subDict("momentAdvection"),
            meanMomentsVarianceQuadrature_,
            phi_,
            supportType::RPlus
        )
    ),
    meanMoments_
    (
        meanMomentsQuadrature_.moments()
    ),
    meanMomentsVariance_
    (
        meanMomentsVarianceQuadrature_.moments()
    ),
    envOneQuadrature_
    (
        IOobject::groupName
        (
            "quadratureProperties",
            meanMomentsQuadrature_.name()
        ),
        "envOneQuadrature",
        meanMomentsQuadrature_.moments()
    ),
    envTwoQuadrature_
    (
        IOobject::groupName
        (
            "quadratureProperties",
            meanMomentsQuadrature_.name()
        ),
        "envTwoQuadrature",
        meanMomentsQuadrature_.moments()
    ),
    mEnvOne_(envOneQuadrature_.moments()),
    mEnvTwo_(envTwoQuadrature_.moments()),
    aggregation_(dict.lookup("aggregation")),
    breakup_(dict.lookup("breakup")),
    growth_(dict.lookup("growth")),
    nucleation_(dict.lookup("nucleation")),
    aggregationKernel_
    (
        Foam::populationBalanceSubModels::aggregationKernel::New
        (
            dict.subDict("aggregationKernel"),
            phi_.mesh()
        )
    ),
    breakupKernel_
    (
        Foam::populationBalanceSubModels::breakupKernel::New
        (
            dict.subDict("breakupKernel"),
            phi_.mesh()
        )
    ),
    growthModel_
    (
        Foam::populationBalanceSubModels::growthModel::New
        (
            dict.subDict("growthModel"),
            phi_.mesh()
        )
    ),
    diffusionModel_
    (
        Foam::populationBalanceSubModels::diffusionModel::New
        (
            dict.subDict("diffusionModel")
        )
    ),
    nucleationModel_
    (
        Foam::populationBalanceSubModels::nucleationModel::New
        (
            dict.subDict("nucleationModel"),
            phi_.mesh()
        )
    ),
    envMixingModel_
    (
        Foam::populationBalanceSubModels::environmentMixingModel::New
        (
            dict.subDict("environmentMixingModel"),
            phi_.mesh()
        )
    )

{
    if (mixingModel_().quadrature().nodes().size() != 2)
    {
         FatalErrorInFunction
            << "The mixingPbe model can only be used with two environments."
            << endl << "The mixing model must use two quadrature nodes."
            << abort(FatalError);
    }

    // Compute moments in the environments
    calcEnvironmentMoments();

    // Update quadrature in the environments
    envOneQuadrature_.updateQuadrature();
    envTwoQuadrature_.updateQuadrature();
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::PDFTransportModels::populationBalanceModels::mixingPopulationBalance
::~mixingPopulationBalance()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void Foam::PDFTransportModels::populationBalanceModels::mixingPopulationBalance
::calcEnvironmentMoments()
{
    const volScalarMomentFieldSet& mXi
    (
        mixingModel_().quadrature().moments()
    );

    const volScalarMoment& xiMean_ = mXi[1];
    const volScalarMoment& xiMTwo_ = mXi[2];

    // Compute variance of the mixture fraction
    const volScalarField xiVariance(xiMTwo_ - sqr(xiMean_));

    // Difference between abscissae of the mixture fraction
    volScalarField xiDiff(xi1_ - xi2_);

    // The moments of the two environments solve
    //
    //     p1 m1 + p2 m2 = <m>,  p1 xi1 m1 + p2 xi2 m2 = <xi m>,
    //
    // which requires the environments apart: the variance of the mixture
    // fraction, p1 p2 (xi1 - xi2)^2, above minMixtureFractionVariance and
    // both weights above minEnvironmentWeight. The solution is a population
    // only where <xi m>/<m> lies between xi1 and xi2 for every moment. In
    // any other cell the fluid is taken as mixed: both environments hold
    // the mean moments, which conserves them.
    forAll(xiDiff, celli)
    {
        bool apart =
            xiVariance[celli] > minMixtureFractionVariance_
         && p1_[celli] > minEnvironmentWeight_
         && p2_[celli] > minEnvironmentWeight_;

        if (apart)
        {
            forAll(mEnvOne_, mi)
            {
                mEnvOne_[mi][celli] =
                    (
                        meanMomentsVariance_[mi][celli]
                      - meanMoments_[mi][celli]*xi2_[celli]
                    )/(p1_[celli]*xiDiff[celli]);

                mEnvTwo_[mi][celli] =
                    (
                        meanMoments_[mi][celli]*xi1_[celli]
                      - meanMomentsVariance_[mi][celli]
                    )/(p2_[celli]*xiDiff[celli]);

                // Round-off of a population that is all in one environment
                // is not a negative one
                const scalar small =
                    1e-12*mag(meanMoments_[mi][celli])
                   /min(p1_[celli], p2_[celli]);

                if
                (
                    mEnvOne_[mi][celli] < -small
                 || mEnvTwo_[mi][celli] < -small
                )
                {
                    apart = false;
                }
                else
                {
                    mEnvOne_[mi][celli] = max(mEnvOne_[mi][celli], scalar(0));
                    mEnvTwo_[mi][celli] = max(mEnvTwo_[mi][celli], scalar(0));
                }
            }
        }

        if (!apart)
        {
            forAll(mEnvOne_, mi)
            {
                mEnvOne_[mi][celli] = meanMoments_[mi][celli];
                mEnvTwo_[mi][celli] = meanMoments_[mi][celli];
            }
        }
    }

    forAll(mEnvOne_, mi)
    {
        mEnvOne_[mi].correctBoundaryConditions();
        mEnvTwo_[mi].correctBoundaryConditions();
    }
}


void Foam::PDFTransportModels::populationBalanceModels::mixingPopulationBalance
::calcMixedMoments()
{
    forAll(meanMoments_, mi)
    {
        meanMoments_[mi] == p1_*mEnvOne_[mi] + p2_*mEnvTwo_[mi];

        meanMomentsVariance_[mi] ==
            p1_*xi1_*mEnvOne_[mi] + p2_*xi2_*mEnvTwo_[mi];
    }
}


void
Foam::PDFTransportModels::populationBalanceModels::mixingPopulationBalance
::updateCellMomentSource(const label)
{}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::mixingPopulationBalance
::cellMomentSource
(
    const labelList& momentOrder,
    const label celli,
    const scalarQuadratureApproximation& quadrature,
    const label environment
)
{
    scalar source = 0.0;
    if (aggregation_)
    {
        source +=
            aggregationKernel_->aggregationSource
            (
                momentOrder,
                celli,
                quadrature,
                environment
            );
    }
    if (breakup_)
    {
        source +=
            breakupKernel_->breakupSource
            (
                momentOrder,
                celli,
                quadrature
            );
    }
    if (growth_)
    {
        source +=
            growthModel_->phaseSpaceConvection
            (
                momentOrder,
                celli,
                quadrature
            );
    }
    if (nucleation_)
    {
        // J times the share of a nucleus in the moment, c x_0^(k + q)
        // (quadratureNode), in the environment
        const volScalarNode& node0 = quadrature.nodes()[0];

        source +=
            node0.shareCoefficient(celli)
           *nucleationModel_->nucleationSource
            (
                momentOrder[0] + node0.shareOrder(),
                celli,
                environment
            );
    }

    return source;
}

Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::mixingPopulationBalance
::realizableCo() const
{
    return
        min
        (
            meanMomentsAdvection_().realizableCo(),
            meanMomentsVarianceAdvection_().realizableCo()
        );
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::mixingPopulationBalance
::CoNum() const
{
    return 0.0;
}


void Foam::PDFTransportModels::populationBalanceModels::mixingPopulationBalance
::solve()
{
    // The old-time moments exist before the sources overwrite the current
    // ones, so that the time derivative below is the one over the step
    forAll(meanMoments_, mi)
    {
        meanMoments_[mi].oldTime();
        meanMomentsVariance_[mi].oldTime();
    }

    // The population is shared out between the environments, changed by
    // its sources in each and put together again before the mixing model
    // is solved, so that the moments weighted by the mixture fraction and
    // the mixture fractions are of the same time. With the mixing model
    // solved first, a population held by one stream alone gives the other
    // environment a negative population.
    Info << "Solving population balance" << endl;

    // The kernels read the flow as it is at the start of the step, and are
    // shared by the two environments
    if (aggregation_)
    {
        aggregationKernel_->preUpdate();
    }

    if (breakup_)
    {
        breakupKernel_->preUpdate();
    }

    calcEnvironmentMoments();

    odeType::solve(envOneQuadrature_, 1);
    odeType::solve(envTwoQuadrature_, 2);

    calcMixedMoments();

    // Solve mixingModel
    Info << "Solving mixing model" << endl;

    mixingModel_().solve();

    // Update PBE advection
    meanMomentsAdvection_().update();
    meanMomentsVarianceAdvection_().update();

    // List of moment transport equations for the mean moments
    PtrList<fvScalarMatrix> meanMomentEqns
    (
        meanMomentsQuadrature_.nMoments()
    );

    // List of moment transport equations for the variance of the mean moments
    PtrList<fvScalarMatrix> meanMomentVarianceEqns
    (
        meanMomentsVarianceQuadrature_.nMoments()
    );

    // Solve moment transport equations
    forAll(meanMomentsQuadrature_.moments(), momenti)
    {
        volScalarMoment& meanM
        (
            meanMomentsQuadrature_.moments()[momenti]
        );

        meanMomentEqns.set
        (
            momenti,
            new fvScalarMatrix
            (
                fvm::ddt(meanM)
              + meanMomentsAdvection_().divMoments()[momenti]
              - diffusionModel_->momentDiff(meanM)
            )
        );

        volScalarMoment& varM
        (
            meanMomentsVarianceQuadrature_.moments()[momenti]
        );

        meanMomentVarianceEqns.set
        (
            momenti,
            new fvScalarMatrix
            (
                fvm::ddt(varM)
              + meanMomentsVarianceAdvection_().divMoments()[momenti]
              - diffusionModel_->momentDiff(varM)
              ==
                envMixingModel_->K
                    (
                        meanM,
                        varM,
                        meanXi_
                    )
            )
        );
    }

    // Finish solving for moments: what the sources changed enters as the
    // time derivative of the moments they overwrote
    forAll (meanMomentEqns, mEqni)
    {
        const volScalarMoment& meanM
        (
            meanMomentsQuadrature_.moments()[mEqni]
        );

        const volScalarMoment& varM
        (
            meanMomentsVarianceQuadrature_.moments()[mEqni]
        );

        meanMomentEqns[mEqni] -= fvc::ddt(meanM);
        meanMomentVarianceEqns[mEqni] -= fvc::ddt(varM);

        meanMomentVarianceEqns[mEqni].relax();
        meanMomentVarianceEqns[mEqni].solve();

        meanMomentEqns[mEqni].relax();
        meanMomentEqns[mEqni].solve();
    }

    meanMomentsQuadrature_.updateQuadrature();
    meanMomentsVarianceQuadrature_.updateQuadrature();
}


bool Foam::PDFTransportModels::populationBalanceModels::mixingPopulationBalance
::readIfModified()
{
    if (populationBalanceProperties_.modified())
    {
        odeType::read
        (
            populationBalanceProperties_.subDict(type() + "Coeffs")
        );
        return true;
    }

    return false;
}

// ************************************************************************* //
