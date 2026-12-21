/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Junjie Li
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

#include "crysImpurityPopulationBalanceX.H"
#include "addToRunTimeSelectionTable.H"
#include "EulerDdtScheme.H"
#include "zeroGradientFvPatchField.H"

#include <cmath>

namespace Foam
{
namespace PDFTransportModels
{
namespace populationBalanceModels
{
    defineTypeNameAndDebug(crysImpurityPopulationBalanceX, 0);

    addToRunTimeSelectionTable
    (
        populationBalanceModel,
        crysImpurityPopulationBalanceX,
        dictionary
    );
}
}
}


namespace
{
    //- Statistics field with zero-gradient patches
    Foam::IOobject outputField
    (
        const Foam::word& name,
        const Foam::fvMesh& mesh
    )
    {
        return Foam::IOobject
        (
            name,
            mesh.time().timeName(),
            mesh,
            Foam::IOobject::NO_READ,
            Foam::IOobject::AUTO_WRITE
        );
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::crysImpurityPopulationBalanceX
(
    const word& name,
    const dictionary& dict,
    const surfaceScalarField& phi
)
:
    PDFTransportModel(name, dict, phi.mesh()),
    crystallizationPopulationBalanceModel(name, dict, phi),
    odeType(phi.mesh(), dict),
    quadrature_
    (
        name,
        phi.mesh(),
        List<supportType>({supportType::RPlus, supportType::ZeroOne})
    ),
    momentAdvection_
    (
        univariateMomentAdvection::New
        (
            quadrature_.subDict("momentAdvection"),
            quadrature_,
            phi,
            supportType::RPlus
        )
    ),
    nucleation_(dict.lookupOrDefault("nucleation", false)),
    growth_(dict.lookupOrDefault("growth", false)),
    aggregation_(dict.lookupOrDefault("aggregation", false)),
    breakup_(dict.lookupOrDefault("breakup", false)),
    speciesCoupled_(dict.lookupOrDefault("speciesCoupled", false)),
    nucleationModel_(),
    growthModel_(),
    aggregationKernel_(),
    breakupKernel_(),
    diffusionModel_
    (
        populationBalanceSubModels::diffusionModel::New
        (
            dict.subDict("diffusionModel")
        )
    ),
    rhop_
    (
        dimensionedScalar::getOrDefault
        (
            "rhop",
            dict,
            dimDensity,
            1000.0
        )
    ),
    shapeFactor_
    (
        dimensionedScalar::getOrDefault
        (
            "shapeFactor",
            dict,
            dimless,
            constant::mathematical::pi/6.0
        )
    ),
    impurityModel_
    (
        populationBalanceSubModels::impurityIncorporationModel::New
        (
            dict.subDict("impurityCoeffs"),
            phi.mesh(),
            rhop_.value(),
            shapeFactor_.value()
        )
    ),
    xNucleation_
    (
        dict.subDict("impurityCoeffs").lookupOrDefault<scalar>
        (
            "xNucleation",
            0.0
        )
    ),
    sourceConsistencyATol_
    (
        readScalar(dict.subDict("odeCoeffs").lookup("ATol"))
    ),
    hasM31_(false),
    L10_
    (
        outputField("L10.crysImpurityX", phi.mesh()),
        phi.mesh(),
        dimensionedScalar("zero", dimLength, 0.0),
        fvPatchFieldBase::zeroGradientType()
    ),
    L32_
    (
        outputField("L32.crysImpurityX", phi.mesh()),
        phi.mesh(),
        dimensionedScalar("zero", dimLength, 0.0),
        fvPatchFieldBase::zeroGradientType()
    ),
    meanX_
    (
        outputField("meanX.crysImpurityX", phi.mesh()),
        phi.mesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fvPatchFieldBase::zeroGradientType()
    ),
    solidImpurityFraction_
    (
        outputField("solidImpurityFraction.crysImpurityX", phi.mesh()),
        phi.mesh(),
        dimensionedScalar("zero", dimless, 0.0),
        fvPatchFieldBase::zeroGradientType()
    ),
    SYact_
    (
        outputField("SYact", phi.mesh()),
        phi.mesh(),
        dimensionedScalar("zero", dimDensity/dimTime, 0.0),
        fvPatchFieldBase::zeroGradientType()
    ),
    SIact_
    (
        outputField("SIact", phi.mesh()),
        phi.mesh(),
        dimensionedScalar("zero", dimDensity/dimTime, 0.0),
        fvPatchFieldBase::zeroGradientType()
    ),
    crystallizationSourceScale_(phi.mesh().nCells(), 1.0),
    speciesConsumptionLimit_
    (
        dict.lookupOrDefault<scalar>("speciesConsumptionLimit", 0.9)
    ),
    m30StepStart_(phi.mesh().nCells(), 0.0),
    m31StepStart_(phi.mesh().nCells(), 0.0),
    soluteStepBudget_(phi.mesh().nCells(), 0.0),
    impurityStepBudget_(phi.mesh().nCells(), 0.0)
{
    if (speciesConsumptionLimit_ <= 0 || speciesConsumptionLimit_ > 1)
    {
        FatalIOErrorInFunction(dict)
            << "speciesConsumptionLimit must lie in (0, 1], not "
            << speciesConsumptionLimit_ << exit(FatalIOError);
    }

    if (nucleation_)
    {
        nucleationModel_ = populationBalanceSubModels::nucleationModel::New
        (
            dict.subDict("nucleationModel"),
            phi.mesh()
        );
    }

    if (growth_)
    {
        const dictionary& growthDict = dict.subDict("growthModel");
        const word growthType(growthDict.lookup("growthModel"));

        if
        (
            growthType == "coolCrysGrowthDissolution"
         || growthType == "linearEvaporation"
         || growthType == "nonLinearEvaporation"
        )
        {
            FatalIOErrorInFunction(dict)
                << "crysImpurityPopulationBalanceX supports positive crystal "
                << "growth only; growth model '" << growthType
                << "' is not supported."
                << exit(FatalIOError);
        }

        growthModel_ = populationBalanceSubModels::growthModel::New
        (
            growthDict,
            phi.mesh()
        );
    }

    if (aggregation_)
    {
        aggregationKernel_ =
            populationBalanceSubModels::aggregationKernel::New
            (
                dict.subDict("aggregationKernel"),
                phi.mesh()
            );
    }

    if (breakup_)
    {
        breakupKernel_ = populationBalanceSubModels::breakupKernel::New
        (
            dict.subDict("breakupKernel"),
            phi.mesh()
        );
    }

    forAll(quadrature_.momentOrders(), orderi)
    {
        const labelList& order = quadrature_.momentOrders()[orderi];

        hasM31_ =
            hasM31_ || (order.size() == 2 && order[0] == 3 && order[1] == 1);
    }

    validateConfiguration();
    impurityModel_->preUpdate();
    updateStatistics();

    const scalarField initialM30
    (
        quadrature_.moments()(labelList({3, 0})).primitiveField()
    );
    scalarField initialM31(phi.mesh().nCells(), 0.0);

    forAll(initialM31, celli)
    {
        initialM31[celli] = m31(celli);
    }

    calcSpeciesTransfer(initialM30, initialM31);

    Info<< "Bivariate crystal coordinates: (L,x), x = r/rMax with rMax = "
        << impurityModel_->rMax() << nl
        << "Aggregation maps (L1,x1)+(L2,x2) to (cbrt(L1^3+L2^3), "
        << "(L1^3 x1+L2^3 x2)/(L1^3+L2^3)); breakup keeps x."
        << endl;
}


Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::~crysImpurityPopulationBalanceX()
{}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::validateConfiguration() const
{
    if (quadrature_.nDimensions() != 2)
    {
        FatalErrorInFunction
            << "crysImpurityPopulationBalanceX requires exactly two internal "
            << "coordinates (L,x), but found " << quadrature_.nDimensions()
            << abort(FatalError);
    }

    const labelList& nNodes = quadrature_.nNodes();

    if (nNodes.size() != 2 || nNodes[0] < 2 || nNodes[1] < 1)
    {
        FatalErrorInFunction
            << "crysImpurityPopulationBalanceX requires nNodes = [nL, nx] "
            << "with nL >= 2 and nx >= 1. Found nNodes " << nNodes
            << abort(FatalError);
    }

    const label nL = nNodes[0];
    const label nx = nNodes[1];
    const labelListList& orders = quadrature_.momentOrders();

    // Highest transported order in x
    label maxXOrder = 0;

    forAll(orders, orderi)
    {
        if (orders[orderi].size() != 2)
        {
            FatalErrorInFunction
                << "Moment order " << orders[orderi] << " is not bivariate."
                << abort(FatalError);
        }

        maxXOrder = max(maxXOrder, orders[orderi][1]);
    }

    // The conditional inversion stores conditional moments of order
    // 0 .. 2*nx - 1.
    if (maxXOrder < 1 || maxXOrder > 2*nx - 1)
    {
        FatalErrorInFunction
            << "The highest moment order in x is " << maxXOrder
            << ". With nx = " << nx << " conditional nodes it must lie in "
            << "[1, " << 2*nx - 1 << "]." << abort(FatalError);
    }

    // Expected moment set for nNodes = [nL, nx]:
    //  - size moments:  (p, 0), p = 0 .. 2*nL-1
    //  - mixed moments: (p, k), p = 0 .. nL-1, k = 1 .. maxXOrder
    const label nExpectedMoments = 2*nL + nL*maxXOrder;
    labelListList expectedMoments(nExpectedMoments);
    {
        label idx = 0;

        for (label p = 0; p < 2*nL; ++p)
        {
            expectedMoments[idx++] = labelList({p, 0});
        }

        for (label k = 1; k <= maxXOrder; ++k)
        {
            for (label p = 0; p < nL; ++p)
            {
                expectedMoments[idx++] = labelList({p, k});
            }
        }
    }

    if (orders.size() != nExpectedMoments)
    {
        FatalErrorInFunction
            << "For nNodes = [" << nL << ", " << nx << "] and x moments up "
            << "to order " << maxXOrder << " the moment set must be "
            << expectedMoments << ", but found " << orders
            << abort(FatalError);
    }

    forAll(expectedMoments, requiredi)
    {
        bool found = false;

        forAll(orders, orderi)
        {
            found =
                found
             || (
                    orders[orderi][0] == expectedMoments[requiredi][0]
                 && orders[orderi][1] == expectedMoments[requiredi][1]
                );
        }

        if (!found)
        {
            FatalErrorInFunction
                << "Missing required moment " << expectedMoments[requiredi]
                << " in " << orders << abort(FatalError);
        }
    }

    // The node list must contain every (i, j), i < nL, j < nx.
    const labelListList& nodeIndexes = quadrature_.nodeIndexes();

    if (nodeIndexes.size() != nL*nx)
    {
        FatalErrorInFunction
            << "For nNodes = [" << nL << ", " << nx << "] the node list must "
            << "have " << nL*nx << " entries, but found "
            << nodeIndexes.size() << ": " << nodeIndexes << abort(FatalError);
    }

    for (label i = 0; i < nL; ++i)
    {
        for (label j = 0; j < nx; ++j)
        {
            bool found = false;

            forAll(nodeIndexes, nodei)
            {
                found =
                    found
                 || (
                        nodeIndexes[nodei].size() == 2
                     && nodeIndexes[nodei][0] == i
                     && nodeIndexes[nodei][1] == j
                    );
            }

            if (!found)
            {
                FatalErrorInFunction
                    << "Missing required node (" << i << ' ' << j
                    << ") in node list " << nodeIndexes << abort(FatalError);
            }
        }
    }

    const dictionary& fieldInversionDict =
        quadrature_.subDict("basicMultivariateMomentInversion");
    const dictionary& advectionDict = quadrature_.subDict("momentAdvection");
    const dictionary& advectionInversionDict =
        advectionDict.found("basicMultivariateMomentInversion")
      ? advectionDict.subDict("basicMultivariateMomentInversion")
      : fieldInversionDict;

    if
    (
        word(quadrature_.lookup("fieldMomentInversion"))
            != "basicMultivariateFieldMomentInversion"
     || word(advectionDict.lookup("univariateMomentAdvection"))
            != "firstOrderKinetic"
     || word(fieldInversionDict.lookup("type")) != "conditionalGQMOM"
     || word(advectionInversionDict.lookup("type")) != "conditionalGQMOM"
    )
    {
        FatalErrorInFunction
            << "The (L,x) crystal model requires "
            << "basicMultivariateFieldMomentInversion, "
            << "firstOrderKinetic advection and conditionalGQMOM "
            << "moment inversion for both cell and face quadratures."
            << abort(FatalError);
    }

    const wordList fieldSupports(fieldInversionDict.lookup("supports"));
    const wordList advectionSupports
    (
        advectionInversionDict.lookup("supports")
    );

    if
    (
        fieldSupports.size() != 2
     || fieldSupports[0] != "RPlus"
     || fieldSupports[1] != "ZeroOne"
     || advectionSupports.size() != 2
     || advectionSupports[0] != "RPlus"
     || advectionSupports[1] != "ZeroOne"
    )
    {
        FatalErrorInFunction
            << "Both moment inversions require supports (RPlus ZeroOne). "
            << "Found field supports " << fieldSupports
            << " and advection supports " << advectionSupports
            << abort(FatalError);
    }

    for (label dimi = 0; dimi < 2; ++dimi)
    {
        const word quadratureName("basicQuadrature" + Foam::name(dimi));
        const word fieldType
        (
            fieldInversionDict.subDict(quadratureName).lookup
            (
                "univariateMomentInversion"
            )
        );
        const word advectionType
        (
            advectionInversionDict.subDict(quadratureName).lookup
            (
                "univariateMomentInversion"
            )
        );

        if (fieldType != advectionType)
        {
            FatalErrorInFunction
                << "Cell and face moment inversions must use the same "
                << "univariate closure in coordinate " << dimi << ". Found "
                << fieldType << " and " << advectionType
                << abort(FatalError);
        }
    }

    const mappedPtrList<volScalarNode>& nodes = quadrature_.nodes();

    if
    (
        nodes.empty()
     || nodes[0].sizeIndex() != 0
     || !nodes[0].lengthBased()
     || nodes[0].useVolumeFraction()
    )
    {
        FatalErrorInFunction
            << "Coordinate 0 must be a length-based number-density "
            << "coordinate; volume-fraction weights are not supported."
            << abort(FatalError);
    }

    const volScalarMomentFieldSet& moments = quadrature_.moments();
    const labelList o00({0, 0});
    const labelList o10({1, 0});
    const labelList o01({0, 1});

    if (moments(o00).dimensions() != dimless/dimVolume)
    {
        FatalErrorInFunction
            << "moment.00 must have number-density dimensions "
            << dimless/dimVolume << ", found " << moments(o00).dimensions()
            << abort(FatalError);
    }

    if
    (
        moments(o10).dimensions()/moments(o00).dimensions() != dimLength
     || moments(o01).dimensions()/moments(o00).dimensions() != dimless
    )
    {
        FatalErrorInFunction
            << "The internal-coordinate dimensions must be (length, "
            << "dimensionless) for (L,x)." << abort(FatalError);
    }

    if
    (
        rhop_.dimensions() != dimDensity
     || shapeFactor_.dimensions() != dimless
     || rhop_.value() <= 0
     || shapeFactor_.value() <= 0
    )
    {
        FatalErrorInFunction
            << "rhop " << rhop_ << " and shapeFactor " << shapeFactor_
            << " must be positive with dimensions " << dimDensity
            << " and " << dimless << abort(FatalError);
    }

    if (!(xNucleation_ >= 0 && xNucleation_ <= 1))
    {
        FatalErrorInFunction
            << "xNucleation must lie in [0, 1], but is " << xNucleation_
            << abort(FatalError);
    }

    if (!(impurityModel_->rMax() > 0))
    {
        FatalErrorInFunction
            << "The impurity incorporation model returned rMax = "
            << impurityModel_->rMax() << "; it must be positive."
            << abort(FatalError);
    }

    // The impurity transferred to the crystals is rhop kv rMax d(mu_31)/dt,
    // so the moment (3 1) must belong to the inverted set.
    if (speciesCoupled_ && (nucleation_ || growth_) && !hasM31_)
    {
        FatalErrorInFunction
            << "speciesCoupled requires the moment (3 1) to be transported, "
            << "which needs nL >= 4 size nodes. Found nL = " << nL
            << abort(FatalError);
    }

    // breakupSource requests daughter moments up to the highest size order.
    if (breakup_)
    {
        const label maxDaughterOrder = 2*nL - 1;
        const scalar probeAbscissa = 1.0e-4;

        // The daughter moment: the breakup source of a node is that less
        // the moment of the parent
        const scalar probeValue =
            breakupKernel_->nodeSource
            (
                probeAbscissa,
                probeAbscissa,
                0,
                maxDaughterOrder
            )
          + pow(probeAbscissa, maxDaughterOrder);

        if (probeValue != probeValue || Foam::mag(probeValue) > 1e100)
        {
            FatalErrorInFunction
                << "The configured daughter distribution cannot evaluate "
                << "moment order " << maxDaughterOrder << " required by "
                << "breakupSource for nL = " << nL << abort(FatalError);
        }
    }
}


void Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::subModelsPreUpdate()
{
    impurityModel_->preUpdate();

    if (aggregation_)
    {
        aggregationKernel_->preUpdate();
    }

    if (breakup_)
    {
        breakupKernel_->preUpdate();
    }
}


Foam::scalar Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::m31(const label celli) const
{
    if (hasM31_)
    {
        return quadrature_.moments()(labelList({3, 1}))[celli];
    }

    const mappedPtrList<volScalarNode>& nodes = quadrature_.nodes();
    scalar sum = 0.0;

    forAll(nodes, nodei)
    {
        const volScalarNode& node = nodes[nodei];
        const scalar L = max(node.abscissae()[0][celli], scalar(0));
        const scalar x =
            min(max(node.abscissae()[1][celli], scalar(0)), scalar(1));

        sum += node.numberDensity(celli, node.weight()[celli], L)*pow3(L)*x;
    }

    return sum;
}


Foam::tmp<Foam::fvScalarMatrix>
Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::implicitMomentSource
(
    const volScalarMoment& moment
)
{
    return diffusionModel_->momentDiff(moment);
}


void Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::updateCellMomentSource(const label celli)
{
    crystallizationSourceScale_[celli] = 1.0;

    if (!speciesCoupled_ || (!nucleation_ && !growth_))
    {
        return;
    }

    const labelList o30({3, 0});
    const labelList o31({3, 1});
    const scalar hostFactor = rhop_.value()*shapeFactor_.value();
    const scalar impurityFactor = hostFactor*impurityModel_->rMax();

    // Budget remaining in this split step. The source is evaluated at every
    // stage of the local integrator, so subtracting what the step has already
    // produced keeps the limiter cumulative.
    const scalar hostGenerated =
        hostFactor
       *max(quadrature_.moments()(o30)[celli] - m30StepStart_[celli], scalar(0));
    const scalar impurityGenerated =
        impurityFactor
       *max(quadrature_.moments()(o31)[celli] - m31StepStart_[celli], scalar(0));

    const scalar hostAvailable =
        max(soluteStepBudget_[celli] - hostGenerated, scalar(0));
    const scalar impurityAvailable =
        max(impurityStepBudget_[celli] - impurityGenerated, scalar(0));

    const scalar hostRate =
        hostFactor*max(crystallizationSource(o30, celli, quadrature_), scalar(0));
    const scalar impurityRate =
        impurityFactor
       *max(crystallizationSource(o31, celli, quadrature_), scalar(0));
    const scalar invDt =
        1.0/max(phi_.mesh().time().deltaTValue(), scalar(SMALL));

    // Both caps fall continuously to zero as the remaining budget is used up.
    scalar scale = 1.0;

    if (hostRate > 0.0)
    {
        scale = min(scale, hostAvailable*invDt/hostRate);
    }

    if (impurityRate > 0.0)
    {
        scale = min(scale, impurityAvailable*invDt/impurityRate);
    }

    crystallizationSourceScale_[celli] = max(scale, scalar(0));
}


bool Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::acceptMomentUpdate(const label celli)
{
    if (!speciesCoupled_ || (!nucleation_ && !growth_))
    {
        return true;
    }

    const scalar hostFactor = rhop_.value()*shapeFactor_.value();
    const scalar impurityFactor = hostFactor*impurityModel_->rMax();
    const scalar hostInventory = hostFactor*max(m30StepStart_[celli], scalar(0));
    const scalar impurityInventory =
        impurityFactor*max(m31StepStart_[celli], scalar(0));

    const scalar hostGenerated =
        hostFactor
       *max
        (
            quadrature_.moments()(labelList({3, 0}))[celli]
          - m30StepStart_[celli],
            scalar(0)
        );
    const scalar impurityGenerated =
        impurityFactor
       *max
        (
            quadrature_.moments()(labelList({3, 1}))[celli]
          - m31StepStart_[celli],
            scalar(0)
        );

    const scalar hostTol =
        100.0*SMALL
       *max(max(soluteStepBudget_[celli], hostInventory), scalar(VSMALL));
    const scalar impurityTol =
        100.0*SMALL
       *max(max(impurityStepBudget_[celli], impurityInventory), scalar(VSMALL));

    const bool accepted =
        hostGenerated <= soluteStepBudget_[celli] + hostTol
     && impurityGenerated <= impurityStepBudget_[celli] + impurityTol;

    if (!accepted && debug)
    {
        Pout<< "Moment source rejected in cell " << celli
            << ": host=" << hostGenerated
            << "/" << soluteStepBudget_[celli]
            << ", impurity=" << impurityGenerated
            << "/" << impurityStepBudget_[celli] << endl;
    }

    return accepted;
}


Foam::scalar Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::nucleationSource
(
    const labelList& momentOrder,
    const label celli
) const
{
    if (!nucleation_)
    {
        return 0.0;
    }

    const scalar xFactor =
        momentOrder[1] == 0
      ? scalar(1)
      : pow(xNucleation_, momentOrder[1]);

    return nucleationModel_->nucleationSource(momentOrder[0], celli)*xFactor;
}


Foam::scalar Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::aggregationSource
(
    const labelList& momentOrder,
    const label celli,
    const scalarQuadratureApproximation& quadrature,
    const label environment
) const
{
    scalar source = 0.0;
    const mappedPtrList<volScalarNode>& nodes = quadrature.nodes();
    const label p = momentOrder[0];
    const label k = momentOrder[1];

    // Host volume and impurity mass are invariants of the coalescence map.
    if (p == 3 && (k == 0 || k == 1))
    {
        return 0.0;
    }

    forAll(nodes, node1i)
    {
        const volScalarNode& node1 = nodes[node1i];
        const scalar L1 = max(node1.abscissae()[0][celli], scalar(0));
        const scalar x1 =
            min(max(node1.abscissae()[1][celli], scalar(0)), scalar(1));
        const scalar n1 =
            node1.numberDensity(celli, node1.weight()[celli], L1);
        const scalar d1 = node1.d(celli, L1);

        forAll(nodes, node2i)
        {
            const volScalarNode& node2 = nodes[node2i];
            const scalar L2 = max(node2.abscissae()[0][celli], scalar(0));
            const scalar x2 =
                min(max(node2.abscissae()[1][celli], scalar(0)), scalar(1));
            const scalar n2 =
                node2.numberDensity(celli, node2.weight()[celli], L2);
            const scalar d2 = node2.d(celli, L2);

            const scalar hostVolume = pow3(L1) + pow3(L2);
            const scalar Lnew = cbrt(hostVolume);
            const scalar xnew =
                hostVolume > VSMALL
              ? (pow3(L1)*x1 + pow3(L2)*x2)/hostVolume
              : scalar(0);

            source +=
                0.5*n1*n2
               *aggregationKernel_->Ka(d1, d2, Zero, celli, environment)
               *(
                    pow(Lnew, p)*pow(xnew, k)
                  - pow(L1, p)*pow(x1, k)
                  - pow(L2, p)*pow(x2, k)
                );
        }
    }

    return source;
}


Foam::scalar Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::breakupSource
(
    const labelList& momentOrder,
    const label celli,
    const scalarQuadratureApproximation& quadrature,
    const label environment
) const
{
    scalar source = 0.0;
    const mappedPtrList<volScalarNode>& nodes = quadrature.nodes();
    const label p = momentOrder[0];
    const label k = momentOrder[1];

    // Fragments keep the composition of the parent and its host volume.
    if (p == 3)
    {
        return 0.0;
    }

    forAll(nodes, nodei)
    {
        const volScalarNode& node = nodes[nodei];
        const scalar L = max(node.abscissae()[0][celli], scalar(0));
        const scalar x =
            min(max(node.abscissae()[1][celli], scalar(0)), scalar(1));
        const scalar n = node.numberDensity(celli, node.weight()[celli], L);

        source +=
            n*breakupKernel_->Kb(L, celli, environment)*pow(x, k)
           *breakupKernel_->nodeSource(L, node.d(celli, L), celli, p);
    }

    return source;
}


Foam::scalar Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::crystallizationSource
(
    const labelList& momentOrder,
    const label celli,
    const scalarQuadratureApproximation& quadrature
)
{
    scalar source = nucleationSource(momentOrder, celli);

    const label p = momentOrder[0];
    const label k = momentOrder[1];

    if (!growth_ || (p == 0 && k == 0))
    {
        return source;
    }

    const scalar growthFactor = impurityModel_->growthFactor(celli);

    if (growthFactor <= 0)
    {
        return source;
    }

    // The crystallization growth models evaluate Kg in the cell passed to
    // phaseSpaceConvection; this call selects the cell for the node loop.
    (void)growthModel_->phaseSpaceConvection
    (
        labelList({1, 0}),
        celli,
        quadrature
    );

    const mappedPtrList<volScalarNode>& nodes = quadrature.nodes();

    forAll(nodes, nodei)
    {
        const volScalarNode& node = nodes[nodei];
        const scalar L = max(node.abscissae()[0][celli], scalar(0));
        const scalar n = node.numberDensity(celli, node.weight()[celli], L);

        if (n <= 0 || L <= VSMALL)
        {
            continue;
        }

        const scalar G =
            growthFactor
           *max(growthModel_->Kg(node.d(celli, L)), scalar(0));

        if (G <= 0)
        {
            continue;
        }

        const scalar x =
            min(max(node.abscissae()[1][celli], scalar(0)), scalar(1));
        const scalar common = n*G*pow(L, p - 1);

        // Size growth: p L^(p-1) x^k G
        if (p > 0)
        {
            source += p*common*pow(x, k);
        }

        // Relaxation of x towards the composition of the deposit:
        // 3 k L^(p-1) x^(k-1) (thetaE - x) G
        if (k > 0)
        {
            const scalar thetaE = impurityModel_->thetaE(celli, G);

            if (thetaE > 1.0 + 1e-6)
            {
                FatalErrorInFunction
                    << "The deposit ratio exceeds rMax in cell " << celli
                    << ": r_inc/rMax = " << thetaE << " for growth rate "
                    << G << ". Increase rMax of the impurity incorporation "
                    << "model to at least "
                    << thetaE*impurityModel_->rMax() << "."
                    << exit(FatalError);
            }

            source += 3.0*k*common*pow(x, k - 1)*(min(thetaE, scalar(1)) - x);
        }
    }

    return source;
}


Foam::scalar Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::cellMomentSource
(
    const labelList& momentOrder,
    const label celli,
    const scalarQuadratureApproximation& quadrature,
    const label environment
)
{
    scalar source =
        crystallizationSourceScale_[celli]
       *crystallizationSource(momentOrder, celli, quadrature);

    if (aggregation_)
    {
        source += aggregationSource
        (
            momentOrder,
            celli,
            quadrature,
            environment
        );
    }

    if (breakup_)
    {
        source += breakupSource
        (
            momentOrder,
            celli,
            quadrature,
            environment
        );
    }

    return source;
}


bool Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::solveMomentSources() const
{
    return
        (nucleation_ || growth_ || aggregation_ || breakup_)
     && odeType::solveSources_;
}


bool Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::solveMomentOde() const
{
    return odeType::solveOde_;
}


void Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::explicitMomentSource()
{
    odeType::solve(quadrature_, 0);
}


void Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::updateStatistics()
{
    const volScalarMomentFieldSet& moments = quadrature_.moments();
    const volScalarMoment& m00 = moments(labelList({0, 0}));
    const volScalarMoment& m10 = moments(labelList({1, 0}));
    const volScalarMoment& m20 = moments(labelList({2, 0}));
    const volScalarMoment& m30 = moments(labelList({3, 0}));
    const volScalarMoment& m01 = moments(labelList({0, 1}));
    const scalar rMax = impurityModel_->rMax();

    forAll(L10_, celli)
    {
        L10_[celli] = m10[celli]/max(m00[celli], scalar(SMALL));
        L32_[celli] = m30[celli]/max(m20[celli], scalar(SMALL));
        meanX_[celli] = m01[celli]/max(m00[celli], scalar(SMALL));

        // Impurity mass fraction of the solid: both masses carry rhop kv
        const scalar host = max(m30[celli], scalar(0));
        const scalar impurity = rMax*max(m31(celli), scalar(0));

        solidImpurityFraction_[celli] =
            impurity/max(host + impurity, scalar(VSMALL));
    }

    L10_.correctBoundaryConditions();
    L32_.correctBoundaryConditions();
    meanX_.correctBoundaryConditions();
    solidImpurityFraction_.correctBoundaryConditions();
}


void Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::calcSpeciesTransfer
(
    const scalarField& m30Before,
    const scalarField& m31Before
)
{
    SYact_ = dimensionedScalar("zero", dimDensity/dimTime, 0.0);
    SIact_ = dimensionedScalar("zero", dimDensity/dimTime, 0.0);

    if
    (
        !speciesCoupled_
     || !solveMomentSources()
     || (!nucleation_ && !growth_)
    )
    {
        SYact_.correctBoundaryConditions();
        SIact_.correctBoundaryConditions();
        return;
    }

    const fvMesh& mesh = phi_.mesh();
    const scalar dt = mesh.time().deltaTValue();
    const scalar invDt = 1.0/max(dt, scalar(SMALL));
    const volScalarMoment& m30 = quadrature_.moments()(labelList({3, 0}));
    const scalar hostFactor = rhop_.value()*shapeFactor_.value();
    const scalar rMax = impurityModel_->rMax();
    const scalar impurityFactor = hostFactor*rMax;

    forAll(SYact_, celli)
    {
        const scalar deltaM30 = m30[celli] - m30Before[celli];
        const scalar deltaM31 = m31(celli) - m31Before[celli];
        const scalar hostMassDelta = hostFactor*deltaM30;
        const scalar impurityMassDelta = impurityFactor*deltaM31;

        const scalar hostMassTolerance =
            100.0*SMALL*max(soluteStepBudget_[celli], scalar(VSMALL));
        const scalar impurityMassTolerance =
            100.0*SMALL*max(impurityStepBudget_[celli], scalar(VSMALL));

        if
        (
            hostMassDelta < -hostMassTolerance
         || impurityMassDelta < -impurityMassTolerance
        )
        {
            FatalErrorInFunction
                << "Negative crystallization source increment in cell "
                << celli << ": host mass=" << hostMassDelta
                << ", impurity mass=" << impurityMassDelta
                << abort(FatalError);
        }

        // thetaE <= 1 and xNucleation <= 1 bound the impurity gained by the
        // crystals by rMax times the host gained.
        const scalar physicalScale = max
        (
            impurityFactor*max(m31Before[celli], scalar(0)),
            rMax*hostFactor*max(m30Before[celli], scalar(0))
        );
        const scalar consistencyTolerance = max
        (
            10.0*impurityFactor*sourceConsistencyATol_,
            1.0e-6*max(physicalScale, scalar(VSMALL))
        );

        if
        (
            impurityMassDelta
          > rMax*max(hostMassDelta, scalar(0)) + consistencyTolerance
        )
        {
            FatalErrorInFunction
                << "Impurity incorporation exceeds the bound rMax*host in "
                << "cell " << celli << ": host mass=" << hostMassDelta
                << ", impurity mass=" << impurityMassDelta
                << ", rMax=" << rMax
                << ", tolerance=" << consistencyTolerance
                << abort(FatalError);
        }

        SYact_[celli] = max(hostMassDelta, scalar(0))*invDt;
        SIact_[celli] = max(impurityMassDelta, scalar(0))*invDt;
    }

    SYact_.correctBoundaryConditions();
    SIact_.correctBoundaryConditions();

    // How close the split step came to the positivity limit. A value near one
    // means the step size, not the kinetics, is setting the transfer.
    scalar maxHostFraction = 0.0;
    scalar maxImpurityFraction = 0.0;

    forAll(SYact_, celli)
    {
        const scalar hostAvailable =
            max(impurityModel_->solute()[celli], scalar(0));
        const scalar impurityAvailable =
            max(impurityModel_->impurity()[celli], scalar(0));

        if (hostAvailable > SMALL)
        {
            maxHostFraction =
                max(maxHostFraction, SYact_[celli]*dt/hostAvailable);
        }

        if (impurityAvailable > SMALL)
        {
            maxImpurityFraction =
                max(maxImpurityFraction, SIact_[celli]*dt/impurityAvailable);
        }
    }

    reduce(maxHostFraction, maxOp<scalar>());
    reduce(maxImpurityFraction, maxOp<scalar>());

    Info<< "Species step consumption fraction (limit "
        << speciesConsumptionLimit_ << ") host = " << maxHostFraction
        << ", impurity = " << maxImpurityFraction << endl;
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * //

Foam::scalar Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::realizableCo() const
{
    return momentAdvection_->realizableCo();
}


Foam::scalar Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::CoNum() const
{
    return 0.0;
}


void Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::solve()
{
    const label nCells = phi_.mesh().nCells();

    // These auxiliary fields are not registered geometric fields, so keep
    // them synchronized explicitly if a dynamic mesh changes the cell count.
    crystallizationSourceScale_.setSize(nCells, 1.0);
    crystallizationSourceScale_ = 1.0;
    m30StepStart_.setSize(nCells, 0.0);
    m31StepStart_.setSize(nCells, 0.0);
    soluteStepBudget_.setSize(nCells, 0.0);
    impurityStepBudget_.setSize(nCells, 0.0);

    subModelsPreUpdate();
    momentAdvection_->update();

    // Source integration is operator-split from physical-space transport, so
    // the moments are advanced with Euler regardless of the ddt scheme.
    fv::EulerDdtScheme<scalar> momentDdt(phi_.mesh());

    forAll(quadrature_.moments(), momenti)
    {
        volScalarMoment& moment = quadrature_.moments()[momenti];

        fvScalarMatrix momentEqn
        (
            momentDdt.fvmDdt(moment)
          + momentAdvection_->divMoments()[momenti]
         == implicitMomentSource(moment)
        );

        if (diffusionModel_->type() != "none")
        {
            momentEqn.relax();
        }

        momentEqn.solve();
        moment.correctBoundaryConditions();
    }

    // Projecting the quadrature back onto the moments can change the mixed
    // moments, e.g. when a conditional mean outside [0, 1] is limited to the
    // support. The liquid impurity is not debited for this change, so the
    // mixed moments are scaled to restore the transported impurity moment
    // mu_31, which keeps the solid-liquid impurity inventory exact. Without a
    // transported mu_31, the factor applied to the host volume moment is used
    // instead, so that the host-weighted mean of x is preserved.
    const labelList o30({3, 0});

    const scalarField hostVolumeBefore
    (
        quadrature_.moments()(o30).primitiveField()
    );

    scalarField impurityBefore(nCells, 0.0);

    if (hasM31_)
    {
        impurityBefore = quadrature_.moments()(labelList({3, 1})).primitiveField();
    }

    quadrature_.updateQuadrature();

    const volScalarMoment& hostVolumeAfter = quadrature_.moments()(o30);

    forAll(hostVolumeAfter, celli)
    {
        scalar scale = 1.0;

        if (hasM31_)
        {
            const scalar before = impurityBefore[celli];
            const scalar after = m31(celli);

            if (before <= 0.0 || after <= 0.0)
            {
                continue;
            }

            scale = before/after;
        }
        else
        {
            const scalar before = hostVolumeBefore[celli];

            if (before <= 0.0)
            {
                continue;
            }

            scale = hostVolumeAfter[celli]/before;
        }

        if
        (
            !std::isfinite(scale)
         || scale < 0.5
         || scale > 2.0
         || mag(scale - 1.0) < SMALL
        )
        {
            continue;
        }

        forAll(quadrature_.moments(), momenti)
        {
            if (quadrature_.momentOrders()[momenti][1] > 0)
            {
                quadrature_.moments()[momenti][celli] *= scale;
            }
        }
    }

    const scalarField m30Before
    (
        quadrature_.moments()(o30).primitiveField()
    );
    scalarField m31Before(nCells, 0.0);

    forAll(m31Before, celli)
    {
        m31Before[celli] = m31(celli);
    }

    // Freeze the budgets for the source sub-step. The solute and impurity
    // fields are advanced by their own equations after this point.
    m30StepStart_ = m30Before;
    m31StepStart_ = m31Before;

    if (speciesCoupled_)
    {
        const volScalarField& solute = impurityModel_->solute();
        const volScalarField& impurity = impurityModel_->impurity();

        forAll(soluteStepBudget_, celli)
        {
            soluteStepBudget_[celli] =
                speciesConsumptionLimit_*max(solute[celli], scalar(0));
            impurityStepBudget_[celli] =
                speciesConsumptionLimit_*max(impurity[celli], scalar(0));
        }
    }

    if (solveMomentSources())
    {
        explicitMomentSource();
    }

    updateStatistics();
    calcSpeciesTransfer(m30Before, m31Before);
}


bool Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::readIfModified()
{
    odeType::read
    (
        populationBalanceProperties_.subDict(type() + "Coeffs")
    );
    return true;
}


void Foam::PDFTransportModels::populationBalanceModels::
crysImpurityPopulationBalanceX::correctAdsorption()
{
    impurityModel_->correct();
}


// ************************************************************************* //
