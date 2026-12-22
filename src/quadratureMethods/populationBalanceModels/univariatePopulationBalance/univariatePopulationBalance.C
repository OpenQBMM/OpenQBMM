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

#include "univariatePopulationBalance.H"
#include "addToRunTimeSelectionTable.H"
#include "supportType.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace PDFTransportModels
{
namespace populationBalanceModels
{
    defineTypeNameAndDebug(univariatePopulationBalance, 0);
    addToRunTimeSelectionTable
    (
        populationBalanceModel,
        univariatePopulationBalance,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::univariatePopulationBalance
(
    const word& name,
    const dictionary& dict,
    const surfaceScalarField& phi
)
:
    univariatePopulationBalance
    (
        name,
        dict,
        phi,
        List<supportType>(1, supportType::RPlus)
    )
{}


Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::univariatePopulationBalance
(
    const word& name,
    const dictionary& dict,
    const surfaceScalarField& phi,
    const List<supportType>& supports
)
:
    univariatePDFTransportModel(name, dict, phi.mesh(), phi, supports),
    populationBalanceModel(name, dict, phi),
    odeType(phi.mesh(), dict),
    aggregation_(dict.lookupOrDefault("aggregation", false)),
    breakup_(dict.lookupOrDefault("breakup", false)),
    growth_(dict.lookupOrDefault("growth", false)),
    nucleation_(dict.lookupOrDefault("nucleation", false)),
    aggregationKernel_(),
    breakupKernel_(),
    growthModel_(),
    diffusionModel_
    (
        Foam::populationBalanceSubModels::diffusionModel::New
        (
            dict.subDict("diffusionModel")
        )
    ),
    nucleationModel_(),
    soluteExchange_(),
    thirdOrder_
    (
        [&]
        {
            labelList order(supports.size(), Zero);
            order[0] = 3;
            return order;
        }()
    ),
    minD_(dict.getCheckOrDefault<scalar>("minD", 0, scalarMinMax::ge(0)))
{
    // The growth and the nucleation models read the supersaturation
    if (dict.found("soluteExchange"))
    {
        const volScalarNode& node0 = quadrature_.nodes()[0];

        if
        (
            !node0.lengthBased()
         || node0.useVolumeFraction()
         || !quadrature_.moments().found(thirdOrder_)
        )
        {
            FatalIOErrorInFunction(dict)
                << "The exchange with the solute needs a size that is a "
                << "length, weights that are number densities and the third "
                << "moment of the size in the set." << nl
                << exit(FatalIOError);
        }

        soluteExchange_.reset
        (
            new Foam::populationBalanceSubModels::soluteExchange
            (
                dict.subDict("soluteExchange"),
                phi_.mesh()
            )
        );
    }

    if (aggregation_)
    {
        aggregationKernel_ =
            Foam::populationBalanceSubModels::aggregationKernel::New
            (
                dict.subDict("aggregationKernel"),
                phi_.mesh()
            );

        if (growth_)
        {
            aggregationKernel_->setGrowthRate
            (
                [this](const scalar d, const label celli)
                {
                    return growthRate(d, celli);
                }
            );
        }
    }

    if (breakup_)
    {
        breakupKernel_ =
            Foam::populationBalanceSubModels::breakupKernel::New
            (
                dict.subDict("breakupKernel"),
                phi_.mesh()
            );
    }

    if (growth_)
    {
        growthModel_ =
            Foam::populationBalanceSubModels::growthModel::New
            (
                dict.subDict("growthModel"),
                phi_.mesh()
            );
    }

    if (nucleation_)
    {
        nucleationModel_ =
            Foam::populationBalanceSubModels::nucleationModel::New
            (
                dict.subDict("nucleationModel"),
                phi_.mesh()
            );
    }

    checkMinD(dict);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::~univariatePopulationBalance()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void
Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::preUpdateKernels()
{
    // The kernels read the flow as it is at the start of the step
    if (aggregation_)
    {
        aggregationKernel_->preUpdate();
    }

    if (breakup_)
    {
        breakupKernel_->preUpdate();
    }
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::growthRate(const scalar d, const label celli) const
{
    return growth_ ? growthModel_->rate(d, celli) : 0;
}


const Foam::volScalarMoment&
Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::moment(const labelList& order) const
{
    return quadrature_.moments()(order);
}


Foam::tmp<Foam::fvScalarMatrix>
Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::implicitMomentSource
(
    const volScalarMoment& moment
)
{
    return diffusionModel_->momentDiff(moment);
}


void
Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::startMomentSources()
{
    if (soluteExchange_)
    {
        soluteExchange_->start(moment(thirdOrder_));
    }
}


void
Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::updateCellMomentSource(const label celli)
{
    if (soluteExchange_)
    {
        soluteExchange_->update(celli, moment(thirdOrder_)[celli]);
    }
}


void
Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::checkMinD(const dictionary& dict) const
{
    if (minD_ <= 0)
    {
        return;
    }

    if (!odeType::solveOde_)
    {
        FatalIOErrorInFunction(dict)
            << "The nodes below minD are removed by the integration of the "
            << "sources with solveOde on." << nl
            << exit(FatalIOError);
    }

    if (!growth_ || growthModel_->minAbscissa() > 0)
    {
        FatalIOErrorInFunction(dict)
            << "The entry minD needs growth, with minAbscissa 0: particles "
            << "below minAbscissa do not shrink." << nl
            << exit(FatalIOError);
    }

    const volScalarNode& node0 = quadrature_.nodes()[0];

    if
    (
        node0.sizeIndex() != 0
     || !node0.lengthBased()
     || node0.useVolumeFraction()
    )
    {
        FatalIOErrorInFunction(dict)
            << "The entry minD needs a size that is a length as the first "
            << "coordinate, and weights that are number densities." << nl
            << exit(FatalIOError);
    }

    // The moments of the size alone, and the nodes along the size
    label nSizeMoments = 0;
    label nSizeNodes = 0;

    for (const labelList& order : quadrature_.momentOrders())
    {
        if (sum(order) == order[0])
        {
            nSizeMoments++;
        }
    }

    for (const labelList& index : quadrature_.nodeIndexes())
    {
        nSizeNodes = max(nSizeNodes, index[0] + 1);
    }

    if (2*nSizeNodes > nSizeMoments)
    {
        FatalIOErrorInFunction(dict)
            << "The entry minD needs the nodes the moments determine: "
            << nSizeMoments << " moments of the size give "
            << nSizeMoments/2 << " nodes, and the quadrature has "
            << nSizeNodes << '.' << nl
            << exit(FatalIOError);
    }
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::maxLocalDt(const label celli) const
{
    scalar maxDt = GREAT;

    if (minD_ <= 0)
    {
        return maxDt;
    }

    forAll(quadrature_.nodes(), nodei)
    {
        const volScalarNode& node = quadrature_.nodes()[nodei];

        if (node.weight()[celli] <= 0)
        {
            continue;
        }

        const scalar d =
            node.d(celli, max(node.abscissae()[0][celli], scalar(0)));

        const scalar G = growthRate(d, celli);

        // A node below minD is removed before the step or at its end
        if (d >= minD_ && G < 0)
        {
            maxDt = min(maxDt, -0.25*d/G);
        }
    }

    return maxDt;
}


bool
Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::removeNodes(const label celli)
{
    if (minD_ <= 0)
    {
        return false;
    }

    bool removed = false;
    bool updated = false;

    forAll(quadrature_.nodes(), nodei)
    {
        volScalarNode& node = quadrature_.nodes()[nodei];

        if (node.weight()[celli] <= 0)
        {
            continue;
        }

        const scalar d =
            node.d(celli, max(node.abscissae()[0][celli], scalar(0)));

        if (d >= minD_)
        {
            continue;
        }

        // The rate at the present state of the cell
        if (!updated)
        {
            updateCellMomentSource(celli);
            updated = true;
        }

        if (growthRate(d, celli) < 0)
        {
            node.weight()[celli] = 0;
            removed = true;
        }
    }

    return removed;
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::cellMomentSource
(
    const labelList& momentOrder,
    const label celli,
    const scalarQuadratureApproximation& quadrature,
    const label environment
)
{
    scalar source(0);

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
        // (quadratureNode)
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
Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::realizableCo() const
{
    return univariatePDFTransportModel::realizableCo();
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::CoNum() const
{
    return 0.0;
}


bool
Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::solveMomentSources() const
{
    if (aggregation_ || breakup_ || growth_ || nucleation_)
    {
        return odeType::solveSources_;
    }

    return false;
}


bool
Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::solveMomentOde() const
{
    return odeType::solveOde_;
}


void
Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::explicitMomentSource()
{
    odeType::solve(quadrature_, 0);
}


void
Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::solve()
{
    preUpdateKernels();

    univariatePDFTransportModel::solve();

    if (soluteExchange_)
    {
        soluteExchange_->finish(moment(thirdOrder_));
    }
}


bool
Foam::PDFTransportModels::populationBalanceModels::univariatePopulationBalance
::readIfModified()
{
    odeType::read
    (
        populationBalanceProperties_.subDict(type() + "Coeffs")
    );

    return true;
}


// ************************************************************************* //
