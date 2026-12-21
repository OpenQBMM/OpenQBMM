/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Junjie Li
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

\*---------------------------------------------------------------------------*/

#include "crystalImpurityPopulationBalance.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace PDFTransportModels
{
namespace populationBalanceModels
{
    defineTypeNameAndDebug(crystalImpurityPopulationBalance, 0);

    addToRunTimeSelectionTable
    (
        populationBalanceModel,
        crystalImpurityPopulationBalance,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

inline Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalImpurityPopulationBalance::product
(
    const labelList& momentOrder,
    const scalarList& r
) const
{
    scalar value = 1;

    forAll(r, j)
    {
        for (label k = 0; k < momentOrder[j + 1]; k++)
        {
            value *= r[j];
        }
    }

    return value;
}


void
Foam::PDFTransportModels::populationBalanceModels::
crystalImpurityPopulationBalance::readNode
(
    const volScalarNode& node,
    const label celli,
    scalar& L,
    scalar& n,
    scalarList& r
) const
{
    L = max(node.abscissae()[0][celli], scalar(0));
    n = node.numberDensity(celli, node.weight()[celli], L);

    forAll(r, j)
    {
        r[j] = node.abscissae()[j + 1][celli];
    }
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalImpurityPopulationBalance::growthRate
(
    const scalar L,
    const label celli
) const
{
    const scalar G = univariatePopulationBalance::growthRate(L, celli);

    // The impurities slow growth down, not dissolution
    return G > 0 ? growthFactor_*G : G;
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalImpurityPopulationBalance::growthSource
(
    const labelList& momentOrder,
    const label celli,
    const scalarQuadratureApproximation& quadrature
) const
{
    const label p = momentOrder[0];

    if (sum(momentOrder) == 0)
    {
        return 0;
    }

    scalar source = 0;
    scalar L = 0;
    scalar n = 0;
    scalarList r(impurities_.size());

    forAll(quadrature.nodes(), nodei)
    {
        readNode(quadrature.nodes()[nodei], celli, L, n, r);

        if (n <= 0)
        {
            continue;
        }

        const scalar G = growthRate(L, celli);

        if (G == 0)
        {
            continue;
        }

        scalar rate = 0;

        if (p > 0)
        {
            rate += p*pow(L, p - 1)*product(momentOrder, r);
        }

        // The layer that grows changes the ratio of the crystals, which
        // those that dissolve keep
        if (G > 0 && L > 0)
        {
            forAll(impurities_, j)
            {
                const label k = momentOrder[j + 1];

                if (k > 0)
                {
                    labelList order(momentOrder);
                    order[j + 1]--;

                    const scalar deposit =
                        impurities_[j].incorporation().depositRatio(celli, G);

                    rate +=
                        3*k*pow(L, p - 1)*(deposit - r[j])*product(order, r);
                }
            }
        }

        source += n*G*rate;
    }

    return source;
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalImpurityPopulationBalance::nucleationSource
(
    const labelList& momentOrder,
    const label celli,
    const label environment
) const
{
    scalarList r0(impurities_.size());

    forAll(impurities_, j)
    {
        r0[j] = impurities_[j].nucleusRatio();
    }

    return
        product(momentOrder, r0)
       *nucleationModel_->nucleationSource(momentOrder[0], celli, environment);
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalImpurityPopulationBalance::aggregationSource
(
    const labelList& momentOrder,
    const label celli,
    const scalarQuadratureApproximation& quadrature,
    const label environment
) const
{
    const label nNodes = quadrature.nodes().size();
    const label p = momentOrder[0];

    scalarList L(nNodes);
    scalarList n(nNodes);
    List<scalarList> r(nNodes, scalarList(impurities_.size()));
    scalarList own(nNodes);

    forAll(L, nodei)
    {
        readNode
        (
            quadrature.nodes()[nodei],
            celli,
            L[nodei],
            n[nodei],
            r[nodei]
        );

        own[nodei] = pow(L[nodei], p)*product(momentOrder, r[nodei]);
    }

    scalar source = 0;
    scalarList rNew(impurities_.size());

    // A node of no crystals, or of no size, takes part in no pair
    forAll(L, nodei)
    {
        if (n[nodei] <= 0 || L[nodei] <= 0)
        {
            continue;
        }

        forAll(L, nodej)
        {
            if (n[nodej] <= 0 || L[nodej] <= 0)
            {
                continue;
            }

            const scalar v1 = pow3(L[nodei]);
            const scalar v2 = pow3(L[nodej]);

            forAll(rNew, j)
            {
                rNew[j] = (v1*r[nodei][j] + v2*r[nodej][j])/(v1 + v2);
            }

            const scalar born =
                pow(v1 + v2, p/3.0)*product(momentOrder, rNew);

            source +=
                0.5*n[nodei]*n[nodej]
               *aggregationKernel_->Ka
                (
                    L[nodei],
                    L[nodej],
                    Zero,
                    celli,
                    environment
                )
               *(born - own[nodei] - own[nodej]);
        }
    }

    return source;
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalImpurityPopulationBalance::breakupSource
(
    const labelList& momentOrder,
    const label celli,
    const scalarQuadratureApproximation& quadrature
) const
{
    scalar source = 0;
    scalar L = 0;
    scalar n = 0;
    scalarList r(impurities_.size());

    forAll(quadrature.nodes(), nodei)
    {
        readNode(quadrature.nodes()[nodei], celli, L, n, r);

        if (n <= 0 || L <= 0)
        {
            continue;
        }

        source +=
            n*breakupKernel_->nodeKb(L, L, 0, celli)
           *product(momentOrder, r)
           *breakupKernel_->nodeSource(L, L, celli, momentOrder[0]);
    }

    return source;
}


void
Foam::PDFTransportModels::populationBalanceModels::
crystalImpurityPopulationBalance::startMomentSources()
{
    univariatePopulationBalance::startMomentSources();

    forAll(impurities_, j)
    {
        impurities_[j].start(moment(massOrders_[j]));
    }
}


void
Foam::PDFTransportModels::populationBalanceModels::
crystalImpurityPopulationBalance::updateCellMomentSource
(
    const label celli
)
{
    univariatePopulationBalance::updateCellMomentSource(celli);

    scalar reduction = 0;

    forAll(impurities_, j)
    {
        impurities_[j].update(celli, moment(massOrders_[j])[celli]);

        reduction += 1 - impurities_[j].incorporation().growthFactor(celli);
    }

    growthFactor_ = max(1 - reduction, scalar(0));
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalImpurityPopulationBalance::cellMomentSource
(
    const labelList& momentOrder,
    const label celli,
    const scalarQuadratureApproximation& quadrature,
    const label environment
)
{
    scalar source = 0;

    if (aggregation_)
    {
        source +=
            aggregationSource(momentOrder, celli, quadrature, environment);
    }

    if (breakup_)
    {
        source += breakupSource(momentOrder, celli, quadrature);
    }

    if (growth_)
    {
        source += growthSource(momentOrder, celli, quadrature);
    }

    if (nucleation_)
    {
        source += nucleationSource(momentOrder, celli, environment);
    }

    return source;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::PDFTransportModels::populationBalanceModels::
crystalImpurityPopulationBalance::crystalImpurityPopulationBalance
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
        [&]
        {
            List<supportType> supports
            (
                1 + dict.subDict("impurities").size(),
                supportType::R
            );
            supports[0] = supportType::RPlus;
            return supports;
        }()
    ),
    impurities_(dict.subDict("impurities").size()),
    massOrders_(impurities_.size(), labelList(1 + impurities_.size(), Zero)),
    growthFactor_(1)
{
    if (!soluteExchange_ || impurities_.empty())
    {
        FatalIOErrorInFunction(dict)
            << "Crystals with impurities need the dictionary soluteExchange "
            << "and at least one impurity in the dictionary impurities." << nl
            << exit(FatalIOError);
    }

    label j = 0;

    for (const entry& e : dict.subDict("impurities"))
    {
        massOrders_[j][0] = 3;
        massOrders_[j][j + 1] = 1;

        if (!quadrature_.moments().found(massOrders_[j]))
        {
            FatalIOErrorInFunction(dict)
                << "The moments of the quadrature " << name << " do not hold "
                << "that of orders " << massOrders_[j] << ", the mass of the "
                << "impurity " << e.keyword() << "." << nl
                << exit(FatalIOError);
        }

        if (!quadrature_.moments().abscissaDimensions(j + 1).dimensionless())
        {
            FatalIOErrorInFunction(dict)
                << "The coordinate of the impurity " << e.keyword()
                << " is a ratio of masses, and has no dimensions." << nl
                << exit(FatalIOError);
        }

        impurities_.set
        (
            j,
            new populationBalanceSubModels::crystalImpurity
            (
                e.keyword(),
                e.dict(),
                phi.mesh(),
                soluteExchange_()
            )
        );

        impurities_[j].updateRatio(moment(massOrders_[j]), moment(thirdOrder_));

        j++;
    }
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void
Foam::PDFTransportModels::populationBalanceModels::
crystalImpurityPopulationBalance::solve()
{
    univariatePopulationBalance::solve();

    forAll(impurities_, j)
    {
        impurities_[j].finish(moment(massOrders_[j]), moment(thirdOrder_));
    }
}


// ************************************************************************* //
