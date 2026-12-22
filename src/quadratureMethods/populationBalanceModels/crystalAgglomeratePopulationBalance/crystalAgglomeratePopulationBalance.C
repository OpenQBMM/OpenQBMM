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

#include "crystalAgglomeratePopulationBalance.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace PDFTransportModels
{
namespace populationBalanceModels
{
    defineTypeNameAndDebug(crystalAgglomeratePopulationBalance, 0);

    addToRunTimeSelectionTable
    (
        populationBalanceModel,
        crystalAgglomeratePopulationBalance,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::dictionary
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::populationDict
(
    const dictionary& dict,
    const word& name,
    const word& pair
)
{
    dictionary population(dict.subDict(name));

    // What a population cannot do, or takes from the dictionary of the two
    for (const word& entryName : wordList({"aggregation", "breakup"}))
    {
        if (population.found(entryName) && population.get<Switch>(entryName))
        {
            FatalIOErrorInFunction(population)
                << "The entry " << entryName << " of the population " << name
                << " is on: breakup is not described, and the aggregation is "
                << "that of the dictionary aggregation beside those of the "
                << "populations." << nl
                << exit(FatalIOError);
        }
    }

    for
    (
        const word& entryName
      : wordList
        ({
            "aggregationKernel",
            "breakupKernel",
            "soluteExchange",
            "odeCoeffs"
        })
    )
    {
        if (population.found(entryName))
        {
            FatalIOErrorInFunction(population)
                << "The entry " << entryName << " is not one of the "
                << "population " << name << ": breakup is not described, and "
                << "the kernels, the exchange with the solute and the "
                << "integration are given beside the dictionaries of the "
                << "populations." << nl
                << exit(FatalIOError);
        }
    }

    if
    (
        name == "agglomerate"
     && population.getOrDefault<Switch>("nucleation", false)
    )
    {
        FatalIOErrorInFunction(population)
            << "The agglomerates do not nucleate: they are made by the "
            << "aggregation of single crystals." << nl
            << exit(FatalIOError);
    }

    population.add("odeCoeffs", dict.subDict("odeCoeffs"));

    if (!population.found("diffusionModel"))
    {
        dictionary diffusion;
        diffusion.add("diffusionModel", "none");
        population.add("diffusionModel", diffusion);
    }

    // The aggregation of two particles of the population that make another
    // of it
    if (!pair.empty())
    {
        const dictionary& aggregation = dict.subOrEmptyDict("aggregation");

        if (aggregation.found(pair))
        {
            population.set("aggregation", true);
            population.add("aggregationKernel", aggregation.subDict(pair));
        }
    }

    return population;
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::shapeFactor
(
    const dictionary& dict,
    const word& name
)
{
    const dictionary& population = dict.subDict(name);

    const scalar factor =
        population.getOrDefault<scalar>
        (
            "shapeFactor",
            constant::mathematical::pi/6
        );

    if (factor <= 0)
    {
        FatalIOErrorInFunction(population)
            << "The shape factor of the population " << name << " is "
            << factor << ", and has to be positive." << nl
            << exit(FatalIOError);
    }

    return factor;
}


Foam::dictionary
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::soluteDict
(
    const dictionary& dict
)
{
    dictionary solute(dict.subOrEmptyDict("soluteExchange"));

    if (solute.found("shapeFactor"))
    {
        FatalIOErrorInFunction(solute)
            << "The shape factors are those of the dictionaries singleCrystal "
            << "and agglomerate." << nl
            << exit(FatalIOError);
    }

    solute.add("shapeFactor", shapeFactor(dict, "singleCrystal"));

    return solute;
}


Foam::autoPtr<Foam::populationBalanceSubModels::aggregationKernel>
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::kernel
(
    const word& pair
) const
{
    const dictionary& aggregation =
        populationBalanceProperties_.subDict(type() + "Coeffs")
       .subOrEmptyDict("aggregation");

    if (!aggregation.found(pair))
    {
        return nullptr;
    }

    return populationBalanceSubModels::aggregationKernel::New
    (
        aggregation.subDict(pair),
        phi_.mesh()
    );
}


void
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::checkQuadrature
(
    crystalPopulation& population
) const
{
    scalarQuadratureApproximation& quadrature = population.quadrature();
    const volScalarNode& node0 = quadrature.nodes()[0];

    bool usable =
        quadrature.momentOrders()[0].size() == 1
     && node0.lengthBased()
     && !node0.useVolumeFraction();

    for (label k = 0; k < 4; k++)
    {
        usable = usable && quadrature.moments().found(labelList(1, k));
    }

    if (!usable)
    {
        FatalErrorInFunction
            << "The population " << population.name() << " needs a size that "
            << "is a length, weights that are number densities and the first "
            << "four moments of the size in the set." << nl
            << exit(FatalError);
    }
}


inline void
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::updateTotalMoments
(
    const label celli
)
{
    forAll(totalMoments_, k)
    {
        const labelList order(1, k);

        totalMoments_[k][celli] =
            single_.moment(order)[celli]
          + (k == 3 ? volumeRatio_ : scalar(1))
           *agglomerate_.moment(order)[celli];
    }
}


void
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::updateTotalMoments()
{
    forAll(totalMoments_[0], celli)
    {
        updateTotalMoments(celli);
    }

    forAll(totalMoments_, k)
    {
        totalMoments_[k].correctBoundaryConditions();
    }
}


void
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::updatePairs
(
    const label celli
)
{
    pairs_.clear();

    if (!singleSingleKernel_ && !singleAgglomerateKernel_)
    {
        return;
    }

    // The nodes that hold particles
    const auto particles = [celli]
    (
        const scalarQuadratureApproximation& quadrature,
        DynamicList<scalar>& n,
        DynamicList<scalar>& L
    )
    {
        forAll(quadrature.nodes(), nodei)
        {
            const volScalarNode& node = quadrature.nodes()[nodei];

            if
            (
                node.weight()[celli] > 0
             && node.abscissae()[0][celli] > 0
            )
            {
                n.append(node.weight()[celli]);
                L.append(node.abscissae()[0][celli]);
            }
        }
    };

    DynamicList<scalar> nSingle;
    DynamicList<scalar> LSingle;

    particles(single_.quadrature(), nSingle, LSingle);

    if (singleSingleKernel_)
    {
        const auto& K = singleSingleKernel_();

        // Every pair once: the two orders of a pair of different nodes, or
        // half the pairs of a node with itself
        forAll(nSingle, i)
        {
            for (label j = i; j < nSingle.size(); j++)
            {
                const scalar beta =
                    0.5
                   *(
                        K.Ka(LSingle[i], LSingle[j], Zero, celli)
                      + K.Ka(LSingle[j], LSingle[i], Zero, celli)
                    );

                pairs_.append
                (
                    nodePair
                    {
                        (i == j ? 0.5 : 1.0)*nSingle[i]*nSingle[j]*beta,
                        LSingle[i],
                        LSingle[j],
                        0,
                        (pow3(LSingle[i]) + pow3(LSingle[j]))/volumeRatio_
                    }
                );
            }
        }
    }

    if (singleAgglomerateKernel_)
    {
        DynamicList<scalar> nAgglomerate;
        DynamicList<scalar> LAgglomerate;

        particles(agglomerate_.quadrature(), nAgglomerate, LAgglomerate);

        const auto& K = singleAgglomerateKernel_();

        forAll(nSingle, i)
        {
            forAll(nAgglomerate, j)
            {
                pairs_.append
                (
                    nodePair
                    {
                        nSingle[i]*nAgglomerate[j]
                       *K.Ka(LSingle[i], LAgglomerate[j], Zero, celli),
                        LSingle[i],
                        0,
                        LAgglomerate[j],
                        pow3(LSingle[i])/volumeRatio_
                      + pow3(LAgglomerate[j])
                    }
                );
            }
        }
    }
}


void
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::updateSolute
(
    const label celli
)
{
    updateTotalMoments(celli);

    if (soluteExchange_)
    {
        soluteExchange_->update(celli, totalMoments_[3][celli]);
    }
}


void
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::invert
(
    crystalPopulation& population
)
{
    scalarQuadratureApproximation& quadrature = population.quadrature();
    volScalarMomentFieldSet& moments = quadrature.moments();
    const volScalarField& m0 = population.moment(labelList(1, Zero));

    // The cells that hold fewer particles than the inversion takes into
    // account, and their moments
    DynamicList<label> cells;

    forAll(m0, celli)
    {
        if (m0[celli] > 0 && m0[celli] < quadrature.smallM0())
        {
            cells.append(celli);
        }
    }

    List<scalarField> kept(moments.size());

    forAll(moments, mi)
    {
        kept[mi] = scalarField(moments[mi].primitiveField(), cells);
    }

    quadrature.updateQuadrature();

    forAll(moments, mi)
    {
        forAll(cells, i)
        {
            moments[mi][cells[i]] = kept[mi][i];
        }

        moments[mi].correctBoundaryConditions();
    }
}


// * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * * * //

void
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::updateCellMomentSource
(
    const label celli
)
{
    updateSolute(celli);
    updatePairs(celli);
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::cellMomentSource
(
    const labelList& momentOrder,
    const label celli,
    const scalarQuadratureApproximation& quadrature,
    const label environment
)
{
    const label k = momentOrder[0];
    const bool single = &quadrature == &single_.quadrature();

    scalar source =
        (single ? single_ : agglomerate_).cellMomentSource
        (
            momentOrder,
            celli,
            quadrature,
            environment
        );

    for (const nodePair& pair : pairs_)
    {
        const bool two = pair.agglomerate == 0;

        if (single)
        {
            source -=
                pair.rate
               *(
                    pow(pair.single1, k)
                  + (two ? pow(pair.single2, k) : scalar(0))
                );
        }
        else
        {
            source +=
                pair.rate
               *(
                    pow(pair.volume, k/3.0)
                  - (two ? scalar(0) : pow(pair.agglomerate, k))
                );
        }
    }

    return source;
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::maxLocalDt
(
    const label celli
) const
{
    return min(single_.maxLocalDt(celli), agglomerate_.maxLocalDt(celli));
}


bool
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::removeNodes
(
    const label celli
)
{
    if (!single_.removesNodes() && !agglomerate_.removesNodes())
    {
        return false;
    }

    // The rates of growth at the present state of the cell
    updateSolute(celli);

    const bool removedSingle = single_.removeNodes(celli);
    const bool removedAgglomerate = agglomerate_.removeNodes(celli);

    return removedSingle || removedAgglomerate;
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::crystalPopulation::crystalPopulation
(
    const word& name,
    const dictionary& dict,
    const surfaceScalarField& phi
)
:
    univariatePopulationBalance(name, dict, phi)
{
    // The local step is that of the two populations
    doNotWriteLocalDt();
}


Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::crystalAgglomeratePopulationBalance
(
    const word& name,
    const dictionary& dict,
    const surfaceScalarField& phi
)
:
    populationBalanceModel(name, dict, phi),
    odeType(phi.mesh(), dict),
    singleDict_(populationDict(dict, "singleCrystal", word::null)),
    agglomerateDict_
    (
        populationDict(dict, "agglomerate", "agglomerateAgglomerate")
    ),
    soluteDict_(soluteDict(dict)),
    volumeRatio_
    (
        shapeFactor(dict, "agglomerate")/shapeFactor(dict, "singleCrystal")
    ),
    soluteExchange_
    (
        dict.found("soluteExchange")
      ? new Foam::populationBalanceSubModels::soluteExchange
        (
            soluteDict_,
            phi.mesh()
        )
      : nullptr
    ),
    totalMoments_
    (
        [&]
        {
            // The laws of the populations look these up
            PtrList<volScalarField> moments(4);

            forAll(moments, k)
            {
                moments.set
                (
                    k,
                    new volScalarField
                    (
                        IOobject
                        (
                            IOobject::groupName
                            (
                                "moment." + Foam::name(k),
                                name
                            ),
                            phi.mesh().time().timeName(),
                            phi.mesh(),
                            IOobject::NO_READ,
                            IOobject::AUTO_WRITE
                        ),
                        phi.mesh(),
                        dimensionedScalar(pow(dimLength, k - 3), Zero),
                        zeroGradientFvPatchScalarField::typeName
                    )
                );
            }

            return moments;
        }()
    ),
    single_("singleCrystal", singleDict_, phi),
    agglomerate_("agglomerate", agglomerateDict_, phi),
    singleSingleKernel_(kernel("singleSingle")),
    singleAgglomerateKernel_(kernel("singleAgglomerate")),
    pairs_()
{
    for (const entry& e : dict.subOrEmptyDict("aggregation"))
    {
        if
        (
            !wordList
            ({
                "singleSingle",
                "singleAgglomerate",
                "agglomerateAgglomerate"
            }).found(e.keyword())
        )
        {
            FatalIOErrorInFunction(dict.subDict("aggregation"))
                << "Unknown pair " << e.keyword() << nl
                << "    Valid ones are singleSingle, singleAgglomerate and "
                << "agglomerateAgglomerate." << nl
                << exit(FatalIOError);
        }
    }

    checkQuadrature(single_);
    checkQuadrature(agglomerate_);

    if (singleSingleKernel_ && single_.growth())
    {
        singleSingleKernel_->setGrowthRate
        (
            [this](const scalar d, const label celli)
            {
                return single_.growthRate(d, celli);
            }
        );
    }

    if
    (
        singleAgglomerateKernel_
     && (single_.growth() || agglomerate_.growth())
    )
    {
        singleAgglomerateKernel_->setGrowthRate
        (
            [this](const scalar d, const label celli)
            {
                return
                    0.5
                   *(
                        single_.growthRate(d, celli)
                      + agglomerate_.growthRate(d, celli)
                    );
            }
        );
    }

    updateTotalMoments();
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::realizableCo() const
{
    return min(single_.realizableCo(), agglomerate_.realizableCo());
}


Foam::scalar
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::CoNum() const
{
    return 0;
}


void
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::solve()
{
    // The kernels read the flow as it is at the start of the step
    single_.preUpdateKernels();
    agglomerate_.preUpdateKernels();

    if (singleSingleKernel_)
    {
        singleSingleKernel_->preUpdate();
    }

    if (singleAgglomerateKernel_)
    {
        singleAgglomerateKernel_->preUpdate();
    }

    single_.transport();
    agglomerate_.transport();

    // The solute starts from the moments as transported, before they are
    // inverted
    updateTotalMoments();

    if (soluteExchange_)
    {
        soluteExchange_->start(totalMoments_[3]);
    }

    invert(single_);
    invert(agglomerate_);

    UPtrList<scalarQuadratureApproximation> quadratures(2);
    quadratures.set(0, &single_.quadrature());
    quadratures.set(1, &agglomerate_.quadrature());

    odeType::solve(quadratures, 0);

    updateTotalMoments();

    if (soluteExchange_)
    {
        soluteExchange_->finish(totalMoments_[3]);
    }
}


bool
Foam::PDFTransportModels::populationBalanceModels::
crystalAgglomeratePopulationBalance::readIfModified()
{
    odeType::read
    (
        populationBalanceProperties_.subDict(type() + "Coeffs")
    );

    return true;
}


// ************************************************************************* //
