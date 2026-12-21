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

Class
    Foam::PDFTransportModels::populationBalanceModels::
    crysImpurityPopulationBalance

Description
    Bivariate crystal population balance in crystal length L and normalized
    incorporated-impurity mass z.  Crystal growth and nucleation reuse the
    existing crystallization sub-models.  Competitive adsorption reduces
    length growth and drives impurity incorporation.

\*---------------------------------------------------------------------------*/

#ifndef crysImpurityPopulationBalance_H
#define crysImpurityPopulationBalance_H

#include "PDFTransportModel.H"
#include "crystallizationPopulationBalanceModel.H"
#include "quadratureApproximations.H"
#include "univariateMomentAdvection.H"
#include "realizableOdeSolver.H"
#include "nucleationModel.H"
#include "growthModel.H"
#include "aggregationKernel.H"
#include "breakupKernel.H"
#include "diffusionModel.H"
#include "impurityAdsorptionModel.H"

namespace Foam
{
namespace PDFTransportModels
{
namespace populationBalanceModels
{

class crysImpurityPopulationBalance
:
    public PDFTransportModel,
    public crystallizationPopulationBalanceModel,
    private realizableOdeSolver<volScalarMoment, volScalarNode>
{
    typedef realizableOdeSolver<volScalarMoment, volScalarNode> odeType;

    //- Bivariate (L,z) scalar quadrature
    scalarQuadratureApproximation quadrature_;

    //- Physical-space transport of all mixed moments
    autoPtr<univariateMomentAdvection> momentAdvection_;

    Switch nucleation_;
    Switch growth_;
    Switch aggregation_;
    Switch breakup_;
    Switch speciesCoupled_;

    autoPtr<populationBalanceSubModels::nucleationModel> nucleationModel_;
    autoPtr<populationBalanceSubModels::growthModel> growthModel_;
    autoPtr<populationBalanceSubModels::aggregationKernel> aggregationKernel_;
    autoPtr<populationBalanceSubModels::breakupKernel> breakupKernel_;
    autoPtr<populationBalanceSubModels::diffusionModel> diffusionModel_;
    autoPtr<populationBalanceSubModels::impurityAdsorptionModel>
        impurityAdsorptionModel_;

    dimensionedScalar rhop_;
    dimensionedScalar shapeFactor_;
    dimensionedScalar sizeRef_;
    dimensionedScalar mRef_;
    scalar sourceConsistencyATol_;
    dimensionedScalar eta_;
    dimensionedScalar rhoi_;
    dimensionedScalar surfaceFactor_;
    dimensionedScalar zNucleation_;

    volScalarField L10_;
    volScalarField L32_;
    volScalarField meanZ_;
    volScalarField solidImpurityFraction_;
    volScalarField SYact_;
    volScalarField SIact_;

    //- Per-cell common limiter for all nucleation and growth sources
    scalarField crystallizationSourceScale_;

    //- Fraction of the available solute a single split step may consume
    scalar speciesConsumptionLimit_;

    //- Host and impurity moments at the start of the current split step
    scalarField m30StepStart_;
    scalarField m01StepStart_;

    //- Solute and impurity available to the current split step
    scalarField soluteStepBudget_;
    scalarField impurityStepBudget_;

    void validateConfiguration() const;
    void subModelsPreUpdate();
    void updateStatistics();
    void calcSpeciesTransfer
    (
        const scalarField& m30Before,
        const scalarField& m01Before
    );

    scalar crystallizationSource
    (
        const labelList& momentOrder,
        const label celli,
        const scalarQuadratureApproximation& quadrature
    );

    scalar pureGrowthSource
    (
        const labelList& momentOrder,
        const label celli,
        const scalarQuadratureApproximation& quadrature
    );

    scalar nucleationSource(const labelList& momentOrder, const label celli) const;

    scalar aggregationSource
    (
        const labelList& momentOrder,
        const label celli,
        const scalarQuadratureApproximation& quadrature,
        const label environment
    ) const;

    scalar breakupSource
    (
        const labelList& momentOrder,
        const label celli,
        const scalarQuadratureApproximation& quadrature,
        const label environment
    ) const;

    tmp<fvScalarMatrix> implicitMomentSource(const volScalarMoment& moment);
    void explicitMomentSource();
    bool solveMomentSources() const;
    bool solveMomentOde() const;

    virtual void updateCellMomentSource(const label celli);

    //- Keep primary moments exact during ODE sub-stepping
    virtual bool updateMomentsFromQuadrature() const
    {
        return false;
    }

    //- Reject a realizable local step that would overrun the species budget
    virtual bool acceptMomentUpdate(const label celli);

    virtual scalar cellMomentSource
    (
        const labelList& momentOrder,
        const label celli,
        const scalarQuadratureApproximation& quadrature,
        const label environment
    );

public:

    TypeName("crysImpurityPopulationBalance");

    crysImpurityPopulationBalance
    (
        const word& name,
        const dictionary& dict,
        const surfaceScalarField& phi
    );

    virtual ~crysImpurityPopulationBalance();

    virtual scalar realizableCo() const;
    virtual scalar CoNum() const;
    virtual void solve();
    virtual bool readIfModified();

    //- Refresh the algebraic adsorption state after C and Ci are solved
    void correctAdsorption();

    virtual void postSpeciesUpdate()
    {
        correctAdsorption();
    }

    virtual bool speciesCoupled() const
    {
        return speciesCoupled_;
    }

    virtual const volScalarField::Internal& SYact() const
    {
        return SYact_();
    }

    virtual wordList impurityFieldNames() const
    {
        return wordList(1, "Ci");
    }

    virtual const volScalarField::Internal& SIact(const label i) const
    {
        if (i == 0)
        {
            return SIact_();
        }

        return crystallizationPopulationBalanceModel::SIact(i);
    }

    const volScalarField::Internal& SIact() const
    {
        return SIact_();
    }

    const scalarQuadratureApproximation& quadrature() const
    {
        return quadrature_;
    }
};

} // End namespace populationBalanceModels
} // End namespace PDFTransportModels
} // End namespace Foam

#endif

// ************************************************************************* //
