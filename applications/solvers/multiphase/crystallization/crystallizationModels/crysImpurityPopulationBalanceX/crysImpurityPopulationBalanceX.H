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
    crysImpurityPopulationBalanceX

Description
    Bivariate crystal population balance in crystal length L and normalized
    impurity content x = r/rMax, where r is the impurity-to-host mass ratio
    of a crystal and rMax an upper bound of the deposit ratio.

    The impurity incorporation model supplies the growth factor f_inh and
    the deposit ratio r_inc of newly deposited material:

        dL/dt = G_L = f_inh G_0,
        dx/dt = (3 G_L/L) (thetaE - x),   thetaE = r_inc/rMax.

    The source of the moment mu_{p,k} = int L^p x^k n dx dL is evaluated at
    the quadrature nodes,

        S_{p,k} = sum_nodes n [p L^(p-1) x^k + 3 k L^(p-1) x^(k-1) (thetaE - x)]
                  G_L + J L_nuc^p x_nuc^k.

    The moments are inverted with the conditional quadrature method of
    moments on the supports (RPlus ZeroOne); a GQMOM inversion in x gives the
    conditional beta-GQMOM of the CGQMOM formulation.

    Aggregation maps (L1,x1)+(L2,x2) to (cbrt(L1^3+L2^3),
    (L1^3 x1 + L2^3 x2)/(L1^3+L2^3)); breakup keeps x of the parent.

    With speciesCoupled, the host and impurity transferred to the crystals
    are rhop kv d(mu_{3,0})/dt and rhop kv rMax d(mu_{3,1})/dt. The moment
    (3 1) must then be transported, which requires at least four size nodes.

    This class is separate from crysImpurityPopulationBalance, which
    transports (L, z) with z = m_i/m_ref.

SourceFiles
    crysImpurityPopulationBalanceX.C

\*---------------------------------------------------------------------------*/

#ifndef crysImpurityPopulationBalanceX_H
#define crysImpurityPopulationBalanceX_H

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
#include "impurityIncorporationModel.H"

namespace Foam
{
namespace PDFTransportModels
{
namespace populationBalanceModels
{

class crysImpurityPopulationBalanceX
:
    public PDFTransportModel,
    public crystallizationPopulationBalanceModel,
    private realizableOdeSolver<volScalarMoment, volScalarNode>
{
    typedef realizableOdeSolver<volScalarMoment, volScalarNode> odeType;

    //- Bivariate (L,x) scalar quadrature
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

    dimensionedScalar rhop_;
    dimensionedScalar shapeFactor_;

    autoPtr<populationBalanceSubModels::impurityIncorporationModel>
        impurityModel_;

    //- Normalized impurity content of nuclei
    scalar xNucleation_;

    scalar sourceConsistencyATol_;

    //- True if the moment (3 1) is transported
    bool hasM31_;

    volScalarField L10_;
    volScalarField L32_;
    volScalarField meanX_;
    volScalarField solidImpurityFraction_;
    volScalarField SYact_;
    volScalarField SIact_;

    //- Per-cell common limiter for all nucleation and growth sources
    scalarField crystallizationSourceScale_;

    //- Fraction of the available solute a single split step may consume
    scalar speciesConsumptionLimit_;

    //- Host and impurity moments at the start of the current split step
    scalarField m30StepStart_;
    scalarField m31StepStart_;

    //- Solute and impurity available to the current split step
    scalarField soluteStepBudget_;
    scalarField impurityStepBudget_;

    void validateConfiguration() const;
    void subModelsPreUpdate();
    void updateStatistics();

    //- Host-volume-weighted first x moment, transported or from the nodes
    scalar m31(const label celli) const;

    void calcSpeciesTransfer
    (
        const scalarField& m30Before,
        const scalarField& m31Before
    );

    scalar crystallizationSource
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

    TypeName("crysImpurityPopulationBalanceX");

    crysImpurityPopulationBalanceX
    (
        const word& name,
        const dictionary& dict,
        const surfaceScalarField& phi
    );

    virtual ~crysImpurityPopulationBalanceX();

    virtual scalar realizableCo() const;
    virtual scalar CoNum() const;
    virtual void solve();
    virtual bool readIfModified();

    //- Refresh the incorporation model after C and Ci are solved
    void correctAdsorption();

    virtual void postSpeciesUpdate()
    {
        correctAdsorption();
    }

    virtual bool speciesCoupled() const
    {
        return speciesCoupled_;
    }

    //- Upper bound of the deposit ratio that normalizes x
    scalar rMax() const
    {
        return impurityModel_->rMax();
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
