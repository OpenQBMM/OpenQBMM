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
    crysDualImpurityPopulationBalance

Description
    Reduced three-coordinate crystal population balance in one
    volume-equivalent size L and two normalized incorporated-impurity masses
    z1 and z2. Each impurity adsorbs on its own Langmuir isotherm; the two
    Kubota--Mullin inhibition terms add and reduce one size-growth rate,
    GL = G0*clip(1 - alpha1*theta1 - alpha2*theta2, 0, 1), with
    alphar = inhibitionScaler*betar/(T*sigma). Crystal shape is not resolved.

\*---------------------------------------------------------------------------*/

#ifndef crysDualImpurityPopulationBalance_H
#define crysDualImpurityPopulationBalance_H

#include "PDFTransportModel.H"
#include "crystallizationPopulationBalanceModel.H"
#include "quadratureApproximations.H"
#include "univariateMomentAdvection.H"
#include "realizableOdeSolver.H"
#include "nucleationModel.H"
#include "diffusionModel.H"

namespace Foam
{
namespace PDFTransportModels
{
namespace populationBalanceModels
{

class crysDualImpurityPopulationBalance
:
    public PDFTransportModel,
    public crystallizationPopulationBalanceModel,
    private realizableOdeSolver<volScalarMoment, volScalarNode>
{
    typedef realizableOdeSolver<volScalarMoment, volScalarNode> odeType;

    scalarQuadratureApproximation quadrature_;
    autoPtr<univariateMomentAdvection> momentAdvection_;

    Switch nucleation_;
    Switch growth_;
    Switch speciesCoupled_;
    scalar speciesConsumptionLimit_;

    autoPtr<populationBalanceSubModels::nucleationModel> nucleationModel_;
    autoPtr<populationBalanceSubModels::diffusionModel> diffusionModel_;

    const volScalarField& T_;
    const volScalarField& C_;
    const volScalarField& Ci1_;
    const volScalarField& Ci2_;
    const volScalarField& sigma_;

    dimensionedScalar rhop_;
    dimensionedScalar shapeFactor_;
    dimensionedScalar sizeRef_;
    dimensionedScalar mRef_;
    dimensionedScalar rhoSolvent_;

    dimensionedScalar CgGrowth_;
    scalar gGrowth_;
    scalar growthScale_;

    scalar kads01_;
    scalar kdes01_;
    scalar kads02_;
    scalar kdes02_;
    dimensionedScalar deltaGads1_;
    dimensionedScalar deltaGdes1_;
    dimensionedScalar deltaGads2_;
    dimensionedScalar deltaGdes2_;
    dimensionedScalar gasConstant_;
    dimensionedScalar beta1_;
    dimensionedScalar beta2_;
    scalar inhibitionScale1_;
    scalar inhibitionScale2_;

    dimensionedScalar molarMassKDP_;
    dimensionedScalar molarMassCGM1_;
    dimensionedScalar molarMassCGM2_;
    dimensionedScalar Gmin1_;
    dimensionedScalar Gmin2_;
    dimensionedScalar km01_;
    dimensionedScalar km02_;
    scalar Ke1_;
    scalar Ke2_;
    scalar partitionScale1_;
    scalar partitionScale2_;
    dimensionedScalar z1Nucleation_;
    dimensionedScalar z2Nucleation_;

    volScalarField L10_;
    volScalarField L32_;
    volScalarField meanZ1_;
    volScalarField meanZ2_;
    volScalarField solidCGM1Ppm_;
    volScalarField solidCGM2Ppm_;
    volScalarField totalImpurityPpm_;
    volScalarField crystalPurityPercent_;
    volScalarField inhibitionFactor_;
    volScalarField equivalentGrowth_;
    volScalarField SYact_;
    volScalarField SI1act_;
    volScalarField SI2act_;

    scalarField crystallizationSourceScale_;

    void validateConfiguration() const;
    void updateStatistics();
    void updateKineticDiagnostics();
    void calcSpeciesTransfer
    (
        const scalarField& m300Before,
        const scalarField& m010Before,
        const scalarField& m001Before
    );

    scalar massTransferCoefficient
    (
        const scalar growthRate,
        const scalar km0
    ) const;

    void kineticState
    (
        const label celli,
        scalar& p,
        scalar& GL,
        scalar& q1,
        scalar& q2
    ) const;

    scalar crystallizationSource
    (
        const labelList& momentOrder,
        const label celli
    );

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

    virtual scalar cellMomentSource
    (
        const labelList& momentOrder,
        const label celli,
        const scalarQuadratureApproximation& quadrature,
        const label environment
    );

public:

    TypeName("crysDualImpurityPopulationBalance");

    crysDualImpurityPopulationBalance
    (
        const word& name,
        const dictionary& dict,
        const surfaceScalarField& phi
    );

    virtual ~crysDualImpurityPopulationBalance();

    virtual scalar realizableCo() const;
    virtual scalar CoNum() const;
    virtual void solve();
    virtual bool readIfModified();

    void correctKinetics();

    virtual void postSpeciesUpdate()
    {
        correctKinetics();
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
        return wordList({"Ci1", "Ci2"});
    }

    virtual const volScalarField::Internal& SIact(const label i) const
    {
        if (i == 0)
        {
            return SI1act_();
        }
        if (i == 1)
        {
            return SI2act_();
        }

        return crystallizationPopulationBalanceModel::SIact(i);
    }

    const volScalarField::Internal& SI1act() const
    {
        return SI1act_();
    }

    const volScalarField::Internal& SI2act() const
    {
        return SI2act_();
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
