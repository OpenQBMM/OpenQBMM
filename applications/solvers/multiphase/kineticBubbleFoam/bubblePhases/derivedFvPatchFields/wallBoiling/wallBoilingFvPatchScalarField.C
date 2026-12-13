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

\*---------------------------------------------------------------------------*/

#include "wallBoilingFvPatchScalarField.H"
#include "addToRunTimeSelectionTable.H"
#include "fvPatchFieldMapper.H"
#include "volFields.H"
#include "mathematicalConstants.H"
#include "bubbleSystem.H"
#include "basicSpecieMixture.H"
#include "pairInfo.H"

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace
{

//- The dictionary of the partition model where the condition gives none
Foam::dictionary defaultPartitionDict()
{
    Foam::dictionary dict;
    dict.add("type", "KurulPodowski");
    return dict;
}

} // End anonymous namespace


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::wallBoilingFvPatchScalarField::resetResults()
{
    // Sized to the patch and zeroed on every face: a resize alone keeps the
    // values of the faces it has, and a face that stops boiling would keep
    // the bubbles of the step before
    for
    (
        scalarField* result
      : {
            &qWall_, &qLiquid_, &qVapour_, &qVapourFace_, &N_, &G_, &m_, &h_,
            &qEvaporation_, &superheat_
        }
    )
    {
        result->resize(size());
        *result = Zero;
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::wallBoilingFvPatchScalarField::wallBoilingFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF
)
:
    parent_bctype(p, iF),
    q_(0),
    relax_(0.5),
    siteDensityDict_(),
    departureDiameterDict_(),
    departureFrequencyDict_(),
    partitionDict_(defaultPartitionDict()),
    siteDensity_(nullptr),
    departureDiameter_(nullptr),
    departureFrequency_(nullptr),
    partition_(nullptr),
    Tw_(p.size(), Zero)
{
    resetResults();
}


Foam::wallBoilingFvPatchScalarField::wallBoilingFvPatchScalarField
(
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const dictionary& dict
)
:
    parent_bctype(p, iF, dict),
    q_(dict.get<scalar>("q")),
    relax_(dict.getOrDefault<scalar>("relax", 0.5)),
    siteDensityDict_(dict.subDict("siteDensity")),
    departureDiameterDict_(dict.subDict("departureDiameter")),
    departureFrequencyDict_(dict.subDict("departureFrequency")),
    partitionDict_
    (
        dict.found("partition")
      ? dict.subDict("partition")
      : defaultPartitionDict()
    ),
    siteDensity_
    (
        interfacialTransfer::nucleationSiteDensityModel::New(siteDensityDict_)
    ),
    departureDiameter_
    (
        interfacialTransfer::departureDiameterModel::New
        (
            departureDiameterDict_
        )
    ),
    departureFrequency_
    (
        interfacialTransfer::departureFrequencyModel::New
        (
            departureFrequencyDict_
        )
    ),
    partition_
    (
        interfacialTransfer::heatFluxPartitionModel::New(partitionDict_)
    ),
    Tw_(p.size(), Zero)
{
    // The wall temperature of every face: the one written, or the
    // temperature of the liquid next to the wall at the start
    if (dict.found("Tw"))
    {
        Tw_ = scalarField("Tw", dict, p.size());
    }
    else
    {
        Tw_ = this->patchInternalField();
    }

    resetResults();
}


Foam::wallBoilingFvPatchScalarField::wallBoilingFvPatchScalarField
(
    const wallBoilingFvPatchScalarField& ptf,
    const fvPatch& p,
    const DimensionedField<scalar, volMesh>& iF,
    const fvPatchFieldMapper& mapper
)
:
    parent_bctype(ptf, p, iF, mapper),
    q_(ptf.q_),
    relax_(ptf.relax_),
    siteDensityDict_(ptf.siteDensityDict_),
    departureDiameterDict_(ptf.departureDiameterDict_),
    departureFrequencyDict_(ptf.departureFrequencyDict_),
    partitionDict_(ptf.partitionDict_),
    siteDensity_
    (
        interfacialTransfer::nucleationSiteDensityModel::New(siteDensityDict_)
    ),
    departureDiameter_
    (
        interfacialTransfer::departureDiameterModel::New
        (
            departureDiameterDict_
        )
    ),
    departureFrequency_
    (
        interfacialTransfer::departureFrequencyModel::New
        (
            departureFrequencyDict_
        )
    ),
    partition_
    (
        interfacialTransfer::heatFluxPartitionModel::New(partitionDict_)
    ),
    Tw_(ptf.Tw_, mapper)
{
    resetResults();
}


Foam::wallBoilingFvPatchScalarField::wallBoilingFvPatchScalarField
(
    const wallBoilingFvPatchScalarField& ptf,
    const DimensionedField<scalar, volMesh>& iF
)
:
    parent_bctype(ptf, iF),
    q_(ptf.q_),
    relax_(ptf.relax_),
    siteDensityDict_(ptf.siteDensityDict_),
    departureDiameterDict_(ptf.departureDiameterDict_),
    departureFrequencyDict_(ptf.departureFrequencyDict_),
    partitionDict_(ptf.partitionDict_),
    siteDensity_
    (
        interfacialTransfer::nucleationSiteDensityModel::New(siteDensityDict_)
    ),
    departureDiameter_
    (
        interfacialTransfer::departureDiameterModel::New
        (
            departureDiameterDict_
        )
    ),
    departureFrequency_
    (
        interfacialTransfer::departureFrequencyModel::New
        (
            departureFrequencyDict_
        )
    ),
    partition_
    (
        interfacialTransfer::heatFluxPartitionModel::New(partitionDict_)
    ),
    Tw_(ptf.Tw_),
    qWall_(ptf.qWall_),
    qLiquid_(ptf.qLiquid_),
    qVapour_(ptf.qVapour_),
    qVapourFace_(ptf.qVapourFace_),
    N_(ptf.N_),
    G_(ptf.G_),
    m_(ptf.m_),
    h_(ptf.h_),
    qEvaporation_(ptf.qEvaporation_),
    superheat_(ptf.superheat_)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::labelList Foam::wallBoilingFvPatchScalarField::patches
(
    const volScalarField& T
)
{
    DynamicList<label> found;

    forAll(T.boundaryField(), patchi)
    {
        if (isA<wallBoilingFvPatchScalarField>(T.boundaryField()[patchi]))
        {
            found.append(patchi);
        }
    }

    return labelList(std::move(found));
}


void Foam::wallBoilingFvPatchScalarField::autoMap
(
    const fvPatchFieldMapper& m
)
{
    parent_bctype::autoMap(m);
    Tw_.autoMap(m);

    // A face the mapping creates starts from the temperature of its cell,
    // as a face without a written Tw does
    if (m.hasUnmapped())
    {
        const scalarField Tc(this->patchInternalField());
        const labelUList& addr = m.directAddressing();

        forAll(addr, facei)
        {
            if (addr[facei] < 0)
            {
                Tw_[facei] = Tc[facei];
            }
        }
    }

    resetResults();
}


void Foam::wallBoilingFvPatchScalarField::rmap
(
    const fvPatchScalarField& ptf,
    const labelList& addr
)
{
    parent_bctype::rmap(ptf, addr);

    const wallBoilingFvPatchScalarField& tiptf =
        refCast<const wallBoilingFvPatchScalarField>(ptf);

    Tw_.rmap(tiptf.Tw_, addr);
}


void Foam::wallBoilingFvPatchScalarField::correct
(
    const interfacialTransfer::vapourPressureModel& vapourPressure,
    const label vapourSpecies,
    const scalar dHcVapour,
    const volScalarField& xs,
    const volScalarField& CpL,
    const volScalarField& wettedShare,
    const volScalarField& liquidLeft
)
{
    if
    (
        !siteDensity_ || !departureDiameter_ || !departureFrequency_
     || !partition_
    )
    {
        FatalErrorInFunction
            << "The wallBoiling condition of " << internalField().name()
            << " on patch " << patch().name()
            << " was constructed without its dictionary, so it has no models."
            << nl << exit(FatalError);
    }

    const fvMesh& mesh = patch().boundaryMesh().mesh();

    const bubbleSystem& fluid =
        db().lookupObject<bubbleSystem>("phaseProperties");
    const continuousPhase& liquid = fluid.liquid();
    const dispersedPhase& bubbles = fluid.bubbles();

    const uniformDimensionedVectorField& g = fluid.g();

    const volScalarField& pL = liquid.thermo().p();
    const basicSpecieMixture& compositionL = liquid.composition();
    const label jv = vapourSpecies;
    const label s = liquid.inertIndex();
    const scalar magG = mag(g.value());
    const scalar deltaT = db().time().deltaTValue();

    const scalar sigma =
        interfacialTransfer::pairInfo
        (
            fluid,
            bubbles.name(),
            "in",
            liquid.name()
        ).sigma().value();

    const volScalarField alphatL(liquid.alphat());
    const volScalarField kappaLiquid(liquid.thermo().kappa());
    const volScalarField& rhoLiquid = liquid.rho();

    const label patchi = patch().index();
    const labelUList& faceCells = patch().faceCells();

    const scalarField Tc(this->patchInternalField());
    const scalarField kappaEff
    (
        liquid.thermo().kappaEff
        (
            alphatL.boundaryField()[patchi],
            patchi
        )
    );
    const scalarField& delta = patch().deltaCoeffs();
    const scalarField& magSf = patch().magSf();

    const scalar qw = q_;

    resetResults();

    const label jvSize = bubbles.sizeIndex();
    const bool vapourEnergy = bubbles.energy();
    const label nNodes = bubbles.quadrature().nodes().size();

    forAll(faceCells, facei)
    {
        const label celli = faceCells[facei];

        // The heat flux of the face, and the conduction from the wall to
        // the centre of the cell on the effective conductivity of the
        // liquid
        const scalar hc = kappaEff[facei]*delta[facei];
        const scalar AbyV = magSf[facei]/mesh.V()[celli];

        qWall_[facei] = qw*magSf[facei];

        // The share of the face the liquid wets, on which its partition
        // carries the flux; the rest convects to the vapour of the cell
        const scalar fL = wettedShare[celli];

        // The vapour of the cell: the mass of the nodes per unit volume
        // and their temperature, the mean on their masses
        scalar massG = 0;
        scalar massGT = 0;

        for (label nodei = 0; nodei < nNodes; nodei++)
        {
            const volVelocityNode& node = bubbles.quadrature().nodes()[nodei];

            const scalar massi =
                max(node.weight()[celli], scalar(0))
               *max(node.abscissae()[jvSize][celli], scalar(0));

            massG += massi;
            massGT += massi*bubbles.T(nodei)[celli];
        }

        const scalar TG = massG > 0 ? massGT/massG : Tc[facei];
        const scalar pc = pL[celli];

        // The coefficient of the convection from the dry share of the
        // face to the vapour over the step: the conduction of the vapour
        // from the wall to the centre of the cell on its effective
        // conductivity, its turbulent diffusivity the liquid's at the
        // wall in its own mass (the vapour moves with the eddies of the
        // liquid), and over the step the vapour of the cell relaxes to
        // the wall by the exponential of its heat capacity, so that it
        // takes (1 - fL) hG (Tw - TG) exactly and ends no hotter than the
        // wall; nothing where the vapour carries no enthalpy, or the
        // cell holds none
        scalar hG = 0;

        if (vapourEnergy && fL < 1 && massG > 0)
        {
            const scalar CpG = bubbles.composition().Cp(jv, pc, TG);
            const scalar kappaG = bubbles.composition().kappa(jv, pc, TG);
            const scalar rhoG = bubbles.composition().rho(jv, pc, TG);

            const scalar alphatG =
                alphatL.boundaryField()[patchi][facei]*rhoG
               /rhoLiquid[celli];

            const scalar hG0 = (kappaG + CpG*alphatG)*delta[facei];

            const scalar x = (1 - fL)*hG0*AbyV*deltaT/(massG*CpG);

            hG = hG0*(x > SMALL ? (1 - exp(-x))/x : 1);
        }

        // The shares of the flux at the temperature at which the branches
        // carry it, the root of the step: the vapour's by its convection,
        // which a vapour hotter than the wall gives through it to the
        // liquid, the liquid's the rest; the heat of a cooled wall is the
        // liquid's. At the relaxed temperature the branches would not sum
        // to the flux, and the vapour's could exceed it, leaving the liquid
        // a negative share
        auto setShares = [&](const scalar Tw)
        {
            const scalar qV = qw > 0 ? (1 - fL)*hG*(Tw - TG) : 0;

            qVapour_[facei] = qV*AbyV;
            qVapourFace_[facei] = qV*magSf[facei];
            qLiquid_[facei] = (qw - qV)*AbyV;
        };

        // The temperature of the wall without boiling, where the
        // conduction to the liquid on the wet share and the convection to
        // the vapour on the dry carry the flux together; the conduction
        // alone where neither can take it (a dry wall whose vapour
        // carries no enthalpy: the liquid takes the flux, as a wet wall's)
        const scalar hDry = fL*hc + (1 - fL)*hG;
        const scalar Tdry =
            hDry > VSMALL
          ? (qw + fL*hc*Tc[facei] + (1 - fL)*hG*TG)/hDry
          : Tc[facei] + qw/max(hc, VSMALL);

        const scalar Tsat = vapourPressure.TSat(pc/max(xs[celli], SMALL));

        if (qw <= 0 || Tdry <= Tsat)
        {
            Tw_[facei] = (1 - relax_)*Tw_[facei] + relax_*Tdry;
            setShares(Tdry);
            continue;
        }

        const scalar rhoL = rhoLiquid[celli];
        const scalar CpLc = CpL[celli];
        const scalar kappaLc = kappaLiquid[celli];

        // The vapour at saturation and the pressure of the cell, which the
        // departure diameter is taken on; where the bubbles feel their
        // Laplace pressure, the vapour of the bubbles that leave is at the
        // pressure inside a bubble of that diameter, for their mass and
        // all the rest
        scalar rhoV = bubbles.composition().rho(jv, pc, Tsat);

        const scalar L =
            dHcVapour
          + bubbles.composition().Hs(jv, pc, Tsat)
          - compositionL.Hs(s, pc, Tsat);

        const scalar d =
            departureDiameter_->d(Tsat, Tc[facei], rhoL, rhoV, sigma, magG);

        if (bubbles.laplacePressure())
        {
            rhoV =
                bubbles.composition().rho
                (
                    jv, bubbles.pressureInside(pc, d), Tsat
                );
        }

        const scalar Ja =
            rhoL*CpLc*max(Tsat - Tc[facei], scalar(0))/(rhoV*L);

        const scalar f = departureFrequency_->f(d, rhoL, rhoV, sigma, magG);

        const scalar Al = partition_->influenceArea(Ja);

        // The coefficient of the quenching
        const scalar hq =
            partition_->quenchingCoefficient(kappaLc, rhoL, CpLc, f);

        // The wall temperature at which the partition and the convection
        // carry the flux, relaxed from the one of the step before
        const scalar Troot =
            partition_->wallTemperature
            (
                siteDensity_(),
                Tsat,
                Tdry,
                d,
                Al,
                hc,
                hq,
                Tc[facei],
                rhoL,
                rhoV,
                sigma,
                f,
                L,
                qw,
                fL,
                hG,
                TG
            );

        Tw_[facei] = (1 - relax_)*Tw_[facei] + relax_*Troot;
        setShares(Troot);

        if (Tw_[facei] <= Tsat)
        {
            continue;
        }

        const scalar N =
            siteDensity_->N(Tw_[facei], Tsat, rhoL, rhoV, sigma, L);

        const scalar A2e = partition_->evaporationArea(N, d, Al);

        // The bubbles that leave the wet share of the face per unit area
        // and time, and the vapour they take, no more than the share of
        // the flux the liquid receives pays for, nor more than the liquid
        // the step leaves the cell
        const scalar m = rhoV*constant::mathematical::pi/6*pow3(d);

        scalar rate = fL*A2e*d*rhoV*f/(6*m);

        const scalar rateMax =
            min
            (
                max(qLiquid_[facei]/AbyV, scalar(0))/(m*L),
                max(liquidLeft[celli], scalar(0))/(m*deltaT*AbyV)
            );

        if (rate > rateMax)
        {
            rate = rateMax;
        }

        if (rate <= 0)
        {
            continue;
        }

        N_[facei] = rate*AbyV;
        G_[facei] = rate*m*AbyV;
        m_[facei] = m;
        h_[facei] = bubbles.composition().Hs(jv, pc, Tsat);
        qEvaporation_[facei] = rate*m*L*magSf[facei];
        superheat_[facei] = Tw_[facei] - Tsat;
    }
}


void Foam::wallBoilingFvPatchScalarField::write(Ostream& os) const
{
    parent_bctype::write(os);

    os.writeEntry("q", q_);
    os.writeEntry("relax", relax_);
    siteDensityDict_.writeEntry("siteDensity", os);
    departureDiameterDict_.writeEntry("departureDiameter", os);
    departureFrequencyDict_.writeEntry("departureFrequency", os);
    partitionDict_.writeEntry("partition", os);
    Tw_.writeEntry("Tw", os);
    fvPatchField<scalar>::writeValueEntry(os);
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
    makePatchTypeField
    (
        fvPatchScalarField,
        wallBoilingFvPatchScalarField
    );
}


// ************************************************************************* //
