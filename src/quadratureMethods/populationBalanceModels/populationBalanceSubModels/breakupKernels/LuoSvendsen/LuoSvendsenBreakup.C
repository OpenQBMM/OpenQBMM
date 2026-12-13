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

#include "LuoSvendsenBreakup.H"
#include "fluidThermo.H"
#include "turbulenceModel.H"
#include "mathematicalConstants.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

const Foam::scalar
Foam::populationBalanceSubModels::LuoSvendsenBreakup::cutExponent = 60;

const Foam::label
Foam::populationBalanceSubModels::LuoSvendsenBreakup::maxParents = 16;


// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace
{

//- The dictionary, of dict and of those enclosing it, that holds a keyword;
//  dict where none does
const Foam::dictionary& holder
(
    const Foam::dictionary& dict,
    const Foam::word& keyword
)
{
    const auto finder =
        dict.csearch(keyword, Foam::keyType::LITERAL_RECURSIVE);

    return finder.good() ? finder.context() : dict;
}

} // End anonymous namespace


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::populationBalanceSubModels::LuoSvendsenBreakup::GaussLegendre
(
    const label n,
    scalarList& nodes,
    scalarList& weights
)
{
    nodes.setSize(n);
    weights.setSize(n);

    // The roots of the Legendre polynomial of degree n by Newton's method
    // from their asymptotic estimates, symmetric about the origin
    for (label i = 0; i < (n + 1)/2; i++)
    {
        scalar z =
            Foam::cos(constant::mathematical::pi*(i + 0.75)/(n + 0.5));

        scalar dPn = 0;

        for (label iter = 0; iter < 100; iter++)
        {
            scalar Pn = 1;
            scalar Pnm1 = 0;

            for (label j = 1; j <= n; j++)
            {
                const scalar Pnm2 = Pnm1;
                Pnm1 = Pn;
                Pn = ((2*j - 1)*z*Pnm1 - (j - 1)*Pnm2)/j;
            }

            dPn = n*(z*Pn - Pnm1)/(sqr(z) - 1);

            const scalar dz = Pn/dPn;
            z -= dz;

            if (mag(dz) < 1e-15)
            {
                break;
            }
        }

        // Mapped from [-1, 1] to [0, 1], in increasing order
        const scalar w = 1/((1 - sqr(z))*sqr(dPn));

        nodes[i] = 0.5*(1 - z);
        nodes[n - 1 - i] = 0.5*(1 + z);
        weights[i] = w;
        weights[n - 1 - i] = w;
    }
}


Foam::label Foam::populationBalanceSubModels::LuoSvendsenBreakup::nNodes
(
    const dictionary& dict,
    const word& keyword
)
{
    const dictionary& source = holder(dict, keyword);
    const label n = source.getOrDefault<label>(keyword, 20);

    if (n < 1)
    {
        FatalIOErrorInFunction(source)
            << keyword << " = " << n << ": a quadrature needs a node at least"
            << exit(FatalIOError);
    }

    return n;
}


void Foam::populationBalanceSubModels::LuoSvendsenBreakup::evaluate
(
    parent& p
) const
{
    const scalar epsilon = epsilonc_[p.celli];

    // Without dissipation no eddy has energy: no breakup, and the daughters
    // of the limit, the parent and a fragment of no volume
    if (p.d <= 0 || epsilon <= 0)
    {
        p.integral = 0;
        p.f = scalarList(1, Zero);
        p.weight = scalarList(1, scalar(1));

        return;
    }

    const scalar Bp = B(p.d, p.celli);
    const scalar xiMinp = xiMin(p.d, p.celli);

    // Beyond fMax c_f B exceeds the cut, since c_f >= gamma f^(2/3) on
    // (0, 1/2]
    const scalar gamma = 2 - Foam::pow(2.0, 2.0/3.0);

    const scalar fMax =
        Bp > 0
      ? min(0.5, Foam::pow(cutExponent/(gamma*Bp), 1.5))
      : 0.5;

    const label n = fractionNodes_.size();

    p.f.setSize(n);
    p.weight.setSize(n);

    scalar sum = 0;

    forAll(fractionNodes_, i)
    {
        const scalar s = fractionNodes_[i];
        const scalar f = fMax*pow6(s);
        const scalar df = 6*fMax*pow5(s)*fractionWeights_[i];
        const scalar b = cf(f)*Bp;

        // A parent smaller than the smallest eddy takes the limit of the
        // daughters as xiMin tends to one
        const scalar I =
            xiMinp < 1 ? eddyIntegral(b, xiMinp) : Foam::exp(-b);

        p.f[i] = f;
        p.weight[i] = I*df;
        sum += p.weight[i];
    }

    p.integral = xiMinp < 1 ? sum : 0;

    if (sum > 0)
    {
        forAll(p.weight, i)
        {
            p.weight[i] /= sum;
        }
    }
    else
    {
        // Every node underflows: the daughters of the limit of a large B
        p.f = scalarList(1, Zero);
        p.weight = scalarList(1, scalar(1));
    }
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::LuoSvendsenBreakup::LuoSvendsenBreakup
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    mesh_(mesh),
    continuousPhase_
    (
        holder(dict, "continuousPhase")
       .getOrDefault<word>("continuousPhase", word::null)
    ),
    sigma_("sigma", dimForce/dimLength, holder(dict, "sigma")),
    C4_(holder(dict, "C4").getOrDefault<scalar>("C4", 0.923)),
    beta_(holder(dict, "beta").getOrDefault<scalar>("beta", 2.05)),
    minEddyRatio_
    (
        holder(dict, "minEddyRatio").getOrDefault<scalar>("minEddyRatio", 11.4)
    ),
    fractionNodes_(),
    fractionWeights_(),
    eddyNodes_(),
    eddyWeights_(),
    epsilonc_
    (
        IOobject
        (
            "LuoSvendsen:epsilonc",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        mesh,
        dimensionedScalar(sqr(dimVelocity)/dimTime, Zero)
    ),
    rhoc_
    (
        IOobject
        (
            "LuoSvendsen:rhoc",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        mesh,
        dimensionedScalar(dimDensity, Zero)
    ),
    nuc_
    (
        IOobject
        (
            "LuoSvendsen:nuc",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE,
            false
        ),
        mesh,
        dimensionedScalar(dimViscosity, Zero)
    ),
    parents_(maxParents)
{
    GaussLegendre
    (
        nNodes(dict, "nFractionNodes"),
        fractionNodes_,
        fractionWeights_
    );

    GaussLegendre
    (
        nNodes(dict, "nEddySizeNodes"),
        eddyNodes_,
        eddyWeights_
    );
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::populationBalanceSubModels::LuoSvendsenBreakup::update()
{
    const fluidThermo& thermo =
        mesh_.lookupObject<fluidThermo>
        (
            IOobject::groupName(basicThermo::dictName, continuousPhase_)
        );

    const turbulenceModel& turb =
        mesh_.lookupObject<turbulenceModel>
        (
            IOobject::groupName
            (
                turbulenceModel::propertiesName,
                continuousPhase_
            )
        );

    epsilonc_ = turb.epsilon();
    epsilonc_.clamp_min(0);
    rhoc_ = thermo.rho();
    nuc_ = thermo.mu()/rhoc_;

    parents_.clear();
}


Foam::scalar Foam::populationBalanceSubModels::LuoSvendsenBreakup::cf
(
    const scalar f
)
{
    // (1 - f)^(2/3) - 1 without the cancellation of a small f
    return Foam::cbrt(sqr(f)) + std::expm1(2.0/3.0*std::log1p(-f));
}


Foam::scalar Foam::populationBalanceSubModels::LuoSvendsenBreakup::eddyIntegral
(
    const scalar b,
    const scalar xiMin
) const
{
    if (xiMin >= 1)
    {
        return 0;
    }

    // The eddies where b xi^(-11/3) exceeds b by more than the cut are left
    // out
    const scalar xiLow =
        b > 0
      ? max(xiMin, Foam::pow(b/(b + cutExponent), 3.0/11.0))
      : xiMin;

    const scalar L = -Foam::log(xiLow);

    // On v = ln(xi), (1 + xi)^2 xi^(-11/3) dxi = (1 + xi)^2 xi^(-8/3) dv
    scalar I = 0;

    forAll(eddyNodes_, j)
    {
        const scalar v = -L*(1 - eddyNodes_[j]);
        const scalar xi = Foam::exp(v);
        const scalar xi83 = Foam::exp(-8.0/3.0*v);

        I += eddyWeights_[j]*sqr(1 + xi)*xi83*Foam::exp(-b*xi83/xi);
    }

    return L*I;
}


Foam::scalar Foam::populationBalanceSubModels::LuoSvendsenBreakup::B
(
    const scalar d,
    const label celli
) const
{
    return
        12*sigma_.value()
       /(
            beta_*rhoc_[celli]*Foam::cbrt(sqr(epsilonc_[celli]))
           *Foam::pow(d, 5.0/3.0)
        );
}


Foam::scalar Foam::populationBalanceSubModels::LuoSvendsenBreakup::xiMin
(
    const scalar d,
    const label celli
) const
{
    return
        minEddyRatio_
       *Foam::sqrt(Foam::sqrt(pow3(nuc_[celli])/epsilonc_[celli]))/d;
}


Foam::scalar
Foam::populationBalanceSubModels::LuoSvendsenBreakup::fractionRate
(
    const scalar f,
    const scalar d,
    const label celli
) const
{
    if (d <= 0 || epsilonc_[celli] <= 0)
    {
        return 0;
    }

    return
        C4_*Foam::cbrt(epsilonc_[celli]/sqr(d))
       *eddyIntegral(cf(f)*B(d, celli), xiMin(d, celli));
}


const Foam::populationBalanceSubModels::LuoSvendsenBreakup::parent&
Foam::populationBalanceSubModels::LuoSvendsenBreakup::breakup
(
    const scalar d,
    const label celli
) const
{
    // The moments of a cell ask for the same parents in turn
    if (parents_.size() && parents_[0].celli != celli)
    {
        parents_.clear();
    }

    forAll(parents_, i)
    {
        if (parents_[i].d == d)
        {
            return parents_[i];
        }
    }

    // A capacity that is never exceeded keeps the references valid until
    // the next call
    if (parents_.size() == maxParents)
    {
        parents_.clear();
    }

    parents_.append(parent());

    parent& p = parents_.last();
    p.celli = celli;
    p.d = d;

    evaluate(p);

    return p;
}


Foam::scalar
Foam::populationBalanceSubModels::LuoSvendsenBreakup::specificRate
(
    const scalar d,
    const label celli
) const
{
    const parent& p = breakup(d, celli);

    if (p.integral <= 0)
    {
        return 0;
    }

    return C4_*Foam::cbrt(epsilonc_[celli]/sqr(d))*p.integral;
}


Foam::scalar
Foam::populationBalanceSubModels::LuoSvendsenBreakup::daughterMoment
(
    const scalar p,
    const scalar d,
    const label celli
) const
{
    const parent& pb = breakup(d, celli);

    // The fractions f and 1 - f of each breakup
    scalar m = 0;

    forAll(pb.f, i)
    {
        m += pb.weight[i]*(Foam::pow(pb.f[i], p) + Foam::pow(1 - pb.f[i], p));
    }

    return m;
}


// ************************************************************************* //
