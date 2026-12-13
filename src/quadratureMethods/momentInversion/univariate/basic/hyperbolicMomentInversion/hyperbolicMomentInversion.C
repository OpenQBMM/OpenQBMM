/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2014-2018 by Alberto Passalacqua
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

#include "hyperbolicMomentInversion.H"
#include "addToRunTimeSelectionTable.H"

#include "error.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(hyperbolicMomentInversion, 0);

    addToRunTimeSelectionTable
    (
        univariateMomentInversion,
        hyperbolicMomentInversion,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::hyperbolicMomentInversion::hyperbolicMomentInversion
(
    const dictionary& dict,
    const label nMaxNodes
)
:
    univariateMomentInversion(dict, nMaxNodes),
    varianceTolerance_
    (
        dict.lookupOrDefault<scalar>("varianceTolerance", 1.0e-12)
    ),
    qMax_(dict.lookupOrDefault<scalar>("qMax", 30.0)),
    smallNegRealizability_
    (
        dict.lookupOrDefault<scalar>
        (
            "smallNegRealizability",
            -1.0e-6
        )
    )
{
    if (varianceTolerance_ < 0 || varianceTolerance_ >= 1)
    {
        FatalIOErrorInFunction(dict)
            << "The value of varianceTolerance must be in [0, 1)." << nl
            << "    varianceTolerance: " << varianceTolerance_ << nl
            << exit(FatalIOError);
    }

    if (dict.found("etaMin"))
    {
        WarningInFunction
            << "Obsolete entry etaMin not used: see varianceTolerance."
            << endl;
    }

    nInvertibleMoments_ = 5;
    nNodes_ = 3;
    weights_.setSize(nNodes_, Zero);
    abscissae_.setSize(nNodes_, Zero);
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

Foam::scalar Foam::hyperbolicMomentInversion::ratio
(
    const scalar a,
    const scalar b,
    const scalar bound
)
{
    // b is positive. The quotient is formed where it is within the range
    // of the arithmetic, and held to the bound, which only an
    // unrealizable set reaches
    scalar r = a > 0 ? VGREAT : -VGREAT;

    if (b >= 1 || mag(a) < VGREAT*b)
    {
        r = a/b;
    }

    return min(max(r, -bound), bound);
}


Foam::scalar Foam::hyperbolicMomentInversion::skewness
(
    const scalar c2,
    const scalar c3
)
{
    return ratio(ratio(c3, c2, VGREAT), sqrt(c2), ROOTVGREAT);
}


Foam::scalar Foam::hyperbolicMomentInversion::kurtosis
(
    const scalar c2,
    const scalar c4
)
{
    return ratio(ratio(c4, c2, VGREAT), c2, 0.1*VGREAT);
}


void Foam::hyperbolicMomentInversion::standardisedQuadrature
(
    const scalar m0,
    const scalar mean,
    const scalar sqrtC2,
    scalar q,
    scalar eta
)
{
    // Held within the range their squares and sums are formed in
    q = min(max(q, -ROOTVGREAT), ROOTVGREAT);
    eta = min(max(eta, -0.1*VGREAT), 0.1*VGREAT);

    // Realizability: eta >= 1 + q^2. A set below it is moved onto the
    // boundary along the line through (q, eta) and the Gaussian (0, 3)
    scalar realizability = eta - 1.0 - sqr(q);

    if (realizability < 0)
    {
        if (mag(q) > SMALL)
        {
            const scalar slope =
                sign(q)*ratio(eta - 3.0, mag(q), ROOTVGREAT);

            const scalar sqrtDet = sqrt(8.0 + sqr(slope));

            q = q > 0.0 ? (slope + sqrtDet)/2.0 : (slope - sqrtDet)/2.0;
        }
        else
        {
            q = 0.0;
        }

        eta = 1.0 + sqr(q);

        if (realizability < smallNegRealizability_ && debug)
        {
            WarningInFunction
                << "The fourth-order central moment is too SMALL."
                << " Realizability = " << realizability << nl
                << endl;
        }
    }

    // Bind skewness
    if (mag(q) > qMax_)
    {
        const scalar slope = (eta - 3.0)/q;

        q = qMax_*sign(q);
        eta = 3.0 + q*slope;

        if (eta - sqr(q) - 1.0 < 0.0)
        {
            eta = 1.0 + sqr(q);
        }
    }

    scalar sqrQ = sqr(q);
    scalar sqrtZ = sqrt(4.0*eta - 3.0*sqrQ);
    scalar invSqrtZ = 1.0/sqrtZ;

    // Compute unscaled abscissae
    abscissae_[0] = 0.5*(q - sqrtZ);
    abscissae_[1] = 0.0;
    abscissae_[2] = 0.5*(q + sqrtZ);

    scalar abscissaeProd = max(- abscissae_[0]*abscissae_[2], 1.0 + SMALL);

    // Compute weights
    weights_[0] = - invSqrtZ/abscissae_[0];
    weights_[1] = 1.0 - 1.0/abscissaeProd;
    weights_[2] = invSqrtZ/abscissae_[2];

    // Sum weights
    scalar weightSum = 0.0;
    forAll(weights_, wi)
    {
        weightSum += weights_[wi];
    }

    // Rescale weights
    forAll(weights_, wi)
    {
        weights_[wi] /= weightSum;
    }

    scalar scaleFactor = 0.0;

    forAll(weights_, wi)
    {
        scaleFactor += weights_[wi]*sqr(abscissae_[wi])/weightSum;
    }

    // Rescale abscissae
    forAll(abscissae_, ai)
    {
        abscissae_[ai] *= sqrtC2/scaleFactor;
    }

    forAll(weights_, wi)
    {
        weights_[wi] *= m0;

        if (weights_[wi] < 0.0)
        {
            FatalErrorInFunction
                << "Negative weight found in hyperbolic moment inversion."
                << exit(FatalError);
        }

        abscissae_[wi] += mean;
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::hyperbolicMomentInversion::correctRecurrence
(
    univariateMomentSet& moments,
    scalarList& alpha,
    scalarList& beta
)
{
    NotImplemented;
    return;
}

void Foam::hyperbolicMomentInversion::calcNQuadratureNodes
(
    univariateMomentSet& moments
)
{
    nInvertibleMoments_ = 5;
    nNodes_ = 3;
}

void Foam::hyperbolicMomentInversion::invert
(
    univariateMomentSet& moments
)
{
    if (moments[0] < SMALL)
    {
        weights_[0] = 0.0;
        weights_[1] = moments[0];
        weights_[2] = 0.0;

        abscissae_[0] = 0.0;
        abscissae_[1] = 0.0;
        abscissae_[2] = 0.0;

        return;
    }

    // Compute normalized moments
    scalarList normalizedMoments(moments);

    forAll(normalizedMoments, mi)
    {
        normalizedMoments[mi] /= moments[0];
    }

    scalar meanVelocity = normalizedMoments[1];

    // Compute central moments
    scalarList centralMoments(normalizedMoments);

    centralMoments[0] = 1.0;
    centralMoments[2] -= sqr(meanVelocity);

    centralMoments[3] -=
        3.0*meanVelocity*normalizedMoments[2]
      - 2.0*pow3(meanVelocity);

    centralMoments[4] -=
        4.0*meanVelocity*normalizedMoments[3]
      - 6.0*sqr(meanVelocity)*normalizedMoments[2]
      + 3.0*pow4(meanVelocity);

    // The variance is the difference of the second moment and the square
    // of the mean: within the round-off of that difference the population
    // has no spread, and its nodes are at the mean. Above it the variance
    // is kept, however small, and the set is inverted on its standardised
    // moments, formed as ratios so that no power of the variance leaves
    // the range of the arithmetic.
    const scalar c2 = centralMoments[2];
    const scalar resolved = varianceTolerance_*normalizedMoments[2];

    if (c2 < -resolved)
    {
        WarningInFunction
            << "The second-order central moment is negative. C2 = "
            << c2 << endl;
    }

    if (c2 > resolved)
    {
        const scalar sqrtC2 = sqrt(c2);

        standardisedQuadrature
        (
            moments[0],
            meanVelocity,
            sqrtC2,
            skewness(c2, centralMoments[3]),
            kurtosis(c2, centralMoments[4])
        );
    }
    else
    {
        standardisedQuadrature(moments[0], meanVelocity, 0, 0, 1);
    }
}


void Foam::hyperbolicMomentInversion::invert
(
    const scalar c2,
    const scalar q,
    const scalar eta
)
{
    if (c2 > 0)
    {
        standardisedQuadrature(1, 0, sqrt(c2), q, eta);
    }
    else
    {
        standardisedQuadrature(1, 0, 0, 0, 1);
    }
}

// ************************************************************************* //
