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

Application
    Test-ExtendedMomentInversion

Description
    Checks the extended quadrature method of moments (EQMOM) with the
    lognormal, gamma and beta kernel density functions.

    EQMOM determines n weights, n abscissae and the parameter sigma of the
    kernel from 2 n + 1 moments, so the quadrature it builds, the primary
    nodes with the secondary quadrature of their kernels, reproduces every
    one of them. Each check compares sigma with its expected value and the
    moments of the reconstruction with the given ones; a failure points at
    the primary quadrature, the search for sigma or the secondary
    quadrature. For the beta case, whose primary quadrature is known in
    closed form, the weights and abscissae of the primary nodes are checked
    as well. A Dirac delta must give sigma = 0 and the primary quadrature
    alone.

    Run from this directory, which holds quadratureProperties.

\*---------------------------------------------------------------------------*/

#include "IOmanip.H"
#include "IFstream.H"
#include "scalarList.H"
#include "scalarMatrices.H"
#include "supportType.H"
#include "univariateMomentSet.H"
#include "extendedMomentInversion.H"

using namespace Foam;

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

void compareScalar
(
    const scalar computed,
    const scalar expected,
    const scalar tolerance,
    const string& name
)
{
    Info<< "  " << name << " = " << computed
        << ", expected " << expected << endl;

    const scalar difference = mag(computed - expected);

    if (difference > tolerance*max(mag(expected), SMALL))
    {
        FatalErrorInFunction
            << "The value of " << name << " is not the expected one." << nl
            << "    Computed: " << computed << nl
            << "    Expected: " << expected << nl
            << "    Difference: " << difference << nl
            << "    Tolerance: " << tolerance << nl
            << exit(FatalError);
    }
}


//- Moment of order momentOrder of the reconstructed distribution, computed
//  from the primary and secondary quadrature
Foam::scalar momentFromQuadrature
(
    const extendedMomentInversion& EQMOM,
    const label momentOrder
)
{
    const scalarList& pWeights(EQMOM.primaryWeights());
    const scalarRectangularMatrix& sWeights(EQMOM.secondaryWeights());
    const scalarRectangularMatrix& sAbscissae(EQMOM.secondaryAbscissae());

    scalar moment = 0.0;

    for (label pNodei = 0; pNodei < EQMOM.nPrimaryNodes(); pNodei++)
    {
        scalar secondarySum = 0.0;

        for (label sNodei = 0; sNodei < EQMOM.nSecondaryNodes(); sNodei++)
        {
            secondarySum +=
                sWeights[pNodei][sNodei]
               *pow(sAbscissae[pNodei][sNodei], momentOrder);
        }

        moment += pWeights[pNodei]*secondarySum;
    }

    return moment;
}


void showInputMoments(const scalarList& moments, const string& name)
{
    Info<< "\nTesting " << name << "\n" << endl;

    forAll(moments, momenti)
    {
        Info<< "  inputMoments[" << momenti << "] = " << moments[momenti]
            << endl;
    }

    Info<< endl;
}


//- Invert a moment vector and compare sigma with expectedSigma and the
//  first nPreservedMoments moments of the reconstruction with the given
//  ones, all to a tolerance relative to the expected value. A valid sigma
//  preserves them all.
void testEQMOM
(
    const dictionary& dict,
    const word& kernel,
    const scalarList& inputMoments,
    const supportType& support,
    const scalar expectedSigma,
    const label nPreservedMoments,
    const scalar tolerance
)
{
    dictionary quadratureDict(dict);
    quadratureDict.set("extendedMomentInversion", kernel);

    showInputMoments(inputMoments, kernel + " kernel density function");

    univariateMomentSet moments(inputMoments, support, SMALL, SMALL);

    autoPtr<extendedMomentInversion> EQMOM
    (
        extendedMomentInversion::New
        (
            quadratureDict,
            inputMoments.size(),
            readLabel(quadratureDict.lookup("nSecondaryNodes"))
        )
    );

    EQMOM->invert(moments);

    Info<< "\nVerifying the parameter of the kernel density function\n" << endl;

    compareScalar(EQMOM->sigma(), expectedSigma, tolerance, "sigma");

    Info<< "\nVerifying moment conservation\n" << endl;

    for (label momenti = 0; momenti < nPreservedMoments; momenti++)
    {
        compareScalar
        (
            momentFromQuadrature(EQMOM(), momenti),
            inputMoments[momenti],
            tolerance,
            "moment " + Foam::name(momenti)
        );
    }

    Info<< endl;
}


//- Invert a moment vector and compare the primary quadrature with the
//  expected weights and abscissae, to a tolerance relative to each: the
//  moments and sigma do not tell apart two primary quadratures, the split
//  of the nodes does
void testPrimaryNodes
(
    const dictionary& dict,
    const word& kernel,
    const scalarList& inputMoments,
    const supportType& support,
    const scalarList& expectedWeights,
    const scalarList& expectedAbscissae,
    const scalar tolerance
)
{
    dictionary quadratureDict(dict);
    quadratureDict.set("extendedMomentInversion", kernel);

    univariateMomentSet moments(inputMoments, support, SMALL, SMALL);

    autoPtr<extendedMomentInversion> EQMOM
    (
        extendedMomentInversion::New
        (
            quadratureDict,
            inputMoments.size(),
            readLabel(quadratureDict.lookup("nSecondaryNodes"))
        )
    );

    EQMOM->invert(moments);

    Info<< "\nVerifying the primary nodes of the " << kernel << " kernel\n"
        << endl;

    const scalarList& weights = EQMOM->primaryWeights();
    const scalarList& abscissae = EQMOM->primaryAbscissae();

    forAll(expectedWeights, nodei)
    {
        compareScalar
        (
            weights[nodei],
            expectedWeights[nodei],
            tolerance,
            "weight of node " + Foam::name(nodei)
        );

        compareScalar
        (
            abscissae[nodei],
            expectedAbscissae[nodei],
            tolerance,
            "abscissa of node " + Foam::name(nodei)
        );
    }

    Info<< endl;
}


//- A Dirac delta has no spread for the kernel density function to
//  represent: sigma must be exactly zero, and the primary quadrature alone
//  must reproduce m0 and m1, to 1e-10
void testDiracDelta
(
    const dictionary& dict,
    const word& kernel,
    const scalarList& inputMoments,
    const supportType& support
)
{
    dictionary quadratureDict(dict);
    quadratureDict.set("extendedMomentInversion", kernel);

    showInputMoments
    (
        inputMoments,
        kernel + " kernel density function, Dirac delta"
    );

    univariateMomentSet moments(inputMoments, support, SMALL, SMALL);

    autoPtr<extendedMomentInversion> EQMOM
    (
        extendedMomentInversion::New
        (
            quadratureDict,
            inputMoments.size(),
            readLabel(quadratureDict.lookup("nSecondaryNodes"))
        )
    );

    EQMOM->invert(moments);

    Info<< "\nVerifying the fall back to the primary quadrature...";

    if (EQMOM->sigma() != 0.0)
    {
        FatalErrorInFunction
            << "The kernel density function of a Dirac delta has a non-null "
            << "parameter." << nl
            << "    sigma: " << EQMOM->sigma() << nl
            << exit(FatalError);
    }

    Info<< "OK" << endl;

    Info<< "\nVerifying moment conservation\n" << endl;

    // A single primary node determines the moments of order zero and one
    for (label momenti = 0; momenti < 2; momenti++)
    {
        compareScalar
        (
            momentFromQuadrature(EQMOM(), momenti),
            inputMoments[momenti],
            1.0e-10,
            "moment " + Foam::name(momenti)
        );
    }

    Info<< endl;
}


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

int main(int argc, char *argv[])
{
    Info<< "Reading quadratureProperties\n" << endl;

    IFstream quadraturePropertiesFile("quadratureProperties");
    dictionary quadratureProperties(quadraturePropertiesFile);

    Info<< setprecision(16);

    // Moments of lognormal kernels of parameter sigma = 0.4 on two primary
    // nodes of weight 0.5 at 2 and 3. The lognormal kernel recovers that
    // parameter, and the five moments, to 1e-8, the accuracy of the ten
    // significant digits the moments are given with.
    const scalarList lognormalMoments
    ({
        1.0, 2.708217669, 8.951330468, 35.95258119, 174.4370267
    });

    testEQMOM
    (
        quadratureProperties,
        "lognormal",
        lognormalMoments,
        supportType::RPlus,
        0.4,
        5,
        1.0e-8
    );

    // The gamma kernel on the same moments has no closed form to recover:
    // sigma is the value the method converges to, compared to 1e-8 to catch
    // a change of the search for sigma, and the five moments are preserved.
    testEQMOM
    (
        quadratureProperties,
        "gamma",
        lognormalMoments,
        supportType::RPlus,
        0.4379509305189075,
        5,
        1.0e-8
    );

    // Exact moments of a beta distribution of shape a = 2 and b = 3 on
    // [0, 1]. Two beta kernels reproduce its five moments exactly, with
    // sigma = 1/(a + b + 1) = 1/6: sigma and the moments to 1e-12.
    const scalarList betaMoments
    ({
        1.0,
        0.4,
        0.2,
        0.11428571428571428,
        0.07142857142857142
    });

    testEQMOM
    (
        quadratureProperties,
        "beta",
        betaMoments,
        supportType::ZeroOne,
        1.0/6.0,
        5,
        1.0e-12
    );

    // With sigma = 1/6 a kernel at xi is the beta distribution of shape
    // xi/sigma and (1 - xi)/sigma, so the five moments are those of two
    // kernels, of weights 3/5 and 2/5 at 1/3 and 1/2, exactly
    testPrimaryNodes
    (
        quadratureProperties,
        "beta",
        betaMoments,
        supportType::ZeroOne,
        scalarList({0.6, 0.4}),
        scalarList({1.0/3.0, 0.5}),
        1.0e-10
    );

    // Moments of a Dirac delta at exp(1/2), m_k = exp(k/2), to eleven
    // significant digits
    const scalarList diracMoments
    ({
        1.0, 1.6487212707, 2.7182818285, 4.4816890703, 7.3890560989
    });

    testDiracDelta
    (
        quadratureProperties,
        "lognormal",
        diracMoments,
        supportType::RPlus
    );

    testDiracDelta
    (
        quadratureProperties,
        "gamma",
        diracMoments,
        supportType::RPlus
    );

    Info<< "\nEnd\n" << endl;

    return 0;
}


// ************************************************************************* //
