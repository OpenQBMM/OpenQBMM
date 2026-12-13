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

#include "breakupKernel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
    defineTypeNameAndDebug(breakupKernel, 0);

    defineRunTimeSelectionTable(breakupKernel, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::breakupKernel::breakupKernel
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    dict_(dict),
    mesh_(mesh),
    Cb_
    (
        dict.lookupOrDefault
        (
            "Cb",
            dimensionedScalar("one", inv(dimTime), 1.0)
        )
    ),
    daughterDistribution_
    (
        Foam::populationBalanceSubModels::daughterDistribution::New
        (
            dict.subDict("daughterDistribution"),
            mesh
        )
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::breakupKernel::~breakupKernel()
{}


Foam::scalar
Foam::populationBalanceSubModels::breakupKernel::nodeSource
(
    const scalar& abscissa,
    const scalar& d,
    const label celli,
    const label momentOrder
) const
{
    return
         daughterDistribution_->cellMD(momentOrder, abscissa, d, celli)
       - pow(abscissa, momentOrder);
}


Foam::scalar
Foam::populationBalanceSubModels::breakupKernel::massNodeSource
(
    const scalar& abscissa,
    const scalar& d,
    const label celli,
    const label momentOrder
) const
{
    return
        daughterDistribution_->cellMDMass(momentOrder, abscissa, d, celli)
      - pow(abscissa, momentOrder);
}


Foam::scalar
Foam::populationBalanceSubModels::breakupKernel::breakupSource
(
    const labelList& momentOrder,
    const label celli,
    const scalarQuadratureApproximation& quadrature
)
{
    scalar bSource = 0.0;

    const PtrList<volScalarNode>& nodes = quadrature.nodes();
    bool lengthBased = nodes[0].lengthBased();
    label sizeIndex = nodes[0].sizeIndex();

    if (sizeIndex == -1)
    {
        return bSource;
    }

    // The share of a particle in the moment, c x^(k + q) (quadratureNode),
    // whose c cancels against that of n c, the weight over x^q
    const label sizeOrder = momentOrder[sizeIndex] + nodes[0].shareOrder();

    const labelList& scalarIndexes = nodes[0].scalarIndexes();

    forAll(nodes, nodei)
    {
        const volScalarNode &node = nodes[nodei];

        scalar bAbscissa =
            max(node.abscissae()[sizeIndex][celli], scalar(0));

        const scalar d = node.d(celli, bAbscissa);

        scalar bSourcei = 0.0;

        if (lengthBased)
        {
            bSourcei = nodeSource(bAbscissa, d, celli, sizeOrder);
        }
        else
        {
            bSourcei = massNodeSource(bAbscissa, d, celli, sizeOrder);
        }

        bSourcei *=
            node.weight()[celli]
           *nodeKb
            (
                bAbscissa,
                d,
                node.hasDensity() ? node.rho(celli) : scalar(0),
                celli
            );

        bSourcei /= node.shareSize(bAbscissa);

        forAll(scalarIndexes, nodei)
        {
            if (scalarIndexes[nodei] != sizeIndex)
            {
                bSourcei *=
                    pow(node.abscissae()[nodei][celli],
                        momentOrder[scalarIndexes[nodei]]);
            }
        }

        bSource += bSourcei;
    }

    return bSource;
}

Foam::scalar
Foam::populationBalanceSubModels::breakupKernel::breakupSource
(
    const labelList& momentOrder,
    const label celli,
    const velocityQuadratureApproximation& quadrature
)
{
    scalar bSource = 0.0;

    const mappedPtrList<volVelocityNode>& nodes = quadrature.nodes();
    bool lengthBased = nodes[0].lengthBased();
    label sizeIndex = nodes[0].sizeIndex();

    if (sizeIndex == -1)
    {
        return bSource;
    }

    // The share of a particle in the moment, c x^(k + q) (quadratureNode),
    // whose c cancels against that of n c, the weight over x^q
    const label sizeOrder = momentOrder[sizeIndex] + nodes[0].shareOrder();

    label nSizes = quadrature.nNodes()[sizeIndex];
    const labelList& scalarIndexes = nodes[0].scalarIndexes();
    const labelList& velocityIndexes = nodes[0].velocityIndexes();

    scalarList bSources(nSizes, Zero);

    for (label sizei = 0; sizei < nSizes; sizei++)
    {
        const volVelocityNode &node = nodes(sizei);

        scalar bAbscissa =
            max(node.abscissae()[sizeIndex][celli], scalar(0));

        const scalar d = node.d(celli, bAbscissa);

        if (lengthBased)
        {
            bSources[sizei] = nodeSource(bAbscissa, d, celli, sizeOrder);
        }
        else
        {
            bSources[sizei] = massNodeSource(bAbscissa, d, celli, sizeOrder);
        }

        bSources[sizei] *=
            nodeKb
            (
                bAbscissa,
                d,
                node.hasDensity() ? node.rho(celli) : scalar(0),
                celli
            );

        bSources[sizei] /= node.shareSize(bAbscissa);
    }

    forAll(nodes, nodei)
    {
        const volVelocityNode &node = nodes[nodei];
        label sizei = quadrature.nodeIndexes()[nodei][sizeIndex];

        scalar bSourcei = node.weight()[celli] * bSources[sizei];

        forAll(scalarIndexes, nodei)
        {
            if (scalarIndexes[nodei] != sizeIndex)
            {
                bSourcei *=
                    pow(node.abscissae()[nodei][celli],
                        momentOrder[scalarIndexes[nodei]]);
            }
        }

        forAll(velocityIndexes, cmpt)
        {
            bSourcei *=
                pow(node.velocityAbscissae()[celli][cmpt],
                    momentOrder[velocityIndexes[cmpt]]);
        }

        bSource += bSourcei;
    }

    return bSource;
}

// ************************************************************************* //
