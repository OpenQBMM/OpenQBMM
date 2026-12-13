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

#include "aggregationKernel.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
    defineTypeNameAndDebug(aggregationKernel, 0);

    defineRunTimeSelectionTable(aggregationKernel, dictionary);
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernel::aggregationKernel
(
    const dictionary& dict,
    const fvMesh& mesh
)
:
    dict_(dict),
    mesh_(mesh),
    Ca_
    (
        dict.lookupOrDefault
        (
            "Ca",
            dimensionedScalar("one", inv(dimTime), 1.0)
        )
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::populationBalanceSubModels::aggregationKernel::~aggregationKernel()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar
Foam::populationBalanceSubModels::aggregationKernel::nodeSource
(
    const scalar& abscissa1,
    const scalar& abscissa2,
    const label momentOrder
) const
{
    return
        0.5
       *pow // Birth
        (
            pow3(abscissa1) + pow3(abscissa2),
            momentOrder/3.0
        )
      - pow(abscissa1, momentOrder);
}


Foam::scalar
Foam::populationBalanceSubModels::aggregationKernel::massNodeSource
(
    const scalar& abscissa1,
    const scalar& abscissa2,
    const label momentOrder
) const
{
    return
        0.5
       *pow // Birth
        (
            abscissa1 + abscissa2,
            momentOrder
        )
      - pow(abscissa1, momentOrder);
}


Foam::scalar
Foam::populationBalanceSubModels::aggregationKernel::aggregationSource
(
    const labelList& momentOrder,
    const label celli,
    const scalarQuadratureApproximation& quadrature,
    const label environment
)
{
    scalar aSource = 0.0;

    const PtrList<volScalarNode>& nodes = quadrature.nodes();
    bool lengthBased = nodes[0].lengthBased();
    label sizeIndex = nodes[0].sizeIndex();

    if (sizeIndex == -1)
    {
        return aSource;
    }

    // The share of a particle in the moment, c x^(k + q) (quadratureNode)
    const label sizeOrder = momentOrder[sizeIndex] + nodes[0].shareOrder();

    const labelList& scalarIndexes = nodes[0].scalarIndexes();

    // A scalar quadrature carries the size alone: the particle a pair makes
    // has the mean of the scalars of the two over their masses, which only
    // the source of the quadratures with velocities computes
    forAll(scalarIndexes, cmpt)
    {
        if
        (
            scalarIndexes[cmpt] != sizeIndex
         && momentOrder[scalarIndexes[cmpt]] > 0
        )
        {
            FatalErrorInFunction
                << "The aggregation of a scalar quadrature is of its size "
                << "alone: the moment of orders " << momentOrder
                << " carries another scalar, which only the quadratures "
                << "with velocities mix when particles aggregate."
                << abort(FatalError);
        }
    }

    // A node of no number density or of no size holds no particles and
    // takes no part in a pair: an empty node, of zero weight and abscissa,
    // and a size clipped to zero. A kernel singular at zero size, as the
    // Brownian one, is so evaluated on particles alone
    const label nNodes = nodes.size();

    scalarList x(nNodes);
    scalarList n(nNodes);
    scalarList d(nNodes);

    forAll(nodes, nodei)
    {
        const volScalarNode& node = nodes[nodei];

        // Remove small negative values in abscissae
        x[nodei] = max(node.abscissae()[sizeIndex][celli], scalar(0));
        n[nodei] = node.numberDensity(celli, node.weight()[celli], x[nodei]);
        d[nodei] = node.d(celli, x[nodei]);
    }

    forAll(nodes, node1i)
    {
        if (n[node1i] <= 0 || d[node1i] <= 0)
        {
            continue;
        }

        const PtrList<volScalarField>& pAbscissae1 =
            nodes[node1i].abscissae();

        scalar aSourcei = 0.0;

        forAll(nodes, node2i)
        {
            if (n[node2i] <= 0 || d[node2i] <= 0)
            {
                continue;
            }

            scalar aSrc = 0.0;

            if (lengthBased)
            {
                aSrc = nodeSource(x[node1i], x[node2i], sizeOrder);
            }
            else
            {
                aSrc = massNodeSource(x[node1i], x[node2i], sizeOrder);
            }

            aSrc *=
                n[node1i]*n[node2i]
               *Ka(d[node1i], d[node2i], Zero, celli, environment);

            aSourcei += aSrc;
        }

        forAll(scalarIndexes, cmpt)
        {
            if (scalarIndexes[cmpt] != sizeIndex)
            {
                aSourcei *=
                    pow(pAbscissae1[cmpt][celli],
                        momentOrder[scalarIndexes[cmpt]]);
            }
        }

        aSource += aSourcei;
    }

    return nodes[0].shareCoefficient(celli)*aSource;
}

Foam::scalar
Foam::populationBalanceSubModels::aggregationKernel::aggregationSource
(
    const labelList& momentOrder,
    const label celli,
    const velocityQuadratureApproximation& quadrature,
    const label environment
)
{
    scalar aSource = 0.0;

    const mappedPtrList<volVelocityNode>& nodes = quadrature.nodes();
    bool lengthBased = nodes[0].lengthBased();
    label sizeIndex = nodes[0].sizeIndex();

    if (sizeIndex == -1)
    {
        return aSource;
    }

    // The share of a particle in the moment, c x^(k + q) (quadratureNode)
    const label sizeOrder = momentOrder[sizeIndex] + nodes[0].shareOrder();

    const labelList& scalarIndexes = nodes[0].scalarIndexes();
    const labelList& velocityIndexes = nodes[0].velocityIndexes();

    // The coordinates the moment carries besides the size, the abscissae
    // of the scalars and the components of the velocity with an order
    // above zero, and their orders
    DynamicList<label> scalarCmpts(scalarIndexes.size());
    DynamicList<label> velocityCmpts(velocityIndexes.size());
    DynamicList<label> orders(scalarIndexes.size() + velocityIndexes.size());

    forAll(scalarIndexes, cmpt)
    {
        const label order = momentOrder[scalarIndexes[cmpt]];

        if (scalarIndexes[cmpt] != sizeIndex && order > 0)
        {
            scalarCmpts.append(cmpt);
            orders.append(order);
        }
    }

    forAll(velocityIndexes, cmpt)
    {
        const label order = momentOrder[velocityIndexes[cmpt]];

        if (order > 0)
        {
            velocityCmpts.append(cmpt);
            orders.append(order);
        }
    }

    const label nValues = orders.size();

    auto integerPow = [](const scalar s, const label e)
    {
        scalar p = 1;

        for (label i = 0; i < e; i++)
        {
            p *= s;
        }

        return p;
    };

    // The data of every node, gathered once: its size, its mass (the cube
    // of a length, the particles sharing a density), its number density,
    // diameter and velocity, the values of the coordinates the moment
    // carries, and their product raised to the orders of the moment, which
    // the death of the node takes
    const label nNodes = nodes.size();

    scalarList x(nNodes);
    scalarList mass(nNodes);
    scalarList n(nNodes);
    scalarList d(nNodes);
    List<vector> U(nNodes);
    scalarList values(nNodes*nValues);
    scalarList own(nNodes);

    forAll(nodes, nodei)
    {
        const volVelocityNode& node = nodes[nodei];

        x[nodei] = max(node.abscissae()[sizeIndex][celli], scalar(0));
        mass[nodei] = lengthBased ? pow3(x[nodei]) : x[nodei];
        n[nodei] = node.numberDensity(celli, node.weight()[celli], x[nodei]);
        d[nodei] = node.d(celli, x[nodei]);
        U[nodei] = node.velocityAbscissae()[celli];

        label vi = nodei*nValues;

        forAll(scalarCmpts, i)
        {
            values[vi++] = node.abscissae()[scalarCmpts[i]][celli];
        }

        forAll(velocityCmpts, i)
        {
            values[vi++] = U[nodei][velocityCmpts[i]];
        }

        own[nodei] = 1;

        for (label vj = 0; vj < nValues; vj++)
        {
            own[nodei] *= integerPow(values[nodei*nValues + vj], orders[vj]);
        }
    }

    // A node of no number density or of no size holds no particles and
    // takes no part in a pair, as in the source of a scalar quadrature
    boolList active(nNodes);

    forAll(active, nodei)
    {
        active[nodei] = n[nodei] > 0 && d[nodei] > 0;
    }

    // A kernel of the size alone is evaluated once per pair of distinct
    // diameters: the nodes of a size in a conditioned quadrature share
    // theirs
    labelList diameterIndex(nNodes, -1);
    DynamicList<scalar> diameters;
    scalarList sizeKernel;

    if (pureSize())
    {
        forAll(d, nodei)
        {
            if (!active[nodei])
            {
                continue;
            }

            diameterIndex[nodei] = diameters.find(d[nodei]);

            if (diameterIndex[nodei] < 0)
            {
                diameterIndex[nodei] = diameters.size();
                diameters.append(d[nodei]);
            }
        }

        const label nDiameters = diameters.size();
        sizeKernel.setSize(nDiameters*nDiameters);

        for (label i = 0; i < nDiameters; i++)
        {
            for (label j = 0; j < nDiameters; j++)
            {
                sizeKernel[i*nDiameters + j] =
                    Ka(diameters[i], diameters[j], Zero, celli, environment);
            }
        }
    }

    auto rate = [&](const label node1i, const label node2i)
    {
        const scalar K =
            pureSize()
          ? sizeKernel
            [
                diameterIndex[node1i]*diameters.size()
              + diameterIndex[node2i]
            ]
          : Ka
            (
                d[node1i],
                d[node2i],
                U[node1i] - U[node2i],
                celli,
                environment
            );

        return n[node1i]*n[node2i]*K;
    };

    // The size moment of the particle two sizes make
    const bool cubeOrder = sizeOrder % 3 == 0;

    auto birth = [&](const label node1i, const label node2i)
    {
        if (!lengthBased)
        {
            return integerPow(x[node1i] + x[node2i], sizeOrder);
        }

        const scalar m = mass[node1i] + mass[node2i];

        return
            cubeOrder
          ? integerPow(m, sizeOrder/3)
          : pow(m, sizeOrder/3.0);
    };

    // The pairs of nodes, each once. The particle born of a pair has the
    // mass of the two and the mass-weighted mean of their other
    // coordinates; its birth rate is (r_ij + r_ji)/2, halved for i = j.
    // The death of a node is the sum of its rates with every node, and
    // takes its own coordinates
    for (label node1i = 0; node1i < nNodes; node1i++)
    {
        if (!active[node1i])
        {
            continue;
        }

        scalar deathRate = 0;

        for (label node2i = 0; node2i < nNodes; node2i++)
        {
            if (!active[node2i])
            {
                continue;
            }

            const scalar rate12 = rate(node1i, node2i);

            deathRate += rate12;

            if (node2i < node1i)
            {
                continue;
            }

            scalar pairRate = 0.5*rate12;

            if (node2i != node1i)
            {
                pairRate = 0.5*(rate12 + rate(node2i, node1i));
            }

            scalar merged = 1;

            if (nValues > 0)
            {
                const scalar m = mass[node1i] + mass[node2i];
                const scalar f1 = m > VSMALL ? mass[node1i]/m : 0.5;
                const scalar f2 = 1 - f1;

                for (label vi = 0; vi < nValues; vi++)
                {
                    merged *=
                        integerPow
                        (
                            f1*values[node1i*nValues + vi]
                          + f2*values[node2i*nValues + vi],
                            orders[vi]
                        );
                }
            }

            aSource += pairRate*birth(node1i, node2i)*merged;
        }

        aSource -= deathRate*integerPow(x[node1i], sizeOrder)*own[node1i];
    }

    return nodes[0].shareCoefficient(celli)*aSource;
}

// ************************************************************************* //
