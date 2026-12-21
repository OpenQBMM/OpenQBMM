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
    This file is part of OpenFOAM.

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

#include "basicFieldMomentInversion.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(basicFieldMomentInversion, 0);

    addToRunTimeSelectionTable
    (
        fieldMomentInversion,
        basicFieldMomentInversion,
        dictionary
    );
}

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::basicFieldMomentInversion::basicFieldMomentInversion
(
    const dictionary& dict,
    const fvMesh& mesh,
    const labelListList& momentOrders,
    const labelListList& nodeIndexes,
    const labelList& velocityIndexes
)
:
    fieldMomentInversion
    (
        dict,
        mesh,
        momentOrders,
        nodeIndexes,
        velocityIndexes
    ),
    smallAbscissa_(dict.lookupOrDefault<scalar>("smallAbscissa", SMALL)),
    nAdditionalQuadraturePoints_(0),
    momentsToInvert_(nullptr),
    momentInverter_
    (
        univariateMomentInversion::New
        (
            dict.subDict("basicMomentInversion"), 
            nodeIndexes.size()
        )
    )
{
    // The quadrature decides how much room the moment set has to reserve for
    // the coefficients of the recurrence relationship, and for the zeta_k, of
    // the nodes it builds beyond the ones a Gauss quadrature would.
    //
    // Note: this must be asked of the inverter this object owns, and the
    // answer must not be cached across objects. More than one
    // basicFieldMomentInversion is built per run - quadratureApproximation
    // builds one from the top-level dictionary, and firstOrderKinetic builds
    // another from the momentAdvection sub-dictionary - and each of them can
    // select a different quadrature.
    nAdditionalQuadraturePoints_ =
        momentInverter_().nAdditionalQuadraturePoints(momentOrders.size());

    // The abscissae a quadrature fixes a node at belong to that quadrature,
    // and are read from its own dictionary: an entry here would be ignored,
    // and the quadrature would fix its nodes at its defaults.
    for (const word& key : {word("minKnownAbscissa"), word("maxKnownAbscissa")})
    {
        if (dict.found(key))
        {
            FatalIOErrorInFunction(dict)
                << key << " is read by the quadrature that uses it, not by "
                << "the field moment inversion." << nl
                << "    Move it into basicMomentInversion, beside "
                << "univariateMomentInversion." << nl
                << exit(FatalIOError);
        }
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::basicFieldMomentInversion::~basicFieldMomentInversion()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

Foam::univariateMomentSet& Foam::basicFieldMomentInversion::localMomentSet
(
    const volScalarMomentFieldSet& moments
)
{
    if (!momentsToInvert_)
    {
        momentsToInvert_.reset
        (
            new univariateMomentSet
            (
                moments.size(),
                moments.supports()[0],
                smallM0(),
                smallZeta(),
                scalar(0),                  // Initial value
                nAdditionalQuadraturePoints_
            )
        );
    }
    else if
    (
        momentsToInvert_().nMoments() != moments.size()
     || momentsToInvert_().support() != moments.supports()[0]
    )
    {
        FatalErrorInFunction
            << "The moment field set is inconsistent with the moment set "
            << "used to invert it." << nl
            << "    Number of moments: " << moments.size()
            << ", expected " << momentsToInvert_().nMoments() << nl
            << "    Support: " << supportTypeToWord(moments.supports()[0])
            << ", expected "
            << supportTypeToWord(momentsToInvert_().support()) << nl
            << exit(FatalError);
    }

    return momentsToInvert_();
}


bool Foam::basicFieldMomentInversion::keepsWeight
(
    const scalar abscissa,
    const supportType support
) const
{
    // A node driven down to nothing is given no weight, so that the
    // zero-order moment stays consistent where a growth rate is negative.
    // That is a property of a size. On [0, 1] a node at zero is a population
    // like any other, the pure second stream of a mixture fraction, and
    // dropping it would take the zero-order moment of a mixing case below
    // one.
    return support != supportType::RPlus || abscissa > smallAbscissa_;
}


void Foam::basicFieldMomentInversion::invert
(
    const volScalarMomentFieldSet& moments,
    mappedPtrList<volScalarNode>& nodes
)
{
    const volScalarField& m0(moments(0));

    checkSmallM0(m0);

    label nBeyondCells = 0;
    label firstBeyondCell = -1;
    scalar worstExcess = 0;

    forAll(m0, celli)
    {
        invertLocalMoments(moments, nodes, celli);

        // Moments that no distribution has are inverted as far as they go,
        // which is the measure of the ones below the first that is not:
        // the cells are counted and reported, rather than passed over in
        // silence or made fatal, since transport and the source terms
        // produce them in a cell that is emptying or filling
        if (momentInverter_().boundaryBeyond())
        {
            if (nBeyondCells == 0)
            {
                firstBeyondCell = celli;
            }

            nBeyondCells++;

            worstExcess = max(worstExcess, momentInverter_().boundaryExcess());
        }
    }

    // A warning is written by the master alone, so the count is that of
    // the whole mesh and not of the part of it the master holds. The first
    // cell is said where there is one mesh, its index meaning nothing
    // across processors.
    const label nBeyondLocal = nBeyondCells;

    reduce(nBeyondCells, sumOp<label>());
    reduce(worstExcess, maxOp<scalar>());

    if (nBeyondCells > 0)
    {
        WarningInFunction
            << "In " << nBeyondCells << " of the "
            << returnReduce(m0.size(), sumOp<label>()) << " cells "
            << "of the mesh the moments are those of no distribution," << nl
            << "    and the quadrature of those cells reproduces only the "
            << "moments below the one that is not." << nl
            << "    A moment, over the one of order zero, is outside the "
            << "interval the ones below it allow by " << worstExcess << nl
            << "    at the worst, against the tolerance "
            << momentInverter_().boundaryTolerance() << "." << nl;

        if (!Pstream::parRun() && nBeyondLocal > 0)
        {
            Info<< "    First of them: cell " << firstBeyondCell
                << ", of zero-order moment " << m0[firstBeyondCell] << nl;
        }

        Info<< endl;
    }

    invertBoundaryMoments(moments, nodes);
}

void Foam::basicFieldMomentInversion::invertBoundaryMoments
(
    const volScalarMomentFieldSet& moments,
    mappedPtrList<volScalarNode>& nodes
)
{
    // The patches that bound the domain invert their moments. A coupled
    // patch evaluates the nodes by its coupling: a processor patch takes
    // those of the cell across, as an internal face does, where the
    // inversion of the moments that cell rebuilt from its nodes need not
    // return them; a cyclic one interpolates them.
    const volScalarField::Boundary& bf = moments[0].boundaryField();

    forAll(bf, patchi)
    {
        const fvPatchScalarField& m0Patch = bf[patchi];

        if (m0Patch.coupled())
        {
            continue;
        }

        univariateMomentSet& momentsToInvert(localMomentSet(moments));

        forAll(m0Patch, facei)
        {
            // Copying moments from a face
            forAll(momentsToInvert, momenti)
            {
                momentsToInvert[momenti]
                        = moments[momenti].boundaryField()[patchi][facei];
            }

            // Find quadrature
            momentInverter_().invert(momentsToInvert);

            label maxNodes = nodes.size();
            label actualNodes = momentInverter_().nNodes();

            // A node the list does not hold would be lost with its weight
            if (actualNodes > maxNodes)
            {
                FatalErrorInFunction
                    << "The inversion returned " << actualNodes
                    << " nodes, more than the " << maxNodes
                    << " the quadrature holds, on face " << facei
                    << " of patch " << m0Patch.patch().name() << nl
                    << "    Moment set: " << momentsToInvert
                    << abort(FatalError);
            }

            // Copy quadrature data to boundary face
            for (label nodei = 0; nodei < maxNodes; nodei++)
            {
                volScalarNode& node = nodes[nodei];

                volScalarField::Boundary& weightBf
                        = node.weight().boundaryFieldRef();

                volScalarField::Boundary& abscissaBf
                        = node.abscissae()[0].boundaryFieldRef();

                if (nodei < actualNodes)
                {
                    scalar abscissaNodei = momentInverter_().abscissae()[nodei];

                    if (keepsWeight(abscissaNodei, moments.supports()[0]))
                    {
                        weightBf[patchi][facei]
                                = momentInverter_().weights()[nodei];

                        abscissaBf[patchi][facei] = abscissaNodei;
                    }
                    else
                    {
                        weightBf[patchi][facei] = 0.0;
                        abscissaBf[patchi][facei] = 0.0;
                    }
                }
                else
                {
                    weightBf[patchi][facei] = 0.0;
                    abscissaBf[patchi][facei] = 0.0;
                }
            }
        }
    }

    forAll(nodes, nodei)
    {
        nodes[nodei].weight().boundaryFieldRef().evaluateCoupled<void>();
        nodes[nodei].abscissae()[0].boundaryFieldRef().evaluateCoupled<void>();
    }
}

bool Foam::basicFieldMomentInversion::invertLocalMoments
(
    const volScalarMomentFieldSet& moments,
    mappedPtrList<volScalarNode>& nodes,
    const label celli,
    const bool fatalErrorOnFailedRealizabilityTest
)
{
    univariateMomentSet& momentsToInvert(localMomentSet(moments));

    // Copying moments from cell
    forAll(momentsToInvert, momenti)
    {
        momentsToInvert[momenti] = moments[momenti][celli];
    }

    if (!fatalErrorOnFailedRealizabilityTest)
    {
        if (!momentsToInvert.isRealizable(fatalErrorOnFailedRealizabilityTest))
        {
            return false;
        }
    }

    // Find quadrature
    momentInverter_().invert(momentsToInvert);

    label maxNodes = nodes.size();
    label actualNodes = momentInverter_().nNodes();

    // A node the list does not hold would be lost with its weight
    if (actualNodes > maxNodes)
    {
        FatalErrorInFunction
            << "The inversion returned " << actualNodes
            << " nodes, more than the " << maxNodes
            << " the quadrature holds, in cell " << celli << nl
            << "    Moment set: " << momentsToInvert
            << abort(FatalError);
    }

    // Recovering quadrature
    const scalarList& weights(momentInverter_().weights());
    const scalarList& abscissae(momentInverter_().abscissae());

    for (label nodei = 0; nodei < maxNodes; nodei++)
    {
        volScalarNode& node(nodes[nodei]);

        if (nodei < actualNodes)
        {
            if (keepsWeight(abscissae[nodei], moments.supports()[0]))
            {
                node.weight()[celli] = weights[nodei];
                node.abscissae()[0][celli] = abscissae[nodei];
            }
            else
            {
                node.weight()[celli] = 0.0;
                node.abscissae()[0][celli] = 0.0;
            }
        }
        else
        {
            node.weight()[celli] = 0.0;
            node.abscissae()[0][celli] = 0.0;
        }
    }

    return true;
}

void Foam::basicFieldMomentInversion::invert
(
    const volVelocityMomentFieldSet& moments,
    mappedPtrList<volVelocityNode>& nodes
)
{
    NotImplemented;
}

void Foam::basicFieldMomentInversion::invertBoundaryMoments
(
    const volVelocityMomentFieldSet& moments,
    mappedPtrList<volVelocityNode>& nodes
)
{
    NotImplemented;
}

bool Foam::basicFieldMomentInversion::invertLocalMoments
(
    const volVelocityMomentFieldSet& moments,
    mappedPtrList<volVelocityNode>& nodes,
    const label celli,
    const bool fatalErrorOnFailedRealizabilityTest
)
{
    NotImplemented;

    return true;
}

Foam::scalar Foam::basicFieldMomentInversion::smallM0() const
{
    return momentInverter_().smallM0();
}

Foam::scalar Foam::basicFieldMomentInversion::smallZeta() const
{
    return momentInverter_().smallZeta();
}

// ************************************************************************* //
