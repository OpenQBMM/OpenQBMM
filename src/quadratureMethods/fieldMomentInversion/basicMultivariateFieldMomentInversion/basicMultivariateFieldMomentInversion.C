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

#include "basicMultivariateFieldMomentInversion.H"

#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
    defineTypeNameAndDebug(basicMultivariateFieldMomentInversion, 0);

    addToRunTimeSelectionTable
    (
        fieldMomentInversion,
        basicMultivariateFieldMomentInversion,
        dictionary
    );
}

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace Foam
{

//- Set the velocity of a node in a cell; a scalar node has none
static void setVelocity
(
    volVelocityNode& node,
    const label celli,
    const vector& U
)
{
    node.velocityAbscissae()[celli] = U;
}


static void setVelocity(volScalarNode&, const label, const vector&)
{}


//- Set the velocity of a node on a face of a patch
static void setVelocity
(
    volVelocityNode& node,
    const label patchi,
    const label facei,
    const vector& U
)
{
    node.velocityAbscissae().boundaryFieldRef()[patchi][facei] = U;
}


static void setVelocity
(
    volScalarNode&,
    const label,
    const label,
    const vector&
)
{}


//- Evaluate the velocity of a node on the coupled patches
static void evaluateCoupledVelocity(volVelocityNode& node)
{
    node.velocityAbscissae().boundaryFieldRef().evaluateCoupled<void>();
}


static void evaluateCoupledVelocity(volScalarNode&)
{}

} // End namespace Foam


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::basicMultivariateFieldMomentInversion::
basicMultivariateFieldMomentInversion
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
    momentsToInvert_(nullptr),
    velocityIndexes_(velocityIndexes),
    momentInverter_
    (
        multivariateMomentInversion::New
        (
            multivariateInversionDict(dict),
            momentOrders,
            nodeIndexes,
            velocityIndexes
        )
    )
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::basicMultivariateFieldMomentInversion::
~basicMultivariateFieldMomentInversion()
{}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

template<class momentFieldSetType>
Foam::multivariateMomentSet&
Foam::basicMultivariateFieldMomentInversion::localMomentSet
(
    const momentFieldSetType& moments
)
{
    if (!momentsToInvert_)
    {
        momentsToInvert_.reset
        (
            new multivariateMomentSet
            (
                moments.size(),
                momentOrders_,
                moments.supports(),
                momentInverter_().smallM0(),
                momentInverter_().smallZeta()
            )
        );
    }
    else if (momentsToInvert_().nMoments() != moments.size())
    {
        FatalErrorInFunction
            << "The moment field set is inconsistent with the moment set "
            << "used to invert it." << nl
            << "    Number of moments: " << moments.size()
            << ", expected " << momentsToInvert_().nMoments() << nl
            << exit(FatalError);
    }

    return momentsToInvert_();
}


void Foam::basicMultivariateFieldMomentInversion::checkScalarCoordinates() const
{
    if (velocityIndexes_.size() && velocityIndexes_[0] >= 0)
    {
        FatalErrorInFunction
            << "Coordinate " << velocityIndexes_[0] << " of a set of scalar "
            << "coordinates has the dimensions of a velocity." << nl
            << "    A velocity is a coordinate of a velocity quadrature "
            << "alone." << nl
            << exit(FatalError);
    }
}


template<class momentFieldSetType, class nodeType>
void Foam::basicMultivariateFieldMomentInversion::invertCells
(
    const momentFieldSetType& moments,
    mappedPtrList<nodeType>& nodes
)
{
    const volScalarField& m0(moments(0));

    checkSmallM0(m0);

    label nFailedCells = 0;
    label firstFailedCell = -1;
    label nClippedCells = 0;
    label nBeyondCells = 0;
    label firstBeyondCell = -1;
    scalar worstExcess = 0;

    // The first moment of the size, where the set has one (the first
    // coordinate that is not a velocity): what the nodes of a cell carry
    // of it against what its moments hold, summed over the volumes of the
    // cells. A cell the nodes carry none of it in is one whose set was
    // degenerate, at the origin within smallZeta, or could not be inverted
    // and was emptied: its mass, where the size is a mass, and all that is
    // conditioned on it, is lost there, and the loss is reported.
    label sizeIndex = -1;
    const volScalarField* sizeMomentPtr = nullptr;

    if (momentOrders_.size())
    {
        const label nDims = momentOrders_[0].size();

        for (label dimi = 0; dimi < nDims && sizeIndex < 0; dimi++)
        {
            if (!velocityIndexes_.found(dimi))
            {
                sizeIndex = dimi;
            }
        }

        if (sizeIndex >= 0)
        {
            labelList order(nDims, 0);
            order[sizeIndex] = 1;

            if (moments.found(order))
            {
                sizeMomentPtr = &moments(order);
            }
        }
    }

    label nEmptiedCells = 0;
    scalar lostSizeMoment = 0;
    scalar heldSizeMoment = 0;

    forAll(m0, celli)
    {
        const bool inverted = invertCell(moments, nodes, celli, true);

        if (sizeMomentPtr)
        {
            const scalar held = (*sizeMomentPtr)[celli];

            scalar carried = 0;

            forAll(nodes, nodei)
            {
                const nodeType& node = nodes[nodei];

                carried +=
                    node.weight()[celli]*node.abscissae()[sizeIndex][celli];
            }

            const scalar V = mesh_.V()[celli];

            heldSizeMoment += held*V;

            if (mag(held - carried) > 1e-12*mag(held) && held != 0)
            {
                nEmptiedCells++;
                lostSizeMoment += (held - carried)*V;
            }
        }

        if (!inverted)
        {
            if (nFailedCells == 0)
            {
                firstFailedCell = celli;
            }

            nFailedCells++;
        }
        else
        {
            if (momentInverter_().nClipped() > 0)
            {
                nClippedCells++;
            }

            if (momentInverter_().beyondMomentSpace())
            {
                if (nBeyondCells == 0)
                {
                    firstBeyondCell = celli;
                }

                nBeyondCells++;

                worstExcess =
                    max(worstExcess, momentInverter_().momentSpaceExcess());
            }
        }
    }

    // A warning is written by the master alone, so the counts are those of
    // the whole mesh and not of the part of it the master holds. The first
    // cell is said where there is one mesh, its index meaning nothing
    // across processors.
    const bool oneMesh = !Pstream::parRun();
    const label nCells = returnReduce(m0.size(), sumOp<label>());

    reduce(nBeyondCells, sumOp<label>());
    reduce(worstExcess, maxOp<scalar>());
    reduce(nClippedCells, sumOp<label>());
    reduce(nFailedCells, sumOp<label>());
    reduce(nEmptiedCells, sumOp<label>());
    reduce(lostSizeMoment, sumOp<scalar>());
    reduce(heldSizeMoment, sumOp<scalar>());

    // Said where the loss is above the round-off of the moments over the
    // mesh: a cell of residues the inversion empties holds 1e-16 of the
    // mesh and less, and is no loss
    if (nEmptiedCells > 0 && mag(lostSizeMoment) > 1e-12*mag(heldSizeMoment))
    {
        Info<< "The nodes of " << nEmptiedCells << " of the " << nCells
            << " cells of the mesh do not carry the first moment of the "
            << "size their moments hold: " << lostSizeMoment << " of "
            << heldSizeMoment << " over the mesh is lost in them" << nl
            << endl;
    }

    if (nBeyondCells > 0)
    {
        WarningInFunction
            << "Moments outside the moment space in " << nBeyondCells
            << " of " << nCells << " cells, reproduced below the first "
            << "outside it" << nl
            << "    largest excess = " << worstExcess << nl;

        if (oneMesh)
        {
            Info<< "    First of them: cell " << firstBeyondCell << nl;
        }

        Info<< endl;
    }

    if (nClippedCells > 0)
    {
        WarningInFunction
            << "In " << nClippedCells << " of the " << nCells << " cells "
            << "of the mesh a conditioned value fell outside its support "
            << "and was clipped to it." << nl
            << endl;
    }

    if (nFailedCells > 0)
    {
        WarningInFunction
            << "The moments of " << nFailedCells << " of the " << nCells
            << " cells of the mesh could not be inverted, and the "
            << "quadrature of those cells was set to zero." << nl;

        if (oneMesh)
        {
            Info<< "    First of them: cell " << firstFailedCell
                << ", of zero-order moment " << m0[firstFailedCell] << nl;
        }

        Info<< endl;
    }

    invertPatches(moments, nodes);
}


template<class momentFieldSetType, class nodeType>
void Foam::basicMultivariateFieldMomentInversion::invertPatches
(
    const momentFieldSetType& moments,
    mappedPtrList<nodeType>& nodes
)
{
    // The patches that bound the domain invert their moments. A coupled
    // patch evaluates the nodes by its coupling: a processor patch takes
    // those of the cell across, as an internal face does, where the
    // inversion of the moments that cell rebuilt from its nodes need not
    // return them; a cyclic one interpolates them.
    const volScalarField::Boundary& bf = moments[0].boundaryField();

    multivariateMomentSet& momentsToInvert(localMomentSet(moments));

    label nFailedFaces = 0;
    label firstFailedPatch = -1;
    label firstFailedFace = -1;

    forAll(bf, patchi)
    {
        const fvPatchScalarField& m0Patch = bf[patchi];

        if (m0Patch.coupled())
        {
            continue;
        }

        forAll(m0Patch, facei)
        {
            // Copying moments from a face
            forAll(momentsToInvert, momenti)
            {
                const labelList& momentOrder = momentOrders_[momenti];

                momentsToInvert(momentOrder)
                        = moments(momentOrder).boundaryField()[patchi][facei];
            }

            // Find quadrature. A face whose moments have collapsed is
            // emptied and counted, as a cell of the mesh is.
            const bool inverted = momentInverter_().invert(momentsToInvert);

            if (!inverted)
            {
                if (nFailedFaces == 0)
                {
                    firstFailedPatch = patchi;
                    firstFailedFace = facei;
                }

                nFailedFaces++;
            }

            const mappedList<scalar>& weights(momentInverter_->weights());

            const mappedList<scalarList>& abscissae
            (
                momentInverter_->abscissae()
            );

            const mappedList<vector>& velocityAbscissae
            (
                momentInverter_->velocityAbscissae()
            );

            // Copy quadrature data to boundary face
            forAll(weights, nodei)
            {
                const labelList& nodeIndex = nodeIndexes_[nodei];
                nodeType& node = nodes[nodei];

                volScalarField::Boundary& weightBf =
                    node.weight().boundaryFieldRef();

                weightBf[patchi][facei] =
                    inverted ? weights(nodeIndex) : Zero;

                setVelocity
                (
                    node,
                    patchi,
                    facei,
                    inverted ? velocityAbscissae(nodeIndex) : vector::zero
                );

                forAll(node.scalarIndexes(), cmpt)
                {
                    volScalarField::Boundary& abscissaBf =
                        node.abscissae()[cmpt].boundaryFieldRef();

                    abscissaBf[patchi][facei] =
                        inverted ? abscissae(nodeIndex)[cmpt] : Zero;
                }
            }
        }
    }

    forAll(nodes, nodei)
    {
        nodeType& node = nodes[nodei];

        volScalarField& weight = node.weight();
        weight.boundaryFieldRef().evaluateCoupled<void>();

        evaluateCoupledVelocity(node);

        forAll(node.scalarIndexes(), cmpt)
        {
            volScalarField& abscissa = node.abscissae()[cmpt];
            abscissa.boundaryFieldRef().evaluateCoupled<void>();
        }
    }

    if (nFailedFaces > 0)
    {
        WarningInFunction
            << "The moments of " << nFailedFaces << " faces of the boundary "
            << "could not be inverted, and the quadrature of those faces "
            << "was set to zero." << nl
            << "    First of them: face " << firstFailedFace << " of patch "
            << bf[firstFailedPatch].patch().name() << nl
            << endl;
    }
}


template<class momentFieldSetType, class nodeType>
bool Foam::basicMultivariateFieldMomentInversion::invertCell
(
    const momentFieldSetType& moments,
    mappedPtrList<nodeType>& nodes,
    const label celli,
    const bool fatalErrorOnFailedRealizabilityTest
)
{
    multivariateMomentSet& momentsToInvert(localMomentSet(moments));

    // Copying moments from cell
    forAll(momentsToInvert, momenti)
    {
        const labelList& momentOrder = momentOrders_[momenti];
        momentsToInvert(momentOrder) = moments(momentOrder)[celli];
    }

    if (!momentInverter_().invert(momentsToInvert))
    {
        // The caller decides what a cell that cannot be inverted means.
        //
        // The adaptive ODE solver asks for the failure to be reported so
        // that it can retry the step, and it retries from what the cell
        // still holds, so its quadrature is left alone.
        if (!fatalErrorOnFailedRealizabilityTest)
        {
            return false;
        }

        // A sweep over the mesh has nothing to retry with. A moment set
        // that no quadrature represents is one that has collapsed, which
        // for the vanishing moment sets this happens on means the cell has
        // been emptied, so the quadrature is set to zero rather than left
        // carrying the one the previous update wrote. The sweep counts the
        // cells and reports them, each with its moments when debugging.
        if (debug)
        {
            Pout<< "The moments of cell " << celli << " at "
                << mesh_.C()[celli] << " could not be inverted:" << nl;

            forAll(momentsToInvert, momenti)
            {
                Pout<< "    " << moments[momenti].name() << " "
                    << moments[momenti][celli] << nl;
            }

            Pout<< endl;
        }

        forAll(nodes, nodei)
        {
            nodeType& node(nodes[nodei]);

            node.weight()[celli] = Zero;
            setVelocity(node, celli, vector::zero);

            forAll(node.scalarIndexes(), cmpt)
            {
                node.abscissae()[cmpt][celli] = Zero;
            }
        }

        return false;
    }

    // Recovering quadrature
    const mappedScalarList& weights(momentInverter_().weights());
    const mappedList<scalarList>& abscissae(momentInverter_().abscissae());
    const mappedVectorList& velocityAbscissae
    (
        momentInverter_().velocityAbscissae()
    );

    forAll(nodes, nodei)
    {
        const labelList& nodeIndex = nodeIndexes_[nodei];
        nodeType& node(nodes[nodei]);

        node.weight()[celli] = weights(nodeIndex);
        setVelocity(node, celli, velocityAbscissae(nodeIndex));

        forAll(node.scalarIndexes(), cmpt)
        {
            node.abscissae()[cmpt][celli] = abscissae(nodeIndex)[cmpt];
        }
    }

    return true;
}


void Foam::basicMultivariateFieldMomentInversion::invert
(
    const volScalarMomentFieldSet& moments,
    mappedPtrList<volScalarNode>& nodes
)
{
    checkScalarCoordinates();
    invertCells(moments, nodes);
}


void Foam::basicMultivariateFieldMomentInversion::invertBoundaryMoments
(
    const volScalarMomentFieldSet& moments,
    mappedPtrList<volScalarNode>& nodes
)
{
    checkScalarCoordinates();
    invertPatches(moments, nodes);
}


bool Foam::basicMultivariateFieldMomentInversion::invertLocalMoments
(
    const volScalarMomentFieldSet& moments,
    mappedPtrList<volScalarNode>& nodes,
    const label celli,
    const bool fatalErrorOnFailedRealizabilityTest
)
{
    return invertCell
    (
        moments,
        nodes,
        celli,
        fatalErrorOnFailedRealizabilityTest
    );
}


void Foam::basicMultivariateFieldMomentInversion::invert
(
    const volVelocityMomentFieldSet& moments,
    mappedPtrList<volVelocityNode>& nodes
)
{
    invertCells(moments, nodes);
}


void Foam::basicMultivariateFieldMomentInversion::invertBoundaryMoments
(
    const volVelocityMomentFieldSet& moments,
    mappedPtrList<volVelocityNode>& nodes
)
{
    invertPatches(moments, nodes);
}


bool Foam::basicMultivariateFieldMomentInversion::invertLocalMoments
(
    const volVelocityMomentFieldSet& moments,
    mappedPtrList<volVelocityNode>& nodes,
    const label celli,
    const bool fatalErrorOnFailedRealizabilityTest
)
{
    return invertCell
    (
        moments,
        nodes,
        celli,
        fatalErrorOnFailedRealizabilityTest
    );
}


Foam::scalar Foam::basicMultivariateFieldMomentInversion::smallM0() const
{
    return momentInverter_().smallM0();
}

Foam::scalar Foam::basicMultivariateFieldMomentInversion::smallZeta() const
{
    return momentInverter_().smallZeta();
}

// ************************************************************************* //
