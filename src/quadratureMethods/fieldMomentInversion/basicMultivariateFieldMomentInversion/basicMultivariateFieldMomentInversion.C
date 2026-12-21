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

Foam::multivariateMomentSet&
Foam::basicMultivariateFieldMomentInversion::localMomentSet
(
    const label nMoments,
    const List<supportType>& supports
)
{
    if (!momentsToInvert_)
    {
        momentsToInvert_.reset
        (
            new multivariateMomentSet
            (
                nMoments,
                momentOrders_,
                supports,
                momentInverter_().smallM0(),
                momentInverter_().smallZeta()
            )
        );
    }
    else if (momentsToInvert_().nMoments() != nMoments)
    {
        FatalErrorInFunction
            << "The moment field set is inconsistent with the moment set "
            << "used to invert it." << nl
            << "    Number of moments: " << nMoments
            << ", expected " << momentsToInvert_().nMoments() << nl
            << exit(FatalError);
    }

    return momentsToInvert_();
}


Foam::multivariateMomentSet&
Foam::basicMultivariateFieldMomentInversion::localMomentSet
(
    const volScalarMomentFieldSet& moments
)
{
    return localMomentSet(moments.size(), moments.supports());
}


Foam::multivariateMomentSet&
Foam::basicMultivariateFieldMomentInversion::localMomentSet
(
    const volVelocityMomentFieldSet& moments
)
{
    return localMomentSet(moments.size(), moments.supports());
}


void Foam::basicMultivariateFieldMomentInversion::invert
(
    const volScalarMomentFieldSet& moments,
    mappedPtrList<volScalarNode>& nodes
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

    label sizeIndex = -1;
    const volScalarField* sizeMomentPtr = nullptr;

    if (momentOrders_.size())
    {
        const label nDims = momentOrders_[0].size();
        sizeIndex = 0;

        labelList order(nDims, 0);
        order[sizeIndex] = 1;

        if (moments.found(order))
        {
            sizeMomentPtr = &moments(order);
        }
    }

    label nEmptiedCells = 0;
    scalar lostSizeMoment = 0;
    scalar heldSizeMoment = 0;

    forAll(m0, celli)
    {
        const bool inverted = invertLocalMoments(moments, nodes, celli);

        if (sizeMomentPtr)
        {
            const scalar held = (*sizeMomentPtr)[celli];

            scalar carried = 0;

            forAll(nodes, nodei)
            {
                const volScalarNode& node = nodes[nodei];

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

    const bool oneMesh = !Pstream::parRun();
    const label nCells = returnReduce(m0.size(), sumOp<label>());

    reduce(nBeyondCells, sumOp<label>());
    reduce(worstExcess, maxOp<scalar>());
    reduce(nClippedCells, sumOp<label>());
    reduce(nFailedCells, sumOp<label>());
    reduce(nEmptiedCells, sumOp<label>());
    reduce(lostSizeMoment, sumOp<scalar>());
    reduce(heldSizeMoment, sumOp<scalar>());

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
            << "In " << nBeyondCells << " of the " << nCells << " cells "
            << "of the mesh the moments of the conditioning coordinate are "
            << "those of no distribution," << nl
            << "    and the quadrature of those cells reproduces only the "
            << "moments below the one that is not." << nl
            << "    A moment of that coordinate, over the one of order "
            << "zero, is outside the interval the ones below it allow" << nl
            << "    by " << worstExcess << " at the worst." << nl;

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

    invertBoundaryMoments(moments, nodes);
}


void Foam::basicMultivariateFieldMomentInversion::invertBoundaryMoments
(
    const volScalarMomentFieldSet& moments,
    mappedPtrList<volScalarNode>& nodes
)
{
    const volScalarField::Boundary& bf = moments[0].boundaryField();

    multivariateMomentSet& momentsToInvert(localMomentSet(moments));

    label nFailedFaces = 0;
    label firstFailedPatch = -1;
    label firstFailedFace = -1;

    forAll(bf, patchi)
    {
        const fvPatchScalarField& m0Patch = bf[patchi];

        forAll(m0Patch, facei)
        {
            forAll(momentsToInvert, momenti)
            {
                const labelList& momentOrder = momentOrders_[momenti];

                momentsToInvert(momentOrder) =
                    moments(momentOrder).boundaryField()[patchi][facei];
            }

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

            forAll(nodes, nodei)
            {
                const labelList& nodeIndex = nodeIndexes_[nodei];
                volScalarNode& node = nodes[nodei];

                volScalarField::Boundary& weightBf =
                    node.weight().boundaryFieldRef();

                weightBf[patchi][facei] =
                    inverted ? weights(nodeIndex) : Zero;

                const scalarList& nodeAbscissae = abscissae(nodeIndex);

                if (node.abscissae().size() != nodeAbscissae.size())
                {
                    FatalErrorInFunction
                        << "Scalar node " << node.name() << " has "
                        << node.abscissae().size()
                        << " scalar abscissa component(s), but the "
                        << "multivariate inverter returned "
                        << nodeAbscissae.size() << ". "
                        << "Coordinates with dimVelocity are classified as "
                        << "velocity abscissae and require a velocity "
                        << "quadrature node." << exit(FatalError);
                }

                forAll(node.abscissae(), cmpt)
                {
                    volScalarField::Boundary& abscissaBf =
                        node.abscissae()[cmpt].boundaryFieldRef();

                    abscissaBf[patchi][facei] =
                        inverted ? nodeAbscissae[cmpt] : Zero;
                }
            }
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


bool Foam::basicMultivariateFieldMomentInversion::invertLocalMoments
(
    const volScalarMomentFieldSet& moments,
    mappedPtrList<volScalarNode>& nodes,
    const label celli,
    const bool fatalErrorOnFailedRealizabilityTest
)
{
    multivariateMomentSet& momentsToInvert(localMomentSet(moments));

    forAll(momentsToInvert, momenti)
    {
        const labelList& momentOrder = momentOrders_[momenti];
        momentsToInvert(momentOrder) = moments(momentOrder)[celli];
    }

    if (!momentInverter_().invert(momentsToInvert))
    {
        if (!fatalErrorOnFailedRealizabilityTest)
        {
            return false;
        }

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
            volScalarNode& node(nodes[nodei]);

            node.weight()[celli] = Zero;

            forAll(node.abscissae(), cmpt)
            {
                node.abscissae()[cmpt][celli] = Zero;
            }
        }

        return false;
    }

    if
    (
        !fatalErrorOnFailedRealizabilityTest
     && momentInverter_().beyondMomentSpace()
    )
    {
        return false;
    }

    const mappedScalarList& weights(momentInverter_().weights());
    const mappedList<scalarList>& abscissae(momentInverter_().abscissae());

    forAll(nodes, nodei)
    {
        const labelList& nodeIndex = nodeIndexes_[nodei];
        volScalarNode& node(nodes[nodei]);

        node.weight()[celli] = weights(nodeIndex);

        const scalarList& nodeAbscissae = abscissae(nodeIndex);

        if (node.abscissae().size() != nodeAbscissae.size())
        {
            FatalErrorInFunction
                << "Scalar node " << node.name() << " has "
                << node.abscissae().size()
                << " scalar abscissa component(s), but the multivariate "
                << "inverter returned " << nodeAbscissae.size() << ". "
                << "Coordinates with dimVelocity are classified as velocity "
                << "abscissae and require a velocity quadrature node."
                << exit(FatalError);
        }

        forAll(node.abscissae(), cmpt)
        {
            node.abscissae()[cmpt][celli] = nodeAbscissae[cmpt];
        }
    }

    return true;
}

void Foam::basicMultivariateFieldMomentInversion::invert
(
    const volVelocityMomentFieldSet& moments,
    mappedPtrList<volVelocityNode>& nodes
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
        const bool inverted = invertLocalMoments(moments, nodes, celli);

        if (sizeMomentPtr)
        {
            const scalar held = (*sizeMomentPtr)[celli];

            scalar carried = 0;

            forAll(nodes, nodei)
            {
                const volVelocityNode& node = nodes[nodei];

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
            << "In " << nBeyondCells << " of the " << nCells << " cells "
            << "of the mesh the moments of the conditioning coordinate are "
            << "those of no distribution," << nl
            << "    and the quadrature of those cells reproduces only the "
            << "moments below the one that is not." << nl
            << "    A moment of that coordinate, over the one of order "
            << "zero, is outside the interval the ones below it allow" << nl
            << "    by " << worstExcess << " at the worst." << nl;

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

    invertBoundaryMoments(moments, nodes);
}

void Foam::basicMultivariateFieldMomentInversion::invertBoundaryMoments
(
    const volVelocityMomentFieldSet& moments,
    mappedPtrList<volVelocityNode>& nodes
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
                volVelocityNode& node = nodes[nodei];

                volScalarField::Boundary& weightBf =
                    node.weight().boundaryFieldRef();

                volVectorField::Boundary& velocityAbscissaBf =
                    node.velocityAbscissae().boundaryFieldRef();

                weightBf[patchi][facei] =
                    inverted ? weights(nodeIndex) : Zero;

                velocityAbscissaBf[patchi][facei] =
                    inverted ? velocityAbscissae(nodeIndex) : vector::zero;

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
        volVelocityNode& node = nodes[nodei];

        node.weight().boundaryFieldRef().evaluateCoupled<void>();
        node.velocityAbscissae().boundaryFieldRef().evaluateCoupled<void>();

        forAll(node.scalarIndexes(), cmpt)
        {
            node.abscissae()[cmpt].boundaryFieldRef()
               .evaluateCoupled<void>();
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

bool Foam::basicMultivariateFieldMomentInversion::invertLocalMoments
(
    const volVelocityMomentFieldSet& moments,
    mappedPtrList<volVelocityNode>& nodes,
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
            volVelocityNode& node(nodes[nodei]);

            node.weight()[celli] = Zero;
            node.velocityAbscissae()[celli] = Zero;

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
        volVelocityNode& node(nodes[nodei]);

        node.weight()[celli] = weights(nodeIndex);
        node.velocityAbscissae()[celli] = velocityAbscissae(nodeIndex);

        forAll(node.scalarIndexes(), cmpt)
        {
            node.abscissae()[cmpt][celli] = abscissae(nodeIndex)[cmpt];
        }
    }

    return true;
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
