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

#include "zetaKineticVelocityAdvection.H"
#include "addToRunTimeSelectionTable.H"
#include "surfaceInterpolationScheme.H"
#include "calculatedFvPatchFields.H"
#include "syncTools.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace velocityAdvection
{
    defineTypeNameAndDebug(zetaKinetic, 0);

    addToRunTimeSelectionTable
    (
        velocityMomentAdvection,
        zetaKinetic,
        dictionary
    );
}
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::velocityAdvection::zetaKinetic::zetaToMoments
(
    const scalarList& zeta,
    const scalar m0,
    scalarList& m
)
{
    // The moments of a measure on R+ from its zeta_k (Laurent and Nguyen
    // 2017), as the univariate zeta scheme builds them
    const label nMoments = m.size();

    scalarSquareMatrix S(nMoments, Zero);

    for (label i = 0; i < nMoments; i++)
    {
        S[0][i] = 1;
    }

    for (label i = 1; i < nMoments; i++)
    {
        for (label j = i; j < nMoments; j++)
        {
            S[i][j] = S[i][j - 1] + zeta[j - i]*S[i - 1][j];
        }
    }

    scalarList prod(nMoments, 1);

    if (nMoments > 1)
    {
        prod[1] = zeta[0];
    }

    for (label i = 2; i < nMoments; i++)
    {
        prod[i] = prod[i - 1]*zeta[i - 1];
    }

    forAll(m, k)
    {
        m[k] = 0;
    }

    m[0] = 1;

    if (nMoments > 1)
    {
        m[1] = zeta[0];
    }

    for (label i = 2; i < nMoments; i++)
    {
        for (label j = 0; j <= i/2; j++)
        {
            m[i] += prod[i - 2*j]*sqr(S[j][i - j]);
        }
    }

    forAll(m, k)
    {
        m[k] *= m0;
    }
}


bool Foam::velocityAdvection::zetaKinetic::remainderRealizable
(
    const scalarList& mCell,
    const label nFaces,
    const scalarList& mFacesSum,
    univariateMomentSet& work
)
{
    forAll(mCell, mi)
    {
        work[mi] = scalar(nFaces + 1)*mCell[mi] - mFacesSum[mi];
    }

    if (work[0] <= 0)
    {
        return false;
    }

    return work.nRealizableMoments(false) >= mCell.size();
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::velocityAdvection::zetaKinetic::zetaKinetic
(
    const dictionary& dict,
    const velocityQuadratureApproximation& quadrature,
    const List<supportType>& supports
)
:
    firstOrderKinetic(dict, quadrature, supports),
    smallM0_(dict.getOrDefault<scalar>("smallM0", SMALL)),
    smallZeta_(dict.getOrDefault<scalar>("smallZeta", SMALL)),
    boundTolerance_(dict.getOrDefault<scalar>("boundTolerance", 0.1)),
    sizeGap_(dict.getOrDefault<scalar>("sizeGap", 0.1)),
    sizeIndex_(-1),
    sizeMoments_(),
    faceInversion_(),
    sizeRatioOwn_(nodes_.size()),
    sizeRatioNei_(nodes_.size()),
    nFaces_(own_.mesh().nCells(), 0),
    lagrangeOwn_(nodes_.size()*nodes_.size()),
    lagrangeNei_(nodes_.size()*nodes_.size()),
    UNodeOwn_(nodes_.size()),
    UNodeNei_(nodes_.size()),
    reconstructed_(own_.mesh().nCells(), false),
    nFirstOrderCells_(0),
    nDemotedCells_(0),
    demotedInStep_(own_.mesh().nCells(), false),
    demotedIndex_(-1)
{
    // Every face of a cell that carries a flux, the boundary included:
    // patches without a finite volume representation, such as empty ones,
    // have no faces there
    {
        const fvMesh& mesh = own_.mesh();

        forAll(mesh.owner(), facei)
        {
            nFaces_[mesh.owner()[facei]]++;
            nFaces_[mesh.neighbour()[facei]]++;
        }

        forAll(mesh.boundary(), patchi)
        {
            for (const label celli : mesh.boundary()[patchi].faceCells())
            {
                nFaces_[celli]++;
            }
        }
    }

    const labelList& scalarIndexes = nodes_[0].scalarIndexes();

    if (scalarIndexes.empty())
    {
        FatalErrorInFunction
            << "The zeta kinetic scheme of " << name_ << " reconstructs the "
            << "moments of a size, and the quadrature has no scalar "
            << "coordinate." << nl << exit(FatalError);
    }

    // The size is the first scalar coordinate, the one the monokinetic
    // closure conditions the others on
    sizeIndex_ = scalarIndexes[0];

    // The moments of the size alone, in the order of the size
    for (label k = 0; ; k++)
    {
        label found = -1;

        forAll(momentOrders_, mi)
        {
            const labelList& order = momentOrders_[mi];
            bool sizeOnly = true;

            forAll(order, cmpt)
            {
                const label expected = (cmpt == sizeIndex_) ? k : 0;

                if (order[cmpt] != expected)
                {
                    sizeOnly = false;
                    break;
                }
            }

            if (sizeOnly)
            {
                found = mi;
                break;
            }
        }

        if (found < 0)
        {
            break;
        }

        sizeMoments_.append(found);
    }

    const label nNodes = nodes_.size();

    if (sizeMoments_.size() != 2*nNodes)
    {
        FatalErrorInFunction
            << "The zeta kinetic scheme of " << name_ << " inverts the "
            << "moments of the size on the faces with the Gauss rule, "
            << "which gives " << nNodes << " nodes from " << 2*nNodes
            << " moments, but the quadrature carries "
            << sizeMoments_.size() << " moments of the size." << nl
            << exit(FatalError);
    }

    dictionary inversionDict;
    inversionDict.add("univariateMomentInversion", word("Gauss"));
    inversionDict.add("smallM0", smallM0_);
    inversionDict.add("smallZeta", smallZeta_);

    faceInversion_ = univariateMomentInversion::New(inversionDict, nNodes);

    const fvMesh& mesh = own_.mesh();

    forAll(sizeRatioOwn_, nodei)
    {
        sizeRatioOwn_.set
        (
            nodei,
            new surfaceScalarField
            (
                IOobject
                (
                    IOobject::groupName
                    (
                        "sizeRatioOwn",
                        IOobject::groupName(Foam::name(nodei), name_)
                    ),
                    mesh.time().timeName(),
                    mesh
                ),
                mesh,
                dimensionedScalar(dimless, 1)
            )
        );

        sizeRatioNei_.set
        (
            nodei,
            new surfaceScalarField
            (
                IOobject
                (
                    IOobject::groupName
                    (
                        "sizeRatioNei",
                        IOobject::groupName(Foam::name(nodei), name_)
                    ),
                    mesh.time().timeName(),
                    mesh
                ),
                mesh,
                dimensionedScalar(dimless, 1)
            )
        );
    }

    forAll(lagrangeOwn_, ji)
    {
        const word index(Foam::name(ji));
        const scalar identity = (ji/nNodes == ji % nNodes) ? 1 : 0;

        lagrangeOwn_.set
        (
            ji,
            new surfaceScalarField
            (
                IOobject
                (
                    IOobject::groupName("lagrangeOwn" + index, name_),
                    mesh.time().timeName(),
                    mesh
                ),
                mesh,
                dimensionedScalar(dimless, identity)
            )
        );

        lagrangeNei_.set
        (
            ji,
            new surfaceScalarField
            (
                IOobject
                (
                    IOobject::groupName("lagrangeNei" + index, name_),
                    mesh.time().timeName(),
                    mesh
                ),
                mesh,
                dimensionedScalar(dimless, identity)
            )
        );
    }
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::velocityAdvection::zetaKinetic::~zetaKinetic()
{}


// * * * * * * * * * * * * * Protected Member Functions  * * * * * * * * * * //

void Foam::velocityAdvection::zetaKinetic::interpolateNodes()
{
    // The nodes of the cell of each side, every abscissa included: what
    // the faces keep where nothing is reconstructed
    firstOrderKinetic::interpolateNodes();

    const fvMesh& mesh = own_.mesh();
    const label nNodes = nodes_.size();
    const label nMoments = sizeMoments_.size();
    const label nZetas = nMoments - 1;
    const label nQuantities = nMoments;
    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const label nInternalFaces = mesh.nInternalFaces();

    reconstructed_ = false;
    nDemotedCells_ = 0;

    if (mesh.time().timeIndex() != demotedIndex_)
    {
        demotedInStep_ = false;
        demotedIndex_ = mesh.time().timeIndex();
    }

    forAll(sizeRatioOwn_, nodei)
    {
        sizeRatioOwn_[nodei] = dimensionedScalar(dimless, 1);
        sizeRatioNei_[nodei] = dimensionedScalar(dimless, 1);
    }

    forAll(lagrangeOwn_, ji)
    {
        const scalar identity = (ji/nNodes == ji % nNodes) ? 1 : 0;

        lagrangeOwn_[ji] = dimensionedScalar(dimless, identity);
        lagrangeNei_[ji] = dimensionedScalar(dimless, identity);
    }

    // The weights of the velocities of the nodes of a cell at a size: the
    // interpolation, linear in the logarithm of the size, between the two
    // nodes that bracket the size, clamped to their range, over the nodes
    // that carry at least presenceTolerance of the weight of the cell;
    // false where the two sizes are too close for the weights to be
    // conditioned
    auto lagrangeWeights = [&]
    (
        const label celli,
        const scalar x,
        scalarList& L
    )
    {
        L = Zero;

        scalar wTotal = 0;

        for (label i = 0; i < nNodes; i++)
        {
            wTotal += nodes_[i].weight()[celli];
        }

        DynamicList<label> active(nNodes);
        scalar xMin = GREAT;
        scalar xMax = -GREAT;

        for (label i = 0; i < nNodes; i++)
        {
            const scalar xi = nodes_[i].abscissae()[0][celli];

            if
            (
                nodes_[i].weight()[celli] >= presenceTolerance*wTotal
             && xi > 0
            )
            {
                active.append(i);
                xMin = min(xMin, xi);
                xMax = max(xMax, xi);
            }
        }

        if (active.empty())
        {
            return false;
        }

        if (active.size() == 1)
        {
            L[active[0]] = 1;
            return true;
        }

        const scalar xc = min(max(x, xMin), xMax);

        // The two active nodes that bracket the size, in the order of the
        // sizes, the nodes being sorted by size
        label a = 0;

        while
        (
            a + 1 < active.size() - 1
         && nodes_[active[a + 1]].abscissae()[0][celli] < xc
        )
        {
            a++;
        }

        const label i = active[a];
        const label j = active[a + 1];
        const scalar xi = nodes_[i].abscissae()[0][celli];
        const scalar xj = nodes_[j].abscissae()[0][celli];

        if (mag(xj - xi) < 1e-6*xMax)
        {
            return false;
        }

        L[j] =
            min
            (
                max(Foam::log(xc/xi)/Foam::log(xj/xi), scalar(0)),
                scalar(1)
            );
        L[i] = 1 - L[j];

        return true;
    };

    // The auxiliary quantities of every cell: m0 and the zeta_k of the
    // moments of the size. Index 0 is m0, index 1 + k is zeta_k
    PtrList<volScalarField> q(nQuantities);

    forAll(q, qi)
    {
        q.set
        (
            qi,
            new volScalarField
            (
                IOobject
                (
                    "zetaKineticQuantity" + Foam::name(qi),
                    mesh.time().timeName(),
                    mesh
                ),
                mesh,
                dimensionedScalar(dimless, 0),
                calculatedFvPatchField<scalar>::typeName
            )
        );
    }

    boolList firstOrder(mesh.nCells(), false);
    List<scalarField> mCells(mesh.nCells(), scalarField(nMoments, Zero));

    // One in the cells whose moment set is realizable to its full order,
    // the only ones whose shape the zetas describe; zero in the others,
    // empty or of fewer nodes than the quadrature holds
    volScalarField fullRank
    (
        IOobject
        (
            "zetaKineticFullRank",
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar(dimless, 0),
        calculatedFvPatchField<scalar>::typeName
    );

    univariateMomentSet work
    (
        nMoments,
        supportType::RPlus,
        smallM0_,
        smallZeta_
    );

    forAll(firstOrder, celli)
    {
        scalarField& mCell = mCells[celli];

        forAll(sizeMoments_, k)
        {
            mCell[k] = moments_[sizeMoments_[k]][celli];
        }

        q[0][celli] = mCell[0];

        if (mCell[0] < smallM0_)
        {
            firstOrder[celli] = true;
            continue;
        }

        forAll(mCell, k)
        {
            work[k] = mCell[k];
        }

        // A set realizable short of its full order, as that of fewer
        // nodes than the quadrature holds, keeps its nodes on its faces,
        // but its zetas, zero beyond its rank, are what its neighbours
        // reconstruct towards
        const label nRealizable = work.nRealizableMoments(false);
        const scalarList& zetas = work.zetas();

        for (label k = 0; k < nZetas; k++)
        {
            q[1 + k][celli] =
                k < nRealizable - 1 ? max(zetas[k], scalar(0)) : 0;
        }

        // A cell is of full rank where its set is realizable to its full
        // order and every node carries at least presenceTolerance of its
        // weight: a population with a residue of another is realizable to
        // full order too, but its zetas beyond its rank are noise
        bool present = nRealizable >= nMoments;

        if (present)
        {
            scalar wTotal = 0;

            for (label i = 0; i < nNodes; i++)
            {
                wTotal += nodes_[i].weight()[celli];
            }

            for (label i = 0; i < nNodes; i++)
            {
                present =
                    present
                 && nodes_[i].weight()[celli] >= presenceTolerance*wTotal;
            }

            // and its nodes are sizeGap apart: two nodes of nearly one size
            // are one population on the edge of its moment space, split
            // between them by round-off, and the closure gives them
            // velocities of the round-off over the difference of the sizes
            for (label i = 1; i < nNodes; i++)
            {
                const scalar xi = nodes_[i].abscissae()[0][celli];
                const scalar xm = nodes_[i - 1].abscissae()[0][celli];

                present = present && mag(xi - xm) >= sizeGap_*max(xi, xm);
            }
        }

        if (present)
        {
            fullRank[celli] = 1;
        }
        else
        {
            firstOrder[celli] = true;
        }

        // A cell given back its own nodes earlier in the step keeps them,
        // and is still a shape for its neighbours to reconstruct towards
        if (demotedInStep_[celli])
        {
            firstOrder[celli] = true;
        }
    }

    // The moments of the size of every cell as fields, for the bound on
    // the face moments across coupled faces
    PtrList<volScalarField> mVol(nMoments);

    forAll(mVol, k)
    {
        mVol.set
        (
            k,
            new volScalarField
            (
                IOobject
                (
                    "zetaKineticMoment" + Foam::name(k),
                    mesh.time().timeName(),
                    mesh
                ),
                mesh,
                dimensionedScalar(dimless, 0),
                calculatedFvPatchField<scalar>::typeName
            )
        );

        forAll(mCells, celli)
        {
            mVol[k][celli] = mCells[celli][k];
        }
    }

    // The boundary that is not coupled takes the value of the cell next to
    // it, and a coupled one the cell across it
    auto setBoundary = [&](volScalarField& f)
    {
        volScalarField::Boundary& bf = f.boundaryFieldRef();

        forAll(bf, patchi)
        {
            if (!bf[patchi].coupled())
            {
                bf[patchi] == bf[patchi].patchInternalField();
            }
        }

        f.correctBoundaryConditions();
    };

    forAll(q, qi)
    {
        setBoundary(q[qi]);
    }

    forAll(mVol, k)
    {
        setBoundary(mVol[k]);
    }

    setBoundary(fullRank);

    // The reconstruction of each quantity on the two sides of every face
    IStringStream ownLimiter("Minmod");
    IStringStream neiLimiter("Minmod");

    tmp<surfaceInterpolationScheme<scalar>> ownScheme
    (
        fvc::scheme<scalar>(own_, ownLimiter)
    );

    tmp<surfaceInterpolationScheme<scalar>> neiScheme
    (
        fvc::scheme<scalar>(nei_, neiLimiter)
    );

    PtrList<surfaceScalarField> qOwn(nQuantities);
    PtrList<surfaceScalarField> qNei(nQuantities);

    forAll(q, qi)
    {
        qOwn.set(qi, ownScheme().interpolate(q[qi]).ptr());
        qNei.set(qi, neiScheme().interpolate(q[qi]).ptr());
    }

    // The value of a quantity on the side of a face a cell is on, given
    // the limiter of that cell: its own value plus the limited correction.
    // On a coupled face the cell is on the owner side of the patch
    auto sideValue = [&]
    (
        const label qi,
        const label celli,
        const label facei,
        const label patchi,
        const scalar limiter
    )
    {
        scalar reconstructed;

        if (patchi < 0)
        {
            reconstructed =
                owner[facei] == celli ? qOwn[qi][facei] : qNei[qi][facei];
        }
        else
        {
            reconstructed = qOwn[qi].boundaryField()[patchi][facei];
        }

        return q[qi][celli] + limiter*(reconstructed - q[qi][celli]);
    };

    // The internal and coupled faces of every cell, as (face, patch)
    // pairs, the patch -1 for an internal face and the face local to the
    // patch otherwise
    const cellList& cells = mesh.cells();
    const polyBoundaryMesh& patches = mesh.boundaryMesh();

    auto cellFaces = [&](const label celli, DynamicList<labelPair>& faces)
    {
        faces.clear();

        for (const label facei : cells[celli])
        {
            if (facei < nInternalFaces)
            {
                faces.append(labelPair(facei, -1));
            }
            else
            {
                const label patchi = patches.whichPatch(facei);

                if (patchi >= 0 && patches[patchi].coupled())
                {
                    faces.append
                    (
                        labelPair(facei - patches[patchi].start(), patchi)
                    );
                }
            }
        }
    };

    // The moments on one side of a face from the quantities there
    scalarList zeta(max(nZetas, label(1)), Zero);
    scalarField mFace(nMoments, Zero);

    // Whether every moment of the face set built for a cell on a face
    // lies between the values of the two cells of the face, each range
    // widened by boundTolerance of its larger value
    auto bounded = [&]
    (
        const label celli,
        const labelPair& face
    )
    {
        forAll(mFace, k)
        {
            const scalar c = mVol[k][celli];
            scalar n;

            if (face.second() < 0)
            {
                n = owner[face.first()] == celli
                  ? mVol[k][neighbour[face.first()]]
                  : mVol[k][owner[face.first()]];
            }
            else
            {
                n = mVol[k].boundaryField()[face.second()][face.first()];
            }

            const scalar tol = boundTolerance_*max(mag(c), mag(n));

            if (mFace[k] < min(c, n) - tol || mFace[k] > max(c, n) + tol)
            {
                return false;
            }
        }

        return true;
    };

    auto faceMoments = [&]
    (
        const label celli,
        const labelPair& face,
        const scalarField& limiters
    )
    {
        const scalar m0 =
            sideValue(0, celli, face.first(), face.second(), limiters[0]);

        // The shape is reconstructed between two cells that both hold a
        // distribution of full rank; towards a cell that does not, the face
        // keeps the shape of the cell and only m0 is reconstructed. The
        // zetas of such a cell are no shape to interpolate towards: at a
        // front where one population enters a cell holding another alone,
        // they strip the entering population from the face set
        scalar acrossRank;

        if (face.second() < 0)
        {
            acrossRank =
                owner[face.first()] == celli
              ? fullRank[neighbour[face.first()]]
              : fullRank[owner[face.first()]];
        }
        else
        {
            acrossRank =
                fullRank.boundaryField()[face.second()][face.first()];
        }

        const bool shape = acrossRank > 0.5;

        for (label k = 0; k < nZetas; k++)
        {
            zeta[k] =
                max
                (
                    sideValue
                    (
                        1 + k,
                        celli,
                        face.first(),
                        face.second(),
                        shape ? limiters[1 + k] : scalar(0)
                    ),
                    scalar(0)
                );
        }

        zetaToMoments(zeta, max(m0, scalar(0)), mFace);
    };

    // The limiters of every cell, halved then removed quantity by quantity
    // until the face sets are bounded and the remainder is realizable, the
    // quantities above the one tested taken from the cell
    List<scalarField> limiters(mesh.nCells(), scalarField(nQuantities, 1));
    DynamicList<labelPair> faces;
    scalarField mSum(nMoments, Zero);

    auto acceptable = [&](const label celli, const scalarField& lim)
    {
        mSum = 0;
        bool inBounds = true;

        forAll(faces, fi)
        {
            faceMoments(celli, faces[fi], lim);
            mSum += mFace;
            inBounds = inBounds && bounded(celli, faces[fi]);
        }

        const scalarField& mCell = mCells[celli];

        return
            inBounds
         && remainderRealizable(mCell, faces.size(), mSum, work);
    };

    nFirstOrderCells_ = 0;

    forAll(firstOrder, celli)
    {
        if (firstOrder[celli])
        {
            limiters[celli] = 0;

            if (mCells[celli][0] >= smallM0_)
            {
                nFirstOrderCells_++;
            }

            continue;
        }

        cellFaces(celli, faces);

        scalarField& lim = limiters[celli];

        if (acceptable(celli, lim))
        {
            continue;
        }

        for (label qi = 0; qi < nQuantities; qi++)
        {
            scalarField trial(lim);

            for (label qj = qi + 1; qj < nQuantities; qj++)
            {
                trial[qj] = 0;
            }

            if (acceptable(celli, trial))
            {
                continue;
            }

            trial[qi] = 0.5;

            if (acceptable(celli, trial))
            {
                lim[qi] = 0.5;
                continue;
            }

            lim[qi] = 0;
        }

        // Round-off can leave a set on the edge of its moment space short
        // of realizable even with nothing reconstructed: first order there
        if (!acceptable(celli, lim))
        {
            firstOrder[celli] = true;
            lim = 0;
            nFirstOrderCells_++;
        }
    }

    // The face nodes: the moments of each side inverted with the Gauss
    // rule and matched to the nodes of the cell by rank. A cell whose faces
    // do not all invert into as many nodes of positive weight and size
    // keeps its own nodes on all of them
    PtrList<surfaceVelocityNode>& nodesOwn = nodesOwn_();
    PtrList<surfaceVelocityNode>& nodesNei = nodesNei_();

    DynamicList<scalar> faceWeights;
    DynamicList<scalar> faceSizes;
    DynamicList<scalar> faceLagrange;
    scalarList L(nNodes, Zero);

    forAll(firstOrder, celli)
    {
        const scalarField& lim = limiters[celli];

        if (firstOrder[celli] || max(lim) <= 0)
        {
            continue;
        }

        cellFaces(celli, faces);

        faceWeights.clear();
        faceSizes.clear();
        faceLagrange.clear();

        bool inverted = true;

        forAll(faces, fi)
        {
            faceMoments(celli, faces[fi], lim);

            forAll(mFace, k)
            {
                work[k] = mFace[k];
            }

            if (mFace[0] < smallM0_)
            {
                inverted = false;
                break;
            }

            faceInversion_->invert(work);

            const scalarList& w = faceInversion_->weights();
            const scalarList& x = faceInversion_->abscissae();

            if (faceInversion_->nNodes() != nNodes)
            {
                inverted = false;
                break;
            }

            for (label nodei = 0; nodei < nNodes; nodei++)
            {
                if (!(w[nodei] > 0) || !(x[nodei] > 0))
                {
                    inverted = false;
                    break;
                }

                faceWeights.append(w[nodei]);
                faceSizes.append(x[nodei]);

                if (!lagrangeWeights(celli, x[nodei], L))
                {
                    inverted = false;
                    break;
                }

                faceLagrange.append(L);
            }

            if (!inverted)
            {
                break;
            }
        }

        if (!inverted)
        {
            firstOrder[celli] = true;
            nFirstOrderCells_++;
            continue;
        }

        forAll(faces, fi)
        {
            const label facei = faces[fi].first();
            const label patchi = faces[fi].second();

            for (label nodei = 0; nodei < nNodes; nodei++)
            {
                const scalar w = faceWeights[fi*nNodes + nodei];
                const scalar x = faceSizes[fi*nNodes + nodei];

                const scalar xCell =
                    nodes_[nodei].abscissae()[0][celli];

                const scalar ratio = xCell > 0 ? x/xCell : scalar(1);

                const label lagrangeStart = (fi*nNodes + nodei)*nNodes;

                if (patchi < 0)
                {
                    const bool ownSide = owner[facei] == celli;

                    surfaceVelocityNode& node =
                        ownSide ? nodesOwn[nodei] : nodesNei[nodei];

                    node.weight()[facei] = w;
                    node.abscissae()[0][facei] = x;

                    (ownSide ? sizeRatioOwn_ : sizeRatioNei_)[nodei][facei] =
                        ratio;

                    PtrList<surfaceScalarField>& lagrange =
                        ownSide ? lagrangeOwn_ : lagrangeNei_;

                    for (label i = 0; i < nNodes; i++)
                    {
                        lagrange[nodei*nNodes + i][facei] =
                            faceLagrange[lagrangeStart + i];
                    }
                }
                else
                {
                    surfaceVelocityNode& node = nodesOwn[nodei];

                    node.weight().boundaryFieldRef()[patchi][facei] = w;
                    node.abscissae()[0].boundaryFieldRef()[patchi][facei] = x;

                    sizeRatioOwn_[nodei].boundaryFieldRef()[patchi][facei] =
                        ratio;

                    for (label i = 0; i < nNodes; i++)
                    {
                        lagrangeOwn_[nodei*nNodes + i]
                            .boundaryFieldRef()[patchi][facei] =
                            faceLagrange[lagrangeStart + i];
                    }
                }
            }
        }

        reconstructed_[celli] = true;
    }

    // The scalars conditioned on the size, the enthalpy of bubbles and
    // their composition: the one of every node reconstructed on the two
    // sides of a face with the limiter of the size, in the cells that
    // reconstruct their size and towards a cell of full rank, where the
    // node of a rank is the same bubbles on the two sides. Elsewhere the
    // face keeps the scalar of the node of its cell, which is what the
    // first-order interpolation left there. A limited value lies between
    // those of the two cells, so a scalar all the bubbles share stays the
    // one they share
    for (label si = 1; si < nodes_[0].abscissae().size(); si++)
    {
        for (label nodei = 0; nodei < nNodes; nodei++)
        {
            const volScalarField& a = scalarForFaces(nodei, si);

            const surfaceScalarField aOwn(ownScheme().interpolate(a));
            const surfaceScalarField aNei(neiScheme().interpolate(a));

            surfaceScalarField& faceOwn = nodesOwn[nodei].abscissae()[si];
            surfaceScalarField& faceNei = nodesNei[nodei].abscissae()[si];

            forAll(owner, facei)
            {
                const label o = owner[facei];
                const label n = neighbour[facei];

                if (reconstructed_[o] && fullRank[n] > 0.5)
                {
                    faceOwn[facei] = aOwn[facei];
                }

                if (reconstructed_[n] && fullRank[o] > 0.5)
                {
                    faceNei[facei] = aNei[facei];
                }
            }

            forAll(patches, patchi)
            {
                if (!patches[patchi].coupled())
                {
                    continue;
                }

                const labelUList& faceCells = patches[patchi].faceCells();
                const scalarField& rankAcross =
                    fullRank.boundaryField()[patchi];
                scalarField& faceOwnp = faceOwn.boundaryFieldRef()[patchi];

                forAll(faceCells, facei)
                {
                    if
                    (
                        reconstructed_[faceCells[facei]]
                     && rankAcross[facei] > 0.5
                    )
                    {
                        faceOwnp[facei] =
                            aOwn.boundaryField()[patchi][facei];
                    }
                }
            }
        }
    }

    // The velocities of the nodes of the cell of each side, which the
    // velocities of the face nodes are taken from
    for (label i = 0; i < nNodes; i++)
    {
        UNodeOwn_.set
        (
            i,
            new surfaceVectorField(nodesOwn[i].velocityAbscissae())
        );

        UNodeNei_.set
        (
            i,
            new surfaceVectorField(nodesNei[i].velocityAbscissae())
        );
    }

    completeFaceNodes();

    reduce(nFirstOrderCells_, sumOp<label>());

    if (debug)
    {
        label nLimited = 0;
        scalar limSum = 0;

        forAll(firstOrder, celli)
        {
            if (!firstOrder[celli] && limiters[celli][0] < 1)
            {
                nLimited++;
                limSum += limiters[celli][0];
            }
        }

        reduce(nLimited, sumOp<label>());
        reduce(limSum, sumOp<scalar>());

        Info<< type() << ": " << nFirstOrderCells_ << " cells holding a "
            << "distribution kept at first order, " << nLimited
            << " limited by the bound or the remainder (mean share "
            << (nLimited ? limSum/nLimited : 1) << ")" << endl;
    }
}


void Foam::velocityAdvection::zetaKinetic::completeFaceNodes()
{
    const fvMesh& mesh = own_.mesh();
    const label nNodes = nodes_.size();
    const label nInternalFaces = mesh.nInternalFaces();
    const polyBoundaryMesh& patches = mesh.boundaryMesh();

    PtrList<surfaceVelocityNode>& nodesOwn = nodesOwn_();
    PtrList<surfaceVelocityNode>& nodesNei = nodesNei_();

    // The side across a coupled face is the one the other side of the
    // coupling reconstructed for its own cell
    const label nBoundaryFaces = mesh.nBoundaryFaces();

    auto swapCoupled = [&]
    (
        const surfaceScalarField& local,
        surfaceScalarField& across
    )
    {
        scalarField values(nBoundaryFaces, Zero);

        forAll(patches, patchi)
        {
            if (!patches[patchi].coupled())
            {
                continue;
            }

            const label start =
                patches[patchi].start() - nInternalFaces;

            const scalarField& lp = local.boundaryField()[patchi];

            forAll(lp, facei)
            {
                values[start + facei] = lp[facei];
            }
        }

        syncTools::swapBoundaryFaceList(mesh, values);

        forAll(patches, patchi)
        {
            if (!patches[patchi].coupled())
            {
                continue;
            }

            const label start =
                patches[patchi].start() - nInternalFaces;

            scalarField& ap = across.boundaryFieldRef()[patchi];

            forAll(ap, facei)
            {
                ap[facei] = values[start + facei];
            }
        }
    };

    for (label nodei = 0; nodei < nNodes; nodei++)
    {
        swapCoupled(nodesOwn[nodei].weight(), nodesNei[nodei].weight());

        // The size and every scalar conditioned on it
        forAll(nodesOwn[nodei].abscissae(), si)
        {
            swapCoupled
            (
                nodesOwn[nodei].abscissae()[si],
                nodesNei[nodei].abscissae()[si]
            );
        }

        swapCoupled(sizeRatioOwn_[nodei], sizeRatioNei_[nodei]);
    }

    forAll(lagrangeOwn_, ji)
    {
        swapCoupled(lagrangeOwn_[ji], lagrangeNei_[ji]);
    }

    // The velocity of every face node: the velocity of the closure of the
    // cell of its side at its size, from the velocities of the nodes of
    // that cell (the first-order face velocities), on the internal and
    // coupled faces; the patches set the rest
    const PtrList<surfaceVectorField>& UOwnCell = UNodeOwn_;
    const PtrList<surfaceVectorField>& UNeiCell = UNodeNei_;

    for (label nodei = 0; nodei < nNodes; nodei++)
    {
        vectorField& UOwn =
            nodesOwn[nodei].velocityAbscissae().primitiveFieldRef();

        vectorField& UNei =
            nodesNei[nodei].velocityAbscissae().primitiveFieldRef();

        UOwn = Zero;
        UNei = Zero;

        for (label i = 0; i < nNodes; i++)
        {
            UOwn +=
                lagrangeOwn_[nodei*nNodes + i].primitiveField()
               *UOwnCell[i].primitiveField();

            UNei +=
                lagrangeNei_[nodei*nNodes + i].primitiveField()
               *UNeiCell[i].primitiveField();
        }

        forAll(patches, patchi)
        {
            if (!patches[patchi].coupled())
            {
                continue;
            }

            vectorField& UOwnp =
                nodesOwn[nodei].velocityAbscissae().boundaryFieldRef()[patchi];
            vectorField& UNeip =
                nodesNei[nodei].velocityAbscissae().boundaryFieldRef()[patchi];

            UOwnp = Zero;
            UNeip = Zero;

            for (label i = 0; i < nNodes; i++)
            {
                UOwnp +=
                    lagrangeOwn_[nodei*nNodes + i].boundaryField()[patchi]
                   *UOwnCell[i].boundaryField()[patchi];

                UNeip +=
                    lagrangeNei_[nodei*nNodes + i].boundaryField()[patchi]
                   *UNeiCell[i].boundaryField()[patchi];
            }
        }
    }
}


Foam::tmp<Foam::surfaceScalarField>
Foam::velocityAdvection::zetaKinetic::interpolateOwn
(
    const label nodei,
    const volScalarField& f
) const
{
    tmp<surfaceScalarField> tf(firstOrderKinetic::interpolateOwn(nodei, f));

    tf.ref().primitiveFieldRef() *= sizeRatioOwn_[nodei].primitiveField();

    const fvMesh& mesh = own_.mesh();

    forAll(mesh.boundary(), patchi)
    {
        if (mesh.boundary()[patchi].coupled())
        {
            tf.ref().boundaryFieldRef()[patchi] *=
                sizeRatioOwn_[nodei].boundaryField()[patchi];
        }
    }

    return tf;
}


Foam::tmp<Foam::surfaceScalarField>
Foam::velocityAdvection::zetaKinetic::interpolateNei
(
    const label nodei,
    const volScalarField& f
) const
{
    tmp<surfaceScalarField> tf(firstOrderKinetic::interpolateNei(nodei, f));

    tf.ref().primitiveFieldRef() *= sizeRatioNei_[nodei].primitiveField();

    const fvMesh& mesh = own_.mesh();

    forAll(mesh.boundary(), patchi)
    {
        if (mesh.boundary()[patchi].coupled())
        {
            tf.ref().boundaryFieldRef()[patchi] *=
                sizeRatioNei_[nodei].boundaryField()[patchi];
        }
    }

    return tf;
}


void Foam::velocityAdvection::zetaKinetic::facePointFluxes
(
    const label nodei,
    surfaceScalarField& phiOwn,
    surfaceScalarField& phiNei
) const
{
    const label nNodes = nodes_.size();

    phiOwn = dimensionedScalar(phiOwn.dimensions(), Zero);
    phiNei = dimensionedScalar(phiNei.dimensions(), Zero);

    for (label i = 0; i < nNodes; i++)
    {
        phiOwn += lagrangeOwn_[nodei*nNodes + i]*phiOwn_[i];
        phiNei += lagrangeNei_[nodei*nNodes + i]*phiNei_[i];
    }

    applyLimiters(nodei, phiOwn, phiNei);
}


Foam::tmp<Foam::scalarField>
Foam::velocityAdvection::zetaKinetic::outflowShare() const
{
    const fvMesh& mesh = own_.mesh();
    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const scalar deltaT = mesh.time().deltaTValue();
    const scalarField& V = mesh.V();

    // The weight of all the nodes on each side of every face, which the
    // share of a node is taken of
    surfaceScalarField wTotalOwn(nodesOwn_()[0].weight());
    surfaceScalarField wTotalNei(nodesNei_()[0].weight());

    for (label nodei = 1; nodei < nodes_.size(); nodei++)
    {
        wTotalOwn += nodesOwn_()[nodei].weight();
        wTotalNei += nodesNei_()[nodei].weight();
    }

    tmp<scalarField> tlambda(new scalarField(mesh.nCells(), Zero));
    scalarField& lambda = tlambda.ref();

    forAll(nodes_, nodei)
    {
        surfaceScalarField phiOwn
        (
            nodesOwn_()[nodei].velocityAbscissae() & mesh.Sf()
        );

        surfaceScalarField phiNei
        (
            nodesNei_()[nodei].velocityAbscissae() & mesh.Sf()
        );

        // The fluxes the face nodes leave with, corrections included, where
        // the fluxes of the nodes are kept
        if (hasNodeFluxes())
        {
            facePointFluxes(nodei, phiOwn, phiNei);
        }

        const surfaceScalarField& wOwn = nodesOwn_()[nodei].weight();
        const surfaceScalarField& wNei = nodesNei_()[nodei].weight();

        forAll(owner, facei)
        {
            if
            (
                phiOwn[facei] > 0 && wOwn[facei] > smallM0_
             && wOwn[facei] >= presenceTolerance*wTotalOwn[facei]
            )
            {
                lambda[owner[facei]] =
                    max
                    (
                        lambda[owner[facei]],
                        deltaT*phiOwn[facei]/V[owner[facei]]
                    );
            }

            if
            (
                phiNei[facei] < 0 && wNei[facei] > smallM0_
             && wNei[facei] >= presenceTolerance*wTotalNei[facei]
            )
            {
                lambda[neighbour[facei]] =
                    max
                    (
                        lambda[neighbour[facei]],
                        -deltaT*phiNei[facei]/V[neighbour[facei]]
                    );
            }
        }

        forAll(mesh.boundary(), patchi)
        {
            const scalarField& phip = phiOwn.boundaryField()[patchi];
            const scalarField& wp = wOwn.boundaryField()[patchi];
            const scalarField& wTp = wTotalOwn.boundaryField()[patchi];
            const labelUList& faceCells = mesh.boundary()[patchi].faceCells();

            forAll(phip, facei)
            {
                if
                (
                    phip[facei] > 0 && wp[facei] > smallM0_
                 && wp[facei] >= presenceTolerance*wTp[facei]
                )
                {
                    const label celli = faceCells[facei];

                    lambda[celli] =
                        max(lambda[celli], deltaT*phip[facei]/V[celli]);
                }
            }
        }
    }

    return tlambda;
}


void Foam::velocityAdvection::zetaKinetic::demote()
{
    if (!hasNodeFluxes())
    {
        return;
    }

    const fvMesh& mesh = own_.mesh();
    const labelUList& owner = mesh.owner();
    const label nInternalFaces = mesh.nInternalFaces();
    const polyBoundaryMesh& patches = mesh.boundaryMesh();
    const cellList& cells = mesh.cells();
    const label nNodes = nodes_.size();

    PtrList<surfaceVelocityNode>& nodesOwn = nodesOwn_();
    PtrList<surfaceVelocityNode>& nodesNei = nodesNei_();

    const scalarField lambda(outflowShare());

    label nDemoted = 0;

    forAll(lambda, celli)
    {
        if
        (
            !reconstructed_[celli]
         || lambda[celli]*scalar(nFaces_[celli] + 1) <= 1 + 1e-10
        )
        {
            continue;
        }

        reconstructed_[celli] = false;
        demotedInStep_[celli] = true;
        nDemoted++;

        // The nodes of the cell on its side of every face
        for (const label facei : cells[celli])
        {
            label patchi = -1;
            label localFacei = facei;

            if (facei >= nInternalFaces)
            {
                patchi = patches.whichPatch(facei);

                if (patchi < 0 || !patches[patchi].coupled())
                {
                    continue;
                }

                localFacei = facei - patches[patchi].start();
            }

            const bool ownSide = patchi >= 0 || owner[facei] == celli;

            for (label nodei = 0; nodei < nNodes; nodei++)
            {
                surfaceVelocityNode& node =
                    ownSide ? nodesOwn[nodei] : nodesNei[nodei];

                surfaceScalarField& ratio =
                    ownSide ? sizeRatioOwn_[nodei] : sizeRatioNei_[nodei];

                PtrList<surfaceScalarField>& lagrange =
                    ownSide ? lagrangeOwn_ : lagrangeNei_;

                if (patchi < 0)
                {
                    node.weight()[facei] = nodes_[nodei].weight()[celli];

                    forAll(node.abscissae(), si)
                    {
                        node.abscissae()[si][facei] =
                            scalarForFaces(nodei, si)[celli];
                    }

                    ratio[facei] = 1;

                    for (label i = 0; i < nNodes; i++)
                    {
                        lagrange[nodei*nNodes + i][facei] =
                            (i == nodei) ? 1 : 0;
                    }
                }
                else
                {
                    node.weight().boundaryFieldRef()[patchi][localFacei] =
                        nodes_[nodei].weight()[celli];

                    forAll(node.abscissae(), si)
                    {
                        node.abscissae()[si]
                            .boundaryFieldRef()[patchi][localFacei] =
                            scalarForFaces(nodei, si)[celli];
                    }

                    ratio.boundaryFieldRef()[patchi][localFacei] = 1;

                    for (label i = 0; i < nNodes; i++)
                    {
                        lagrange[nodei*nNodes + i]
                            .boundaryFieldRef()[patchi][localFacei] =
                            (i == nodei) ? 1 : 0;
                    }
                }
            }
        }
    }

    reduce(nDemoted, sumOp<label>());

    if (nDemoted)
    {
        nDemotedCells_ += nDemoted;

        if (debug)
        {
            Info<< type() << ": " << nDemoted << " cells a node leaves "
                << "faster than the reconstruction allows take their own "
                << "nodes on their faces" << endl;
        }

        // The sides across the coupled faces, and the velocities of the
        // face nodes, which are those of the nodes again
        completeFaceNodes();
    }
}


void Foam::velocityAdvection::zetaKinetic::limitNodeFluxes
(
    const PtrList<volScalarField>& nodeVolumes,
    const volScalarField& alphaOld
)
{
    // The face nodes as the assembly will take them, a cell a node leaves
    // faster than the reconstruction allows demoted to its own nodes, so
    // that the bound is taken on the weights the moments are carried with
    demote();

    firstOrderKinetic::limitNodeFluxes(nodeVolumes, alphaOld);
}


void Foam::velocityAdvection::zetaKinetic::assembleMomentFluxes()
{
    // A cell a node leaves faster than the reconstruction allows takes
    // its own nodes on its faces, and the fluxes are left as they are
    demote();

    firstOrderKinetic::assembleMomentFluxes();
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::velocityAdvection::zetaKinetic::update()
{
    const fvMesh& mesh = own_.mesh();

    interpolateNodes();

    // The patches set the velocities of the face nodes on the boundary that
    // is not coupled, where the face nodes are the nodes of the cell
    updateBoundaryConditions();

    resetMomentFluxes();

    forAll(nodes_, nodei)
    {
        // The flux of the velocity of the node on the side of its cell on
        // the internal and coupled faces, the one the patches set elsewhere
        surfaceScalarField phiOwn
        (
            nodesOwn_()[nodei].velocityAbscissae() & mesh.Sf()
        );

        surfaceScalarField phiNei
        (
            nodesNei_()[nodei].velocityAbscissae() & mesh.Sf()
        );

        const surfaceScalarField phiNodeOwn(UNodeOwn_[nodei] & mesh.Sf());
        const surfaceScalarField phiNodeNei(UNodeNei_[nodei] & mesh.Sf());

        phiOwn.primitiveFieldRef() = phiNodeOwn.primitiveField();
        phiNei.primitiveFieldRef() = phiNodeNei.primitiveField();

        forAll(mesh.boundary(), patchi)
        {
            if (mesh.boundary()[patchi].coupled())
            {
                phiOwn.boundaryFieldRef()[patchi] =
                    phiNodeOwn.boundaryField()[patchi];

                phiNei.boundaryFieldRef()[patchi] =
                    phiNodeNei.boundaryField()[patchi];
            }
        }

        storeNodeFluxes(nodei, phiOwn, phiNei);
    }

    assembleMomentFluxes();
}


Foam::tmp<Foam::surfaceScalarField>
Foam::velocityAdvection::zetaKinetic::faceValue
(
    const label nodei,
    const PtrList<volScalarField>& qs,
    const surfaceScalarField& direction
) const
{
    const label nNodes = nodes_.size();

    // The face nodes of each side the flux of node i moves, each with the
    // weight L_i(x_j) that flux takes into its own, and the quantity of
    // its own node
    surfaceScalarField wqOwn
    (
        nodesOwn_()[0].weight()*interpolateOwn(0, qs[0])
       *lagrangeOwn_[nodei]
    );

    surfaceScalarField wqNei
    (
        nodesNei_()[0].weight()*interpolateNei(0, qs[0])
       *lagrangeNei_[nodei]
    );

    for (label j = 1; j < nNodes; j++)
    {
        wqOwn +=
            nodesOwn_()[j].weight()*interpolateOwn(j, qs[j])
           *lagrangeOwn_[j*nNodes + nodei];

        wqNei +=
            nodesNei_()[j].weight()*interpolateNei(j, qs[j])
           *lagrangeNei_[j*nNodes + nodei];
    }

    return sideValue(wqOwn, wqNei, direction);
}


void Foam::velocityAdvection::zetaKinetic::countedFractions
(
    const label nodei,
    const PtrList<volScalarField>& qs,
    surfaceScalarField& own,
    surfaceScalarField& nei
) const
{
    if (!hasNodeFluxes())
    {
        FatalErrorInFunction
            << "The counted fractions of a node of " << name_ << " are asked "
            << "for before the fluxes of the nodes are set." << nl
            << exit(FatalError);
    }

    const label nNodes = nodes_.size();

    // The face nodes of each side the flux of node i moves, each with the
    // weight L_i(x_j) that flux takes into its own, and the quantity of
    // its own node, each on the sides where its own flux is counted
    own = dimensionedScalar(own.dimensions(), Zero);
    nei = dimensionedScalar(nei.dimensions(), Zero);

    for (label j = 0; j < nNodes; j++)
    {
        surfaceScalarField sidesOwn
        (
            IOobject("sidesOwn", own.mesh().time().timeName(), own.mesh()),
            own.mesh(),
            dimensionedScalar(dimless, Zero)
        );
        surfaceScalarField sidesNei(sidesOwn);

        countedSides(j, sidesOwn, sidesNei);

        own +=
            sidesOwn*nodesOwn_()[j].weight()*interpolateOwn(j, qs[j])
           *lagrangeOwn_[j*nNodes + nodei];

        nei +=
            sidesNei*nodesNei_()[j].weight()*interpolateNei(j, qs[j])
           *lagrangeNei_[j*nNodes + nodei];
    }

    own.setOriented(false);
    nei.setOriented(false);
}


Foam::scalar Foam::velocityAdvection::zetaKinetic::realizableCo() const
{
    const scalar factor = realizableDeltaTFactor();

    if (factor >= GREAT)
    {
        return GREAT;
    }

    return CoNum()*factor;
}


Foam::scalar
Foam::velocityAdvection::zetaKinetic::realizableDeltaTFactor() const
{
    // The share a node takes out of a cell through a face is proportional
    // to the step, so the factor at which the largest reaches 1/(F + 1) is
    // the ratio of the two. A first-order cell is bounded by the Courant
    // number of the solver and is left out. A cell demoted in the step is
    // counted: it reconstructs at the next step, and left out it would let
    // the step grow past the bound and be demoted at every step
    const scalarField lambda(outflowShare());

    scalar ratio = GREAT;

    forAll(lambda, celli)
    {
        if
        (
            (reconstructed_[celli] || demotedInStep_[celli])
         && lambda[celli] > 0
        )
        {
            ratio =
                min
                (
                    ratio,
                    1/(scalar(nFaces_[celli] + 1)*lambda[celli])
                );
        }
    }

    reduce(ratio, minOp<scalar>());

    return ratio;
}


// ************************************************************************* //
