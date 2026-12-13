/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2018 by Alberto Passalacqua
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

#include "firstOrderKineticVelocityAdvection.H"
#include "fvcFlux.H"
#include "wedgeFvPatch.H"
#include "transform.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace velocityAdvection
{
    defineTypeNameAndDebug(firstOrderKinetic, 0);

    addToRunTimeSelectionTable
    (
        velocityMomentAdvection,
        firstOrderKinetic,
        dictionary
    );
}
}

const Foam::scalar
Foam::velocityAdvection::firstOrderKinetic::presenceTolerance = 1e-3;


// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * * //

namespace Foam
{

//- Give the owner side of the internal faces the value of the owner cell.
//  The upwind interpolation returns (P - N) + N there, which can differ
//  from P in the last digit
template<class Type>
static void setOwnerCellValues
(
    const GeometricField<Type, fvPatchField, volMesh>& vf,
    GeometricField<Type, fvsPatchField, surfaceMesh>& sf
)
{
    const labelUList& owner = vf.mesh().owner();

    forAll(owner, facei)
    {
        sf[facei] = vf[owner[facei]];
    }
}

}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::velocityAdvection::firstOrderKinetic::firstOrderKinetic
(
    const dictionary& dict,
    const velocityQuadratureApproximation& quadrature,
    const List<supportType>& supports
)
:
    velocityMomentAdvection(dict, quadrature, supports),
    weightScheme_("upwind"),
    scalarAbscissaeScheme_("upwind"),
    velocityAbscissaeScheme_("upwind"),
    limiterOwn_(),
    limiterNei_(),
    relinquished_(),
    nFluxesLimited_(0),
    weightsAtStart_(),
    scalarsAtStart_(),
    weightsAtStartIndex_(-1),
    nScalarsBounded_(0),
    nodeFluxesSet_(false)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::velocityAdvection::firstOrderKinetic::~firstOrderKinetic()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::velocityAdvection::firstOrderKinetic::interpolateNodes()
{
    const fvMesh& mesh = own_.mesh();

    IStringStream weightOwnLimiter(weightScheme_);
    IStringStream scalarAbscissaeOwnLimiter(scalarAbscissaeScheme_);
    IStringStream velocityAbscissaeOwnLimiter("upwind");

    tmp<surfaceInterpolationScheme<scalar>> weightOwnScheme
    (
        fvc::scheme<scalar>(own_, weightOwnLimiter)
    );

    tmp<surfaceInterpolationScheme<scalar>> scalarAbscissaeOwnScheme
    (
        fvc::scheme<scalar>
        (
            own_,
            scalarAbscissaeOwnLimiter
        )
    );

    tmp<surfaceInterpolationScheme<vector>> velocityAbscissaeOwnScheme
    (
        fvc::scheme<vector>
        (
            own_,
            velocityAbscissaeOwnLimiter
        )
    );

    IStringStream weightNeiLimiter(weightScheme_);
    IStringStream scalarAbscissaeNeiLimiter(scalarAbscissaeScheme_);
    IStringStream velocityAbscissaeNeiLimiter("upwind");

    tmp<surfaceInterpolationScheme<scalar>> weightNeiScheme
    (
        fvc::scheme<scalar>(nei_, weightNeiLimiter)
    );

    tmp<surfaceInterpolationScheme<scalar>> scalarAbscissaeNeiScheme
    (
        fvc::scheme<scalar>
        (
            nei_,
            scalarAbscissaeNeiLimiter
        )
    );

    tmp<surfaceInterpolationScheme<vector>> velocityAbscissaeNeiScheme
    (
        fvc::scheme<vector>
        (
            nei_,
            velocityAbscissaeNeiLimiter
        )
    );

    PtrList<surfaceVelocityNode>& nodesNei = nodesNei_();
    PtrList<surfaceVelocityNode>& nodesOwn = nodesOwn_();

    forAll(nodes_, nodei)
    {
        const volVelocityNode& node(nodes_[nodei]);
        surfaceVelocityNode& nodeNei(nodesNei[nodei]);
        surfaceVelocityNode& nodeOwn(nodesOwn[nodei]);

        const tmp<volScalarField> tweight(weightForFaces(nodei));

        nodeOwn.weight() = weightOwnScheme().interpolate(tweight());

        if (weightScheme_ == "upwind")
        {
            setOwnerCellValues(tweight(), nodeOwn.weight());
        }

        nodeOwn.velocityAbscissae() =
            velocityAbscissaeOwnScheme().interpolate(node.velocityAbscissae());

        setOwnerCellValues
        (
            node.velocityAbscissae(),
            nodeOwn.velocityAbscissae()
        );

        nodeNei.weight() = weightNeiScheme().interpolate(tweight());

        // A patch that carries the nodes of the cells sets the weights of
        // its faces afterwards. One that neither does nor lets its own
        // nodes enter keeps the weight of the patch on its faces, where
        // the reconstruction had that of the cell
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& patch = mesh.boundary()[patchi];

            if
            (
                !patch.coupled()
             && !isA<wedgeFvPatch>(patch)
             && !boundaries_[patchi].cellSide()
             && !boundaries_[patchi].patchNodesEnter()
            )
            {
                const scalarField& w = node.weight().boundaryField()[patchi];

                nodeOwn.weight().boundaryFieldRef()[patchi] = w;
                nodeNei.weight().boundaryFieldRef()[patchi] = w;
            }
        }

        nodeNei.velocityAbscissae() =
            velocityAbscissaeNeiScheme().interpolate(node.velocityAbscissae());

        // On a wedge face the two sides see the velocity of the cell
        // turned onto the face, as the liquid's does. With the velocity of
        // the cell as it is, the two wedge faces carry one state out and
        // in, with no net momentum, and the transport misses the
        // centripetal and Coriolis terms and the dilution of a radial
        // motion by the areas of the inner and outer faces of the cell
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& patch = mesh.boundary()[patchi];

            if (isA<wedgeFvPatch>(patch))
            {
                const tensor& faceT =
                    refCast<const wedgeFvPatch>(patch).faceT();

                const vectorField turned
                (
                    transform
                    (
                        faceT,
                        node.velocityAbscissae().boundaryField()[patchi]
                       .patchInternalField()
                    )
                );

                nodeOwn.velocityAbscissae().boundaryFieldRef()[patchi] =
                    turned;
                nodeNei.velocityAbscissae().boundaryFieldRef()[patchi] =
                    turned;

                // With the weight of the node of the cell, whose velocity
                // this is
                const scalarField w
                (
                    node.weight().boundaryField()[patchi]
                   .patchInternalField()
                );

                nodeOwn.weight().boundaryFieldRef()[patchi] = w;
                nodeNei.weight().boundaryFieldRef()[patchi] = w;
            }
        }

        forAll(node.abscissae(), cmpt)
        {
            nodeOwn.abscissae()[cmpt] =
                scalarAbscissaeOwnScheme().interpolate
                (
                    scalarForFaces(nodei, cmpt)
                );

            if (scalarAbscissaeScheme_ == "upwind")
            {
                setOwnerCellValues
                (
                    scalarForFaces(nodei, cmpt),
                    nodeOwn.abscissae()[cmpt]
                );
            }

            nodeNei.abscissae()[cmpt] =
                scalarAbscissaeNeiScheme().interpolate
                (
                    scalarForFaces(nodei, cmpt)
                );

            // Where a patch carries the nodes of the cells, the scalars of
            // its faces are the cells' too. The boundary values of a node
            // are the inversion of the moments of the patch, which need
            // not hold a size on the node the cell holds it on: left on
            // the faces, they would meet the weight of another node. The
            // patch then sets what enters through it
            forAll(mesh.boundary(), patchi)
            {
                if
                (
                    boundaries_[patchi].cellSide()
                 || isA<wedgeFvPatch>(mesh.boundary()[patchi])
                )
                {
                    const scalarField a
                    (
                        scalarForFaces(nodei, cmpt).boundaryField()[patchi]
                       .patchInternalField()
                    );

                    nodeOwn.abscissae()[cmpt].boundaryFieldRef()[patchi] = a;
                    nodeNei.abscissae()[cmpt].boundaryFieldRef()[patchi] = a;
                }
            }
        }
    }
}


Foam::tmp<Foam::volScalarField>
Foam::velocityAdvection::firstOrderKinetic::weightForFaces
(
    const label nodei
) const
{
    const volScalarField& weight = nodes_[nodei].weight();

    // No slope is taken where each side takes the value of its cell
    if (weightScheme_ == "upwind")
    {
        return weight;
    }

    // A reconstruction takes the slope of the weight in a boundary cell
    // from the boundary value, the node of the patch. That node is the
    // neighbour of the cell only where it enters through the faces.
    // Elsewhere the outer side holds the node of the cell, returned or
    // mirrored, or nothing, and the boundary takes the weight of the cell:
    // a slope of nil
    const fvMesh& mesh = own_.mesh();

    tmp<volScalarField> tweight
    (
        new volScalarField
        (
            IOobject
            (
                IOobject::groupName("weightForFaces", weight.name()),
                mesh.time().timeName(),
                mesh,
                IOobject::NO_READ,
                IOobject::NO_WRITE,
                false
            ),
            weight
        )
    );

    volScalarField::Boundary& bf = tweight.ref().boundaryFieldRef();

    forAll(bf, patchi)
    {
        const fvPatch& patch = mesh.boundary()[patchi];

        if
        (
            !patch.coupled()
         && (
                !boundaries_[patchi].patchNodesEnter()
             || isA<wedgeFvPatch>(patch)
            )
        )
        {
            bf[patchi] == bf[patchi].patchInternalField();
        }
    }

    return tweight;
}


void Foam::velocityAdvection::firstOrderKinetic::currentSides
(
    const label nodei,
    tmp<surfaceScalarField>& wOwn,
    tmp<surfaceScalarField>& wNei,
    tmp<surfaceVectorField>& UOwn,
    tmp<surfaceVectorField>& UNei
) const
{
    // What the next update carries: interpolated as interpolateNodes does,
    // with the inner side of the boundary as the patches leave it. The
    // faces of the last update belong to the nodes before their inversion,
    // which may hold a size on another node
    const fvMesh& mesh = own_.mesh();
    const volVelocityNode& node = nodes_[nodei];

    IStringStream weightOwnLimiter(weightScheme_);
    IStringStream weightNeiLimiter(weightScheme_);
    IStringStream velocityOwnLimiter("upwind");
    IStringStream velocityNeiLimiter("upwind");

    const tmp<volScalarField> tweight(weightForFaces(nodei));

    wOwn = fvc::scheme<scalar>(own_, weightOwnLimiter)().interpolate
    (
        tweight()
    );
    wNei = fvc::scheme<scalar>(nei_, weightNeiLimiter)().interpolate
    (
        tweight()
    );
    UOwn = fvc::scheme<vector>(own_, velocityOwnLimiter)().interpolate
    (
        node.velocityAbscissae()
    );
    UNei = fvc::scheme<vector>(nei_, velocityNeiLimiter)().interpolate
    (
        node.velocityAbscissae()
    );

    if (weightScheme_ == "upwind")
    {
        setOwnerCellValues(tweight(), wOwn.ref());
    }

    setOwnerCellValues(node.velocityAbscissae(), UOwn.ref());

    // The inner side of the boundary faces, as the patches leave it: the
    // node of the cell where a patch carries it, turned on a wedge, at
    // rest where none leaves; elsewhere the node of the patch
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& patch = mesh.boundary()[patchi];

        if (patch.coupled())
        {
            continue;
        }

        const bool wedge = isA<wedgeFvPatch>(patch);

        if (boundaries_[patchi].cellSide() || wedge)
        {
            vectorField U
            (
                node.velocityAbscissae().boundaryField()[patchi]
               .patchInternalField()
            );

            if (wedge)
            {
                U = transform(refCast<const wedgeFvPatch>(patch).faceT(), U);
            }

            const scalarField w
            (
                node.weight().boundaryField()[patchi].patchInternalField()
            );

            wOwn.ref().boundaryFieldRef()[patchi] = w;
            wNei.ref().boundaryFieldRef()[patchi] = w;
            UOwn.ref().boundaryFieldRef()[patchi] = U;
            UNei.ref().boundaryFieldRef()[patchi] = U;
        }
        else if (!boundaries_[patchi].patchNodesEnter())
        {
            // The weight of the patch, as interpolateNodes leaves it
            const scalarField& w = node.weight().boundaryField()[patchi];

            wOwn.ref().boundaryFieldRef()[patchi] = w;
            wNei.ref().boundaryFieldRef()[patchi] = w;
        }

        if (!boundaries_[patchi].outflow())
        {
            UOwn.ref().boundaryFieldRef()[patchi] = Zero;
            UNei.ref().boundaryFieldRef()[patchi] = Zero;
        }
    }
}


Foam::scalar
Foam::velocityAdvection::firstOrderKinetic::realizableCo() const
{
    return min(velocityDeltaTFactor(), scalar(1));
}


Foam::scalar
Foam::velocityAdvection::firstOrderKinetic::realizableDeltaTFactor() const
{
    // Where a solver sets the fluxes of the nodes, the condition of the
    // scheme, that no cell loses more of a node than it holds, is on those
    // fluxes, which are not those of the velocity abscissae: the outflow
    // rate of the fractions the solver sets its step on, which
    // limitNodeFluxes enforces within the step
    if (nodeFluxesSet_)
    {
        return GREAT;
    }

    return velocityDeltaTFactor();
}


Foam::scalar
Foam::velocityAdvection::firstOrderKinetic::velocityDeltaTFactor() const
{
    // The condition of the scheme: over a step no cell loses more of a node
    // than it holds, the volume the velocity of the node carries out of
    // the cell, through the faces where it points out, no more than the
    // volume of the cell. The factor on the present step at which the
    // fastest cell meets it, not capped at one, so that the step may grow
    // up to it. Measured on the nodes as they are, which the next update
    // carries; exact where the inner side of a face is the node of its
    // cell
    const fvMesh& mesh = own_.mesh();
    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const scalarField& V = mesh.V();
    const scalar deltaT = mesh.time().deltaTValue();

    scalar factor = GREAT;

    forAll(nodes_, nodei)
    {
        tmp<surfaceScalarField> wOwn;
        tmp<surfaceScalarField> wNei;
        tmp<surfaceVectorField> UOwn;
        tmp<surfaceVectorField> UNei;

        currentSides(nodei, wOwn, wNei, UOwn, UNei);

        const surfaceScalarField phiOwn(UOwn() & mesh.Sf());
        const surfaceScalarField phiNei(UNei() & mesh.Sf());

        scalarField out(mesh.nCells(), Zero);

        forAll(owner, facei)
        {
            out[owner[facei]] += max(phiOwn[facei], scalar(0));
            out[neighbour[facei]] -= min(phiNei[facei], scalar(0));
        }

        // Through the boundary, the flux of the inner side of the faces
        forAll(mesh.boundary(), patchi)
        {
            const labelUList& faceCells = mesh.boundary()[patchi].faceCells();
            const scalarField& phip = phiOwn.boundaryField()[patchi];

            forAll(phip, facei)
            {
                out[faceCells[facei]] += max(phip[facei], scalar(0));
            }
        }

        // A cell that does not hold the node, or that the node does not
        // leave, has nothing to lose
        const scalarField& w = nodes_[nodei].weight();

        forAll(out, celli)
        {
            if (w[celli] > 0 && out[celli] > 0)
            {
                factor = min(factor, V[celli]/(out[celli]*deltaT));
            }
        }
    }

    reduce(factor, minOp<scalar>());

    return factor;
}

Foam::scalar Foam::velocityAdvection::firstOrderKinetic::CoNum() const
{
    scalar CoNum = 0.0;
    const fvMesh& mesh = own_.mesh();
    forAll(nodes_, nodei)
    {
        CoNum =
            max
            (
                CoNum,
                0.5*gMax
                (
                    fvc::surfaceSum
                    (
                        mag(fvc::flux(nodes_[nodei].velocityAbscissae()))
                    )().primitiveField()/mesh.V().field()
                )*mesh.time().deltaTValue()
            );
    }

    return CoNum;
}

void Foam::velocityAdvection::firstOrderKinetic::resetMomentFluxes()
{
    forAll(divMoments_, divi)
    {
        divMoments_[divi] =
            dimensionedScalar
            (
                "0",
                moments_[divi].dimensions()/dimTime,
                Zero
            );

        momentFluxes_[divi] =
            dimensionedScalar
            (
                "0",
                moments_[divi].dimensions()*dimVolume/dimTime,
                Zero
            );
    }
}


void Foam::velocityAdvection::firstOrderKinetic::addNodeToMomentFluxes
(
    const label nodei,
    const surfaceScalarField& phiOwn,
    const surfaceScalarField& phiNei
)
{
    const dimensionedScalar zeroPhi("zero", dimVolume/dimTime, Zero);

    const labelList& scalarIndexes = nodes_[0].scalarIndexes();
    const labelList& velocityIndexes = nodes_[0].velocityIndexes();

    const surfaceVelocityNode& nodeNei(nodesNei_()[nodei]);
    const surfaceVelocityNode& nodeOwn(nodesOwn_()[nodei]);

    const surfaceScalarField& weightOwn = nodeOwn.weight();
    const surfaceScalarField& weightNei = nodeNei.weight();

    const PtrList<surfaceScalarField>& scalarAbscissaeOwn =
        nodeOwn.abscissae();

    const PtrList<surfaceScalarField>& scalarAbscissaeNei =
        nodeNei.abscissae();

    const surfaceVectorField& UOwn = nodeOwn.velocityAbscissae();
    const surfaceVectorField& UNei = nodeNei.velocityAbscissae();

    forAll(divMoments_, divi)
    {
        const labelList& momentOrder = momentOrders_[divi];

        surfaceScalarField momentCmptOwn(weightOwn);
        surfaceScalarField momentCmptNei(weightNei);

        // The moment is the weight times the abscissa of each coordinate
        // raised to its own order. The dimensions of the accumulator are
        // reset on the way because that order varies from one moment to
        // the next, which the dimension check of a field cannot express.
        forAll(scalarIndexes, cmpti)
        {
            const label cmpt = scalarIndexes[cmpti];
            const label cmptMomentOrder = momentOrder[cmpt];

            if (cmptMomentOrder > 0)
            {
                const surfaceScalarField& abscissaOwnCmpt =
                    scalarAbscissaeOwn[cmpti];

                const surfaceScalarField& abscissaNeiCmpt =
                    scalarAbscissaeNei[cmpti];

                tmp<surfaceScalarField> mOwnPow =
                    momentCmptOwn*pow(abscissaOwnCmpt, cmptMomentOrder);

                tmp<surfaceScalarField> mNeiPow =
                    momentCmptNei*pow(abscissaNeiCmpt, cmptMomentOrder);

                momentCmptOwn.dimensions().reset(mOwnPow().dimensions());
                momentCmptOwn == mOwnPow;

                momentCmptNei.dimensions().reset(mNeiPow().dimensions());
                momentCmptNei == mNeiPow;
            }
        }

        forAll(velocityIndexes, cmpti)
        {
            const label cmpt = velocityIndexes[cmpti];
            const label cmptMomentOrder = momentOrder[cmpt];

            if (cmptMomentOrder > 0)
            {
                tmp<surfaceScalarField> abscissaOwnCmpt =
                    UOwn.component(cmpti);

                tmp<surfaceScalarField> abscissaNeiCmpt =
                    UNei.component(cmpti);

                tmp<surfaceScalarField> mOwnPow =
                    momentCmptOwn*pow(abscissaOwnCmpt, cmptMomentOrder);

                tmp<surfaceScalarField> mNeiPow =
                    momentCmptNei*pow(abscissaNeiCmpt, cmptMomentOrder);

                momentCmptOwn.dimensions().reset(mOwnPow().dimensions());
                momentCmptOwn == mOwnPow;

                momentCmptNei.dimensions().reset(mNeiPow().dimensions());
                momentCmptNei == mNeiPow;
            }
        }

        // The flux of the moment the node carries: what leaves each cell
        // with the face node of its side, and the divergence the transport
        // takes of it
        const surfaceScalarField momentFlux
        (
            momentCmptOwn*max(phiOwn, zeroPhi)
          + momentCmptNei*min(phiNei, zeroPhi)
        );

        momentFluxes_[divi] += momentFlux;
        divMoments_[divi] += fvc::surfaceIntegrate(momentFlux);
    }
}


void Foam::velocityAdvection::firstOrderKinetic::facePointFluxes
(
    const label nodei,
    surfaceScalarField& phiOwn,
    surfaceScalarField& phiNei
) const
{
    phiOwn = phiOwn_[nodei];
    phiNei = phiNei_[nodei];

    applyLimiters(nodei, phiOwn, phiNei);
}


void Foam::velocityAdvection::firstOrderKinetic::applyLimiters
(
    const label nodei,
    surfaceScalarField& phiOwn,
    surfaceScalarField& phiNei
) const
{
    if (!limiterOwn_.size())
    {
        return;
    }

    const surfaceScalarField& lOwn = limiterOwn_[nodei];
    const surfaceScalarField& lNei = limiterNei_[nodei];

    // The factor of the cell a flux leaves, on both sides where they
    // point the same way, so that a face whose two sides see one flux
    // keeps seeing one
    auto apply =
        [](scalar& own, scalar& nei, const scalar fOwn, const scalar fNei)
    {
        if (own > 0)
        {
            own *= fOwn;

            if (nei > 0)
            {
                nei *= fOwn;
            }
        }

        if (nei < 0)
        {
            nei *= fNei;

            if (own < 0)
            {
                own *= fNei;
            }
        }
    };

    forAll(phiOwn, facei)
    {
        apply(phiOwn[facei], phiNei[facei], lOwn[facei], lNei[facei]);
    }

    forAll(phiOwn.boundaryField(), patchi)
    {
        scalarField& ownp = phiOwn.boundaryFieldRef()[patchi];
        scalarField& neip = phiNei.boundaryFieldRef()[patchi];
        const scalarField& lOwnp = lOwn.boundaryField()[patchi];
        const scalarField& lNeip = lNei.boundaryField()[patchi];

        forAll(ownp, facei)
        {
            apply(ownp[facei], neip[facei], lOwnp[facei], lNeip[facei]);
        }
    }
}


void Foam::velocityAdvection::firstOrderKinetic::keepWeightsAtStart()
{
    const label timeIndex = own_.mesh().time().timeIndex();

    if (timeIndex == weightsAtStartIndex_)
    {
        return;
    }

    weightsAtStartIndex_ = timeIndex;
    weightsAtStart_.setSize(nodes_.size());

    const label nScalars = nodes_.size() ? nodes_[0].abscissae().size() : 0;
    scalarsAtStart_.clear();
    scalarsAtStart_.setSize(nodes_.size()*nScalars);

    forAll(nodes_, nodei)
    {
        weightsAtStart_[nodei] = nodes_[nodei].weight().primitiveField();

        for (label si = 0; si < nScalars; si++)
        {
            scalarsAtStart_.set
            (
                nodei*nScalars + si,
                new volScalarField(nodes_[nodei].abscissae()[si])
            );
        }
    }
}


const Foam::volScalarField&
Foam::velocityAdvection::firstOrderKinetic::scalarForFaces
(
    const label nodei,
    const label cmpt
) const
{
    const label nScalars = nodes_[0].abscissae().size();

    if
    (
        cmpt > 0
     && weightsAtStartIndex_ == own_.mesh().time().timeIndex()
     && scalarsAtStart_.size() == nodes_.size()*nScalars
    )
    {
        return scalarsAtStart_[nodei*nScalars + cmpt];
    }

    return nodes_[nodei].abscissae()[cmpt];
}


void Foam::velocityAdvection::firstOrderKinetic::boundConditionedScalars()
{
    nScalarsBounded_ = 0;

    const label nNodes = nodes_.size();
    const label nScalars = nNodes ? nodes_[0].abscissae().size() : 0;

    const fvMesh& mesh = own_.mesh();

    // The value a node leaves a cell with on a face is drawn towards the
    // one the cell held at the start of the step, by one factor per cell,
    // node and scalar, as far as needed for what the cell is left with, and
    // what enters it, to stay within the range of what it and its
    // neighbours held and of what enters. A face value reconstructed or
    // taken from the end of the step differs from what the cell held, and
    // a cell draining through such faces keeps the difference in less and
    // less mass. Two passes, the second on the faces the first drew.

    // Nothing to bound without a scalar conditioned on the size, and
    // nothing to bound against where the start of the step is not kept
    if
    (
        nScalars < 2
     || !hasNodeFluxes()
     || weightsAtStartIndex_ != mesh.time().timeIndex()
     || scalarsAtStart_.size() != nNodes*nScalars
    )
    {
        return;
    }

    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const scalar deltaT = mesh.time().deltaTValue();
    const scalarField& V = mesh.V();
    const label nCells = mesh.nCells();

    PtrList<surfaceVelocityNode>& nodesOwn = nodesOwn_();
    PtrList<surfaceVelocityNode>& nodesNei = nodesNei_();

    boolList bounded(nCells, false);

    forAll(nodes_, nodei)
    {
        // The mass of the node every face carries on each side, on the
        // face-point fluxes with their limiters: the weight of the face
        // node times the mass of one of its bubbles times the flux
        surfaceScalarField phiOwn(phiOwn_[nodei]);
        surfaceScalarField phiNei(phiNei_[nodei]);
        facePointFluxes(nodei, phiOwn, phiNei);

        const surfaceScalarField& wOwn = nodesOwn[nodei].weight();
        const surfaceScalarField& wNei = nodesNei[nodei].weight();
        const surfaceScalarField& mOwn = nodesOwn[nodei].abscissae()[0];
        const surfaceScalarField& mNei = nodesNei[nodei].abscissae()[0];

        const scalarField GOwn
        (
            wOwn.primitiveField()*mOwn.primitiveField()*phiOwn.primitiveField()
        );
        const scalarField GNei
        (
            wNei.primitiveField()*mNei.primitiveField()*phiNei.primitiveField()
        );

        // The mass of the node every cell held at the start of the step
        const scalarField held
        (
            Foam::max(weightsAtStart_[nodei], scalar(0))
           *Foam::max
            (
                scalarsAtStart_[nodei*nScalars].primitiveField(),
                scalar(0)
            )
           *V
        );

        for (label si = 1; si < nScalars; si++)
        {
            const volScalarField& hStart = scalarsAtStart_[nodei*nScalars + si];
            const scalarField& h0 = hStart.primitiveField();

            surfaceScalarField& hOwn = nodesOwn[nodei].abscissae()[si];
            surfaceScalarField& hNei = nodesNei[nodei].abscissae()[si];

            // The values the faces were set with, which the factors draw
            // from on every pass
            const surfaceScalarField hOwnSet(hOwn);
            const surfaceScalarField hNeiSet(hNei);

            volScalarField lambda
            (
                IOobject
                (
                    IOobject::groupName("scalarBound", name_),
                    mesh.time().timeName(),
                    mesh
                ),
                mesh,
                dimensionedScalar(dimless, 1)
            );

            for (label pass = 0; pass < 2; pass++)
            {
                scalarField out(nCells, Zero);
                scalarField in(nCells, Zero);
                scalarField inScalar(nCells, Zero);
                scalarField excess(nCells, Zero);

                // The bounds of every cell: what it held, what every
                // neighbour held, and what enters it
                scalarField hMin(h0);
                scalarField hMax(h0);

                forAll(owner, facei)
                {
                    const label o = owner[facei];
                    const label n = neighbour[facei];

                    hMin[o] = Foam::min(hMin[o], h0[n]);
                    hMax[o] = Foam::max(hMax[o], h0[n]);
                    hMin[n] = Foam::min(hMin[n], h0[o]);
                    hMax[n] = Foam::max(hMax[n], h0[o]);
                }

                forAll(mesh.boundary(), patchi)
                {
                    const fvPatch& patch = mesh.boundary()[patchi];

                    if (!patch.coupled())
                    {
                        continue;
                    }

                    const labelUList& faceCells = patch.faceCells();
                    const scalarField hAcross
                    (
                        hStart.boundaryField()[patchi].patchNeighbourField()
                    );

                    forAll(faceCells, facei)
                    {
                        const label c = faceCells[facei];
                        hMin[c] = Foam::min(hMin[c], hAcross[facei]);
                        hMax[c] = Foam::max(hMax[c], hAcross[facei]);
                    }
                }

                // A node leaving a cell with the scalar of a face, and
                // one entering a cell with it, on the sides the transport
                // carries: that of a cell where its flux points out of it
                auto leave = [&](const label c, const scalar G, const scalar h)
                {
                    out[c] += G;
                    excess[c] += G*(h0[c] - h);
                };

                auto enter = [&](const label c, const scalar G, const scalar h)
                {
                    in[c] += G;
                    inScalar[c] += G*h;
                    hMin[c] = Foam::min(hMin[c], h);
                    hMax[c] = Foam::max(hMax[c], h);
                };

                forAll(owner, facei)
                {
                    const label o = owner[facei];
                    const label n = neighbour[facei];

                    if (GOwn[facei] > 0)
                    {
                        leave(o, GOwn[facei], hOwn[facei]);
                        enter(n, GOwn[facei], hOwn[facei]);
                    }

                    if (GNei[facei] < 0)
                    {
                        leave(n, -GNei[facei], hNei[facei]);
                        enter(o, -GNei[facei], hNei[facei]);
                    }
                }

                forAll(mesh.boundary(), patchi)
                {
                    const fvPatch& patch = mesh.boundary()[patchi];
                    const labelUList& faceCells = patch.faceCells();

                    const scalarField GOwnp
                    (
                        wOwn.boundaryField()[patchi]
                       *mOwn.boundaryField()[patchi]
                       *phiOwn.boundaryField()[patchi]
                    );
                    const scalarField GNeip
                    (
                        wNei.boundaryField()[patchi]
                       *mNei.boundaryField()[patchi]
                       *phiNei.boundaryField()[patchi]
                    );
                    const scalarField& hOwnp = hOwn.boundaryField()[patchi];
                    const scalarField& hNeip = hNei.boundaryField()[patchi];

                    forAll(faceCells, facei)
                    {
                        const label c = faceCells[facei];

                        if (GOwnp[facei] > 0)
                        {
                            leave(c, GOwnp[facei], hOwnp[facei]);
                        }

                        if (GNeip[facei] < 0)
                        {
                            enter(c, -GNeip[facei], hNeip[facei]);
                        }
                    }
                }

                // The factor of every cell: what the cell is left with
                // and what enters it, a combination within the bounds,
                // less the excess the faces it drains through carry, which
                // may take it out of them by no more than the bounds allow
                forAll(out, celli)
                {
                    if (out[celli] <= 0 || excess[celli] == 0)
                    {
                        continue;
                    }

                    const scalar remaining =
                        Foam::max(held[celli] - deltaT*out[celli], scalar(0));
                    const scalar total = remaining + deltaT*in[celli];

                    if (total <= VSMALL)
                    {
                        lambda[celli] = 0;
                        continue;
                    }

                    const scalar within =
                        remaining*h0[celli] + deltaT*inScalar[celli];
                    const scalar E = deltaT*excess[celli];
                    const scalar lo = hMin[celli]*total - within;
                    const scalar hi = hMax[celli]*total - within;

                    if (E > hi)
                    {
                        lambda[celli] *= Foam::max(hi, scalar(0))/E;
                    }
                    else if (E < lo)
                    {
                        lambda[celli] *= Foam::min(lo, scalar(0))/E;
                    }
                }

                lambda.correctBoundaryConditions();

                // The faces a bounded cell drains through take the value
                // the cell held plus the factor of the difference; those
                // of the other cells keep the value they were set with
                forAll(owner, facei)
                {
                    const label o = owner[facei];
                    const label n = neighbour[facei];

                    if (GOwn[facei] > 0 && lambda[o] < 1)
                    {
                        hOwn[facei] =
                            h0[o] + lambda[o]*(hOwnSet[facei] - h0[o]);
                    }

                    if (GNei[facei] < 0 && lambda[n] < 1)
                    {
                        hNei[facei] =
                            h0[n] + lambda[n]*(hNeiSet[facei] - h0[n]);
                    }
                }

                forAll(mesh.boundary(), patchi)
                {
                    const fvPatch& patch = mesh.boundary()[patchi];
                    const labelUList& faceCells = patch.faceCells();

                    const scalarField GOwnp
                    (
                        wOwn.boundaryField()[patchi]
                       *mOwn.boundaryField()[patchi]
                       *phiOwn.boundaryField()[patchi]
                    );
                    const scalarField GNeip
                    (
                        wNei.boundaryField()[patchi]
                       *mNei.boundaryField()[patchi]
                       *phiNei.boundaryField()[patchi]
                    );

                    scalarField& hOwnp = hOwn.boundaryFieldRef()[patchi];
                    scalarField& hNeip = hNei.boundaryFieldRef()[patchi];
                    const scalarField& hOwnSetp =
                        hOwnSet.boundaryField()[patchi];
                    const scalarField& hNeiSetp =
                        hNeiSet.boundaryField()[patchi];

                    if (patch.coupled())
                    {
                        const scalarField hAcross
                        (
                            hStart.boundaryField()[patchi].patchNeighbourField()
                        );
                        const scalarField lambdaAcross
                        (
                            lambda.boundaryField()[patchi].patchNeighbourField()
                        );

                        forAll(faceCells, facei)
                        {
                            const label c = faceCells[facei];

                            if (GOwnp[facei] > 0 && lambda[c] < 1)
                            {
                                hOwnp[facei] =
                                    h0[c]
                                  + lambda[c]*(hOwnSetp[facei] - h0[c]);
                            }

                            if (GNeip[facei] < 0 && lambdaAcross[facei] < 1)
                            {
                                hNeip[facei] =
                                    hAcross[facei]
                                  + lambdaAcross[facei]
                                   *(hNeiSetp[facei] - hAcross[facei]);
                            }
                        }
                    }
                    else
                    {
                        forAll(faceCells, facei)
                        {
                            const label c = faceCells[facei];

                            if (GOwnp[facei] > 0 && lambda[c] < 1)
                            {
                                hOwnp[facei] =
                                    h0[c]
                                  + lambda[c]*(hOwnSetp[facei] - h0[c]);
                            }
                        }
                    }
                }
            }

            forAll(lambda, celli)
            {
                if (lambda[celli] < 1)
                {
                    bounded[celli] = true;
                }
            }
        }
    }

    forAll(bounded, celli)
    {
        if (bounded[celli])
        {
            nScalarsBounded_++;
        }
    }
}


// The share of what a cell holds of a node that a limited flux leaves in it,
// so that what is left is the node and not the round-off of a difference
static const Foam::scalar outflowLeft = 1e-6;


void Foam::velocityAdvection::firstOrderKinetic::limitNodeFluxes
(
    const PtrList<volScalarField>& nodeVolumes,
    const volScalarField& alphaOld
)
{
    const fvMesh& mesh = own_.mesh();
    const labelUList& owner = mesh.owner();
    const labelUList& neighbour = mesh.neighbour();
    const scalar deltaT = mesh.time().deltaTValue();
    const scalarField& V = mesh.V();
    const label nNodes = nodes_.size();

    if (!hasNodeFluxes())
    {
        FatalErrorInFunction
            << "The fluxes of the nodes of " << name_ << " are limited "
            << "before they are set." << nl << exit(FatalError);
    }

    // The fluxes as set, nothing limited yet
    forAll(limiterOwn_, nodei)
    {
        limiterOwn_[nodei] = dimensionedScalar(dimless, 1);
        limiterNei_[nodei] = dimensionedScalar(dimless, 1);
    }

    relinquished_() = dimensionedScalar(dimVolume/dimTime, Zero);
    nFluxesLimited_ = 0;

    // A face whose two sides see one flux of a node, the gas being the
    // phase itself there, is bounded as any other, and its two sides keep
    // one flux: applyLimiters multiplies both by the factor of the cell the
    // flux leaves. Left unbounded, the correctors of one step can drain a
    // cell to a negative zero-order moment.

    // The face-point fluxes of every node, and the weight and the volume
    // they carry on each side
    PtrList<surfaceScalarField> phiOwns(nNodes);
    PtrList<surfaceScalarField> phiNeis(nNodes);
    PtrList<surfaceScalarField> vOwns(nNodes);
    PtrList<surfaceScalarField> vNeis(nNodes);

    forAll(nodes_, nodei)
    {
        phiOwns.set(nodei, new surfaceScalarField(phiOwn_[nodei]));
        phiNeis.set(nodei, new surfaceScalarField(phiNei_[nodei]));
        facePointFluxes(nodei, phiOwns[nodei], phiNeis[nodei]);

        vOwns.set
        (
            nodei,
            new surfaceScalarField
            (
                nodesOwn_()[nodei].weight()
               *interpolateOwn(nodei, nodeVolumes[nodei])
            )
        );

        vNeis.set
        (
            nodei,
            new surfaceScalarField
            (
                nodesNei_()[nodei].weight()
               *interpolateNei(nodei, nodeVolumes[nodei])
            )
        );
    }

    // What the cell holds of a node at the start of the step, where kept
    const bool kept =
        weightsAtStartIndex_ == mesh.time().timeIndex()
     && weightsAtStart_.size() == nNodes;

    // First sweep: the weight of every node leaving every cell, against
    // what the cell holds of it; and the volume of all the nodes leaving
    // and entering every cell
    volScalarField mu
    (
        IOobject
        (
            IOobject::groupName("inflowLimiter", name_),
            mesh.time().timeName(),
            mesh
        ),
        mesh,
        dimensionedScalar(dimless, 1)
    );

    PtrList<volScalarField> lambdas(nNodes);
    scalarField inVolume(mesh.nCells(), Zero);
    scalarField outVolume(mesh.nCells(), Zero);

    forAll(nodes_, nodei)
    {
        lambdas.set
        (
            nodei,
            new volScalarField
            (
                IOobject
                (
                    IOobject::groupName("outflowLimiter", name_),
                    mesh.time().timeName(),
                    mesh
                ),
                mesh,
                dimensionedScalar(dimless, 1)
            )
        );

        volScalarField& lambda = lambdas[nodei];
        const surfaceScalarField& phiOwn = phiOwns[nodei];
        const surfaceScalarField& phiNei = phiNeis[nodei];
        const surfaceScalarField& wOwn = nodesOwn_()[nodei].weight();
        const surfaceScalarField& wNei = nodesNei_()[nodei].weight();
        const surfaceScalarField& vOwn = vOwns[nodei];
        const surfaceScalarField& vNei = vNeis[nodei];

        const scalarField w
        (
            kept
          ? weightsAtStart_[nodei]
          : scalarField(nodes_[nodei].weight().primitiveField())
        );

        scalarField outWeight(mesh.nCells(), Zero);

        forAll(owner, facei)
        {

            if (phiOwn[facei] > 0)
            {
                outWeight[owner[facei]] += wOwn[facei]*phiOwn[facei];
                outVolume[owner[facei]] += vOwn[facei]*phiOwn[facei];
                inVolume[neighbour[facei]] += vOwn[facei]*phiOwn[facei];
            }

            if (phiNei[facei] < 0)
            {
                outWeight[neighbour[facei]] -= wNei[facei]*phiNei[facei];
                outVolume[neighbour[facei]] -= vNei[facei]*phiNei[facei];
                inVolume[owner[facei]] -= vNei[facei]*phiNei[facei];
            }
        }

        // Through the boundary where a node leaves for good, the patches
        // the solver corrects the flux on, and across the processors: a
        // reflective patch returns what leaves, a wall nothing, and what
        // enters through a patch is what the patch gives
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& patch = mesh.boundary()[patchi];

            if (!patch.coupled() && !correctable(patchi))
            {
                continue;
            }

            const labelUList& faceCells = patch.faceCells();
            const scalarField& phip = phiOwn.boundaryField()[patchi];
            const scalarField& wp = wOwn.boundaryField()[patchi];
            const scalarField& vp = vOwn.boundaryField()[patchi];
            const scalarField& phiNeip = phiNei.boundaryField()[patchi];
            const scalarField& vNeip = vNei.boundaryField()[patchi];

            forAll(phip, facei)
            {

                if (phip[facei] > 0)
                {
                    outWeight[faceCells[facei]] += wp[facei]*phip[facei];
                    outVolume[faceCells[facei]] += vp[facei]*phip[facei];
                }

                if (patch.coupled() && phiNeip[facei] < 0)
                {
                    inVolume[faceCells[facei]] -= vNeip[facei]*phiNeip[facei];
                }
            }
        }

        forAll(outWeight, celli)
        {
            const scalar held = Foam::max(w[celli], scalar(0))*V[celli];

            // Limited wherever the step would leave the cell less than
            // outflowLeft of the node it holds, to leaving it that much
            if (outWeight[celli]*deltaT > (1 - outflowLeft)*held)
            {
                lambda[celli] =
                    (1 - outflowLeft)*held/(outWeight[celli]*deltaT);
            }
        }

        lambda.correctBoundaryConditions();
    }

    // No second sweep on the space a cell has: the gas is compressible
    // and the space is the pressure's to keep. As a bound it cuts the gas
    // entering a cell full of gas by the compression of a step, and hands
    // that volume to the liquid.
    mu.correctBoundaryConditions();

    // The factor of every face: of the node leaving the cell of its side
    // and of all the nodes entering the cell across, the smaller
    forAll(nodes_, nodei)
    {
        const volScalarField& lambda = lambdas[nodei];
        surfaceScalarField& lOwn = limiterOwn_[nodei];
        surfaceScalarField& lNei = limiterNei_[nodei];

        forAll(owner, facei)
        {

            lOwn[facei] = Foam::min(lambda[owner[facei]], mu[neighbour[facei]]);
            lNei[facei] = Foam::min(lambda[neighbour[facei]], mu[owner[facei]]);
        }

        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& patch = mesh.boundary()[patchi];

            if (!patch.coupled() && !correctable(patchi))
            {
                continue;
            }

            const labelUList& faceCells = patch.faceCells();
            scalarField& lOwnp = lOwn.boundaryFieldRef()[patchi];
            scalarField& lNeip = lNei.boundaryFieldRef()[patchi];

            if (patch.coupled())
            {
                const scalarField lambdaAcross
                (
                    lambda.boundaryField()[patchi].patchNeighbourField()
                );
                const scalarField muAcross
                (
                    mu.boundaryField()[patchi].patchNeighbourField()
                );

                forAll(lOwnp, facei)
                {

                    lOwnp[facei] =
                        Foam::min(lambda[faceCells[facei]], muAcross[facei]);
                    lNeip[facei] =
                        Foam::min(lambdaAcross[facei], mu[faceCells[facei]]);
                }
            }
            else
            {
                forAll(lOwnp, facei)
                {

                    lOwnp[facei] = lambda[faceCells[facei]];
                }
            }
        }
    }

    // The volume the limited nodes do not carry, and the cells limited
    surfaceScalarField& relinquished = relinquished_();

    forAll(nodes_, nodei)
    {
        const surfaceScalarField& phiOwn = phiOwns[nodei];
        const surfaceScalarField& phiNei = phiNeis[nodei];
        const surfaceScalarField& vOwn = vOwns[nodei];
        const surfaceScalarField& vNei = vNeis[nodei];
        const surfaceScalarField& lOwn = limiterOwn_[nodei];
        const surfaceScalarField& lNei = limiterNei_[nodei];

        forAll(relinquished, facei)
        {
            relinquished[facei] +=
                vOwn[facei]*Foam::max(phiOwn[facei], scalar(0))
               *(1 - lOwn[facei])
              + vNei[facei]*Foam::min(phiNei[facei], scalar(0))
               *(1 - lNei[facei]);
        }

        forAll(relinquished.boundaryField(), patchi)
        {
            scalarField& rp = relinquished.boundaryFieldRef()[patchi];
            const scalarField& phip = phiOwn.boundaryField()[patchi];
            const scalarField& phiNeip = phiNei.boundaryField()[patchi];
            const scalarField& vp = vOwn.boundaryField()[patchi];
            const scalarField& vNeip = vNei.boundaryField()[patchi];
            const scalarField& lp = lOwn.boundaryField()[patchi];
            const scalarField& lNeip = lNei.boundaryField()[patchi];

            forAll(rp, facei)
            {
                rp[facei] +=
                    vp[facei]*Foam::max(phip[facei], scalar(0))*(1 - lp[facei])
                  + vNeip[facei]*Foam::min(phiNeip[facei], scalar(0))
                   *(1 - lNeip[facei]);
            }
        }
    }

    forAll(mu, celli)
    {
        bool limited = mu[celli] < 1;

        forAll(nodes_, nodei)
        {
            limited = limited || lambdas[nodei][celli] < 1;
        }

        if (limited)
        {
            nFluxesLimited_++;

            if (debug)
            {
                Pout<< "The fluxes of " << name_ << " are limited in cell "
                    << celli << " at " << mesh.C()[celli] << ": the inflow by "
                    << mu[celli] << " for the space "
                    << Foam::max(1 - alphaOld[celli], scalar(0))
                    << " of the cell and " << inVolume[celli]*deltaT/V[celli]
                    << " of it entering";

                forAll(nodes_, nodei)
                {
                    Pout<< ", node " << nodei << " leaving by "
                        << lambdas[nodei][celli];
                }

                Pout<< endl;
            }
        }
    }

    // The scalars the nodes leave the cells with, on the fluxes bounded
    boundConditionedScalars();
}


const Foam::surfaceScalarField&
Foam::velocityAdvection::firstOrderKinetic::relinquishedFlux() const
{
    if (!relinquished_.valid())
    {
        FatalErrorInFunction
            << "The volume the nodes of " << name_ << " do not carry is "
            << "asked for before their fluxes are set." << nl
            << exit(FatalError);
    }

    return relinquished_();
}


void Foam::velocityAdvection::firstOrderKinetic::assembleMomentFluxes()
{
    forAll(nodes_, nodei)
    {
        surfaceScalarField phiOwn(phiOwn_[nodei]);
        surfaceScalarField phiNei(phiNei_[nodei]);

        facePointFluxes(nodei, phiOwn, phiNei);

        addNodeToMomentFluxes(nodei, phiOwn, phiNei);
    }
}


void Foam::velocityAdvection::firstOrderKinetic::storeNodeFluxes
(
    const label nodei,
    const surfaceScalarField& phiOwn,
    const surfaceScalarField& phiNei
)
{
    if (!phiOwn_.size())
    {
        phiOwn_.resize(nodes_.size());
        phiNei_.resize(nodes_.size());
        limiterOwn_.resize(nodes_.size());
        limiterNei_.resize(nodes_.size());
    }

    const word node(IOobject::groupName(Foam::name(nodei), name_));

    // Nothing limited until limitNodeFluxes is asked for
    limiterOwn_.set
    (
        nodei,
        new surfaceScalarField
        (
            IOobject
            (
                IOobject::groupName("limiterOwn", node),
                phiOwn.mesh().time().timeName(),
                phiOwn.mesh()
            ),
            phiOwn.mesh(),
            dimensionedScalar(dimless, 1)
        )
    );

    limiterNei_.set
    (
        nodei,
        new surfaceScalarField
        (
            IOobject
            (
                IOobject::groupName("limiterNei", node),
                phiOwn.mesh().time().timeName(),
                phiOwn.mesh()
            ),
            phiOwn.mesh(),
            dimensionedScalar(dimless, 1)
        )
    );

    limiterOwn_[nodei].setOriented(false);
    limiterNei_[nodei].setOriented(false);

    if (nodei == 0)
    {
        relinquished_.reset
        (
            new surfaceScalarField
            (
                IOobject
                (
                    IOobject::groupName("relinquished", name_),
                    phiOwn.mesh().time().timeName(),
                    phiOwn.mesh()
                ),
                phiOwn.mesh(),
                dimensionedScalar(dimVolume/dimTime, Zero)
            )
        );

        nFluxesLimited_ = 0;
    }

    phiOwn_.set
    (
        nodei,
        new surfaceScalarField(IOobject::groupName("phiOwn", node), phiOwn)
    );

    phiNei_.set
    (
        nodei,
        new surfaceScalarField(IOobject::groupName("phiNei", node), phiNei)
    );
}


Foam::tmp<Foam::surfaceScalarField>
Foam::velocityAdvection::firstOrderKinetic::interpolateOwn
(
    const label,
    const volScalarField& f
) const
{
    IStringStream limiter(weightScheme_);

    tmp<surfaceScalarField> tfOwn
    (
        fvc::scheme<scalar>(own_, limiter)().interpolate(f)
    );

    if (weightScheme_ == "upwind")
    {
        setOwnerCellValues(f, tfOwn.ref());
    }

    // The inner side of the boundary is the cell next to it
    const fvMesh& mesh = own_.mesh();

    forAll(mesh.boundary(), patchi)
    {
        if (!mesh.boundary()[patchi].coupled())
        {
            tfOwn.ref().boundaryFieldRef()[patchi] =
                f.boundaryField()[patchi].patchInternalField();
        }
    }

    return tfOwn;
}


Foam::tmp<Foam::surfaceScalarField>
Foam::velocityAdvection::firstOrderKinetic::interpolateNei
(
    const label,
    const volScalarField& f
) const
{
    IStringStream limiter(weightScheme_);

    return fvc::scheme<scalar>(nei_, limiter)().interpolate(f);
}


void Foam::velocityAdvection::firstOrderKinetic::sideVelocities
(
    const label,
    const volVectorField& U,
    surfaceVectorField& VOwn,
    surfaceVectorField& VNei
) const
{
    IStringStream ownLimiter("upwind");
    IStringStream neiLimiter("upwind");

    VOwn = fvc::scheme<vector>(own_, ownLimiter)().interpolate(U);
    VNei = fvc::scheme<vector>(nei_, neiLimiter)().interpolate(U);

    setOwnerCellValues(U, VOwn);
}


void Foam::velocityAdvection::firstOrderKinetic::limitOutflow
(
    const label,
    surfaceScalarField&,
    surfaceScalarField&
) const
{}


void Foam::velocityAdvection::firstOrderKinetic::nodeFaceFluxes
(
    const label nodei,
    const volVectorField& U,
    surfaceScalarField& phiOwn,
    surfaceScalarField& phiNei
) const
{
    const fvMesh& mesh = own_.mesh();

    // The velocity of each side
    surfaceVectorField VOwn
    (
        IOobject("VOwn", mesh.time().timeName(), mesh),
        mesh,
        dimensionedVector(U.dimensions(), Zero)
    );

    surfaceVectorField VNei
    (
        IOobject("VNei", mesh.time().timeName(), mesh),
        mesh,
        dimensionedVector(U.dimensions(), Zero)
    );

    sideVelocities(nodei, U, VOwn, VNei);

    phiOwn = VOwn & mesh.Sf();
    phiNei = VNei & mesh.Sf();
}


void Foam::velocityAdvection::firstOrderKinetic::update()
{
    const fvMesh& mesh = own_.mesh();

    // Interpolate weights and abscissae
    interpolateNodes();

    // Set velocities at boundaries for rebounding
    updateBoundaryConditions();

    // The fluxes kept are those of the scheme
    nodeFluxesSet_ = false;

    resetMomentFluxes();
    keepWeightsAtStart();

    forAll(nodes_, nodei)
    {
        // The flux is carried by the velocity abscissa of the node itself
        surfaceScalarField phiOwn
        (
            nodesOwn_()[nodei].velocityAbscissae() & mesh.Sf()
        );

        surfaceScalarField phiNei
        (
            nodesNei_()[nodei].velocityAbscissae() & mesh.Sf()
        );

        limitOutflow(nodei, phiOwn, phiNei);

        storeNodeFluxes(nodei, phiOwn, phiNei);
    }

    assembleMomentFluxes();
}


void Foam::velocityAdvection::firstOrderKinetic::update
(
    const surfaceScalarField& phi,
    const bool wallCollisions
)
{
    // Interpolate weights and abscissae
    interpolateNodes();

    // Set velocities at boundaries for rebounding
    if (wallCollisions)
    {
        updateBoundaryConditions();
    }

    // The fluxes kept are those of the scheme
    nodeFluxesSet_ = false;

    resetMomentFluxes();
    keepWeightsAtStart();

    forAll(nodes_, nodei)
    {
        // Every node is carried by the flux that was given, so the two
        // sides of a face see the same one
        surfaceScalarField phiOwn(phi);
        surfaceScalarField phiNei(phi);

        limitOutflow(nodei, phiOwn, phiNei);

        storeNodeFluxes(nodei, phiOwn, phiNei);
    }

    assembleMomentFluxes();
}


void Foam::velocityAdvection::firstOrderKinetic::update
(
    const mappedPtrList<volVectorField>& Us,
    const bool wallCollisions
)
{
    // Interpolate weights and abscissae
    interpolateNodes();

    // Set velocities at boundaries for rebounding
    if (wallCollisions)
    {
        updateBoundaryConditions();
    }

    // The fluxes kept are those of the scheme
    nodeFluxesSet_ = false;

    resetMomentFluxes();
    keepWeightsAtStart();

    forAll(nodes_, nodei)
    {
        // The flux is carried by the velocity field given for the node
        // rather than by its own abscissa
        surfaceScalarField phiOwn(fvc::flux(Us[nodei]));
        surfaceScalarField phiNei(fvc::flux(Us[nodei]));

        nodeFaceFluxes(nodei, Us[nodei], phiOwn, phiNei);

        limitOutflow(nodei, phiOwn, phiNei);

        storeNodeFluxes(nodei, phiOwn, phiNei);
    }

    assembleMomentFluxes();
}


void Foam::velocityAdvection::firstOrderKinetic::prepareNodeFluxes()
{
    // Interpolate weights and abscissae, the velocities of the nodes among
    // them, which carry the moments
    interpolateNodes();

    // The patches set what leaves through the boundary
    updateBoundaryConditions();

    keepWeightsAtStart();
}


Foam::tmp<Foam::surfaceScalarField>
Foam::velocityAdvection::firstOrderKinetic::presenceShare
(
    const label nodei
) const
{
    if (!nodesOwn_.valid())
    {
        FatalErrorInFunction
            << "The presence of a node of " << name_ << " on the faces is "
            << "asked for before the nodes are interpolated to them." << nl
            << exit(FatalError);
    }

    // The share of the owner side in a weight of the two sides, one half
    // where neither side holds any: continuous in the weights, and a
    // quantity so interpolated where the node is on neither side is
    // carried by nothing
    auto share = []
    (
        const surfaceScalarField& wOwn,
        const surfaceScalarField& wNei
    )
    {
        const dimensionedScalar small(wOwn.dimensions(), VSMALL);

        tmp<surfaceScalarField> tshare
        (
            (wOwn + 0.5*small)/(wOwn + wNei + small)
        );
        tshare.ref().setOriented(false);

        return tshare;
    };

    const surfaceScalarField& wOwn = nodesOwn_()[nodei].weight();
    const surfaceScalarField& wNei = nodesNei_()[nodei].weight();

    return share(wOwn, wNei);
}


Foam::tmp<Foam::surfaceScalarField>
Foam::velocityAdvection::firstOrderKinetic::faceValue
(
    const label nodei,
    const PtrList<volScalarField>& qs,
    const surfaceScalarField& direction
) const
{
    if (!nodesOwn_.valid())
    {
        FatalErrorInFunction
            << "The face value of a node of " << name_ << " is asked for "
            << "before the nodes are interpolated to the faces." << nl
            << exit(FatalError);
    }

    // The face node of the node is the node itself
    const surfaceScalarField wqOwn
    (
        nodesOwn_()[nodei].weight()*interpolateOwn(nodei, qs[nodei])
    );

    const surfaceScalarField wqNei
    (
        nodesNei_()[nodei].weight()*interpolateNei(nodei, qs[nodei])
    );

    return sideValue(wqOwn, wqNei, direction);
}


Foam::tmp<Foam::surfaceScalarField>
Foam::velocityAdvection::firstOrderKinetic::sideValue
(
    const surfaceScalarField& vOwn,
    const surfaceScalarField& vNei,
    const surfaceScalarField& direction
) const
{
    const fvMesh& mesh = own_.mesh();

    surfaceScalarField fromOwn(pos(direction));
    surfaceScalarField fromNei(neg(direction));
    fromOwn.setOriented(false);
    fromNei.setOriented(false);

    tmp<surfaceScalarField> tvalue
    (
        vOwn*fromOwn + vNei*fromNei
      + 0.5*(vOwn + vNei)*(1 - fromOwn - fromNei)
    );
    surfaceScalarField& value = tvalue.ref();

    // A value, not a flux: it does not turn with the face
    value.setOriented(false);

    // On a wedge patch the two sides are the cell itself; on a patch that
    // lets the nodes out the inner side, while the direction points out
    // unless the patch lets them in too; nothing on the boundary whose
    // patches set the flux
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& patch = mesh.boundary()[patchi];

        if (patch.coupled())
        {
            continue;
        }

        scalarField& valuep = value.boundaryFieldRef()[patchi];

        if (isA<wedgeFvPatch>(patch))
        {
            valuep = vOwn.boundaryField()[patchi];
        }
        else if (correctable(patchi))
        {
            valuep = vOwn.boundaryField()[patchi];

            if (!admitsInflow(patchi))
            {
                valuep *= pos0(direction.boundaryField()[patchi]);
            }
        }
        else
        {
            valuep = Zero;
        }
    }

    return tvalue;
}


void Foam::velocityAdvection::firstOrderKinetic::setNodeFaceFluxes
(
    const PtrList<surfaceScalarField>& phis
)
{
    // One flux for the two sides of the internal and coupled faces and of
    // the wedge patches, the two sides of a cell of an axisymmetric mesh
    setNodeFaceFluxes(phis, phis);
}


void Foam::velocityAdvection::firstOrderKinetic::setNodeFaceFluxes
(
    const PtrList<surfaceScalarField>& phiOwns,
    const PtrList<surfaceScalarField>& phiNeis
)
{
    const fvMesh& mesh = own_.mesh();

    if
    (
        !nodesOwn_.valid()
     || phiOwns.size() != nodes_.size()
     || phiNeis.size() != nodes_.size()
    )
    {
        FatalErrorInFunction
            << "The fluxes of the " << nodes_.size() << " nodes of " << name_
            << " are set from " << phiOwns.size() << " and " << phiNeis.size()
            << " fluxes"
            << (nodesOwn_.valid() ? "" : " before prepareNodeFluxes") << "."
            << nl << exit(FatalError);
    }

    nodeFluxesSet_ = true;

    forAll(nodes_, nodei)
    {
        surfaceScalarField phiOwn(phiOwns[nodei]);
        surfaceScalarField phiNei(phiNeis[nodei]);

        const surfaceVectorField& UOwn =
            nodesOwn_()[nodei].velocityAbscissae();
        const surfaceVectorField& UNei =
            nodesNei_()[nodei].velocityAbscissae();

        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& patch = mesh.boundary()[patchi];

            if (patch.coupled() || isA<wedgeFvPatch>(patch))
            {
                continue;
            }

            scalarField& phiOwnp = phiOwn.boundaryFieldRef()[patchi];
            scalarField& phiNeip = phiNei.boundaryFieldRef()[patchi];

            if (correctable(patchi))
            {
                // A patch that lets the nodes out lets none in, unless it
                // lets them in too: what enters is then the node of the
                // cell next to the patch, at its own weight
                if (!admitsInflow(patchi))
                {
                    phiOwnp = max(phiOwnp, scalar(0));
                }

                phiNeip = phiOwnp;
            }
            else
            {
                // What the patches set, on the abscissae of the nodes
                phiOwnp =
                    UOwn.boundaryField()[patchi]
                  & mesh.Sf().boundaryField()[patchi];

                phiNeip =
                    UNei.boundaryField()[patchi]
                  & mesh.Sf().boundaryField()[patchi];
            }
        }

        storeNodeFluxes(nodei, phiOwn, phiNei);

        limitOutflow(nodei, phiOwn_[nodei], phiNei_[nodei]);
    }
}


void Foam::velocityAdvection::firstOrderKinetic::sideFluxes
(
    const label nodei,
    const volVectorField& U,
    surfaceScalarField& phiOwn,
    surfaceScalarField& phiNei
) const
{
    if (!nodesOwn_.valid())
    {
        FatalErrorInFunction
            << "The side fluxes of a velocity of a node of " << name_
            << " are asked for before the nodes are interpolated to the "
            << "faces." << nl << exit(FatalError);
    }

    nodeFaceFluxes(nodei, U, phiOwn, phiNei);
}


void Foam::velocityAdvection::firstOrderKinetic::countedSides
(
    const label nodei,
    surfaceScalarField& own,
    surfaceScalarField& nei
) const
{
    const fvMesh& mesh = own_.mesh();

    // The fluxes the face node of the node leaves with, as set
    surfaceScalarField phiOwn(phiOwn_[nodei]);
    surfaceScalarField phiNei(phiNei_[nodei]);
    facePointFluxes(nodei, phiOwn, phiNei);

    // The sides whose fraction is the slope of the flux of the node in
    // that side's flux: the owner where its flux is positive, the
    // neighbour where its is negative. Where neither flows out, a side is
    // counted only at zero flux, where it turns: none where the two
    // streams part, the flux of the node being zero over an interval of
    // the gradient there, and both at rest, so that a face at rest
    // answers. A solver iterates the sides within its corrector until the
    // flux it solved for on the sides counted is the one the sides of the
    // fluxes found carry (the exact flux is piecewise linear)
    auto sides = []
    (
        const scalar pOwn, const scalar pNei, scalar& o, scalar& n
    )
    {
        const bool outOwn = pOwn > 0;
        const bool outNei = pNei < 0;
        const bool neither = !outOwn && !outNei;

        o = (outOwn || (neither && pOwn == 0)) ? 1 : 0;
        n = (outNei || (neither && pNei == 0)) ? 1 : 0;
    };

    forAll(own, facei)
    {
        sides(phiOwn[facei], phiNei[facei], own[facei], nei[facei]);
    }

    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& patch = mesh.boundary()[patchi];
        scalarField& ownp = own.boundaryFieldRef()[patchi];
        scalarField& neip = nei.boundaryFieldRef()[patchi];
        const scalarField& phiOwnp = phiOwn.boundaryField()[patchi];
        const scalarField& phiNeip = phiNei.boundaryField()[patchi];

        if (patch.coupled())
        {
            forAll(ownp, facei)
            {
                sides(phiOwnp[facei], phiNeip[facei], ownp[facei], neip[facei]);
            }
        }
        else if (isA<wedgeFvPatch>(patch) || correctable(patchi))
        {
            // The inner side alone: on a patch that lets the nodes out
            // the flux of the node is its own, clipped at zero unless the
            // patch lets them in, and the owner's fraction is counted
            // on either side of the clip
            ownp = 1;
            neip = 0;
        }
        else
        {
            ownp = 0;
            neip = 0;
        }
    }

    own.setOriented(false);
    nei.setOriented(false);
}


void Foam::velocityAdvection::firstOrderKinetic::countedFractions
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

    // The face node of the node is the node itself: its amount of the
    // quantity per unit volume on each side, on the sides counted
    countedSides(nodei, own, nei);

    own *= nodesOwn_()[nodei].weight()*interpolateOwn(nodei, qs[nodei]);
    nei *= nodesNei_()[nodei].weight()*interpolateNei(nodei, qs[nodei]);
}


void Foam::velocityAdvection::firstOrderKinetic::updateWithNodeFluxes()
{
    if (!hasNodeFluxes())
    {
        FatalErrorInFunction
            << "The moments of " << name_ << " are advected on the fluxes "
            << "of the nodes before they are set." << nl << exit(FatalError);
    }

    resetMomentFluxes();

    assembleMomentFluxes();
}


Foam::tmp<Foam::surfaceScalarField>
Foam::velocityAdvection::firstOrderKinetic::flux
(
    const label nodei,
    const volScalarField& f
) const
{
    if (!hasNodeFluxes())
    {
        FatalErrorInFunction
            << "The flux of a node of " << name_ << " is asked for before "
            << "the fluxes of the nodes are set." << nl << exit(FatalError);
    }

    const dimensionedScalar zeroPhi("zero", dimVolume/dimTime, Zero);

    // The fluxes the face nodes leave with
    surfaceScalarField phiOwn(phiOwn_[nodei]);
    surfaceScalarField phiNei(phiNei_[nodei]);
    facePointFluxes(nodei, phiOwn, phiNei);

    return
        nodesOwn_()[nodei].weight()*interpolateOwn(nodei, f)
       *max(phiOwn, zeroPhi)
      + nodesNei_()[nodei].weight()*interpolateNei(nodei, f)
       *min(phiNei, zeroPhi);
}


// ************************************************************************* //
