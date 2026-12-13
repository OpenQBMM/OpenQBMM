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

Class
    Foam::velocityAdvection::firstOrderKinetic

Description
    First-order kinetic advection of velocity moments. The flux of a moment
    through a face is the sum over the nodes of the moment of the node on
    the side it flows from times the volumetric flux of the node on that
    side: the owner side where the flux is positive, the neighbour side
    where it is negative. The weights, abscissae and velocities on each side
    are those of the cell of that side (upwind). On the boundary the
    quadrature patches set the weights and the velocities. Where a patch
    carries the nodes of the cells on the inner side of its faces
    (cellSide()), and on a wedge, the scalar abscissae of the faces are
    those of the cells too, so that every node of each side of a face is
    one of a single quadrature; elsewhere the faces keep the nodes of the
    patch, the inversion of its moments.

    The node fluxes are kept from one update to the next. The plain update
    gives each side of a face the velocity of its cell: the kinetic flux of
    dilute particles, whose streams cross or part at a face where the cells
    disagree. A solver that couples the transport to its pressure sets the
    node fluxes instead (prepareNodeFluxes, setNodeFaceFluxes,
    updateWithNodeFluxes), every node with its own as a phase of a
    multifluid model, so that bubbles of different sizes pass one another:
    one flux per node, the same on the two sides of the internal and
    coupled faces, or one on each side. presenceShare() is the share of the
    owner side of a face in the weight of a node there, with which a solver
    interpolates the velocity and the coefficients of the node; faceValue()
    the amount of a quantity the node holds on a face on the side a
    direction gives, the face fraction for the volume of a bubble; flux()
    the flux of a quantity of a node on the fluxes set. Their weights are
    those the moments are carried with, set by the patches on the boundary.

    Where the two sides of a face see one flux the nodes are one fluid: the
    face velocity is the average of the two cells weighted by the phase in
    each, the same for every node, and a node is absent from a side where
    the phase is. Taken on the weight of each node instead, the nodes of a
    gas whose composition changes between cells have fluxes of their own
    through the face, of which the pressure holds only the sum.

SourceFiles
    firstOrderKineticVelocityAdvection.C

\*---------------------------------------------------------------------------*/

#ifndef firstOrderKineticVelocityAdvection_H
#define firstOrderKineticVelocityAdvection_H

#include "velocityMomentAdvection.H"
#include "supportType.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace velocityAdvection
{

/*---------------------------------------------------------------------------*\
                    Class firstOrderKinetic Declaration
\*---------------------------------------------------------------------------*/

class firstOrderKinetic
:
    public velocityMomentAdvection
{
protected:
    // Protected data

        //- Interpolation scheme of the weights
        word weightScheme_;

        //- Interpolation scheme of the scalar abscissae
        word scalarAbscissaeScheme_;

        //- Interpolation scheme of the velocity abscissae
        word velocityAbscissaeScheme_;

        //- The volumetric flux of every node on the owner side of the
        //  faces at the last update
        PtrList<surfaceScalarField> phiOwn_;

        //- The same on the neighbour side
        PtrList<surfaceScalarField> phiNei_;

        //- The factor limitNodeFluxes puts on the flux of every node
        //  leaving the owner of a face, one where nothing is limited
        PtrList<surfaceScalarField> limiterOwn_;

        //- The same for the flux leaving the neighbour
        PtrList<surfaceScalarField> limiterNei_;

        //- The volume flux the limited nodes do not carry
        autoPtr<surfaceScalarField> relinquished_;

        //- The number of cells whose fluxes were limited last
        label nFluxesLimited_;

        //- The weight of every node in every cell at the start of the step,
        //  kept at the first setting of the fluxes of the step: what the
        //  cell holds for its fluxes to take
        List<scalarField> weightsAtStart_;

        //- The scalar abscissae of every node in every cell at the start
        //  of the step, kept with the weights, node by node, the scalars of
        //  a node in order
        PtrList<volScalarField> scalarsAtStart_;

        //- The index of the time step the weights were kept at
        label weightsAtStartIndex_;

        //- The number of cells whose nodes' conditioned scalars were
        //  bounded on the faces they leave through at the last limiting
        label nScalarsBounded_;

        //- The fluxes of the nodes kept are those a solver set
        //  (setNodeFaceFluxes), not those of an update
        bool nodeFluxesSet_;

        //- The share of the weight of a cell below which a node counts as
        //  absent, for a scheme that reconstructs the nodes on the faces
        static const scalar presenceTolerance;


    // Protected member functions

        //- The factor on the present step at which the volume the velocity
        //  abscissa of a node carries out of a cell that holds it, through
        //  the faces where it points out, reaches the volume of the cell,
        //  on the nodes as they are
        scalar velocityDeltaTFactor() const;

        //- Interpolate weights and abscissae to the two sides of every
        //  face: the value of the cell of each side (upwind). A scheme of
        //  a higher order reconstructs them instead
        virtual void interpolateNodes();

        //- The weight of node nodei the faces are reconstructed from: its
        //  field, with the weight of the cell on the boundary where no
        //  node of the patch enters
        tmp<volScalarField> weightForFaces(const label nodei) const;

        //- The weight and the velocity of node nodei on the two sides of
        //  the internal and coupled faces and on the inner side of the
        //  boundary, from the nodes as they are now
        void currentSides
        (
            const label nodei,
            tmp<surfaceScalarField>& wOwn,
            tmp<surfaceScalarField>& wNei,
            tmp<surfaceVectorField>& UOwn,
            tmp<surfaceVectorField>& UNei
        ) const;

        //- The velocity of a node on the two sides of every face, from the
        //  velocity given for it: that of the cell of each side (upwind),
        //  unless a scheme of higher order reconstructs it
        virtual void sideVelocities
        (
            const label nodei,
            const volVectorField& U,
            surfaceVectorField& VOwn,
            surfaceVectorField& VNei
        ) const;

        //- Keep the weights and the scalar abscissae of the nodes where
        //  the step they belong to has not been seen yet
        void keepWeightsAtStart();

        //- The scalar abscissa cmpt of node nodei the faces take: for a
        //  scalar conditioned on the size, the one kept at the start of the
        //  step, from which the moments are carried; else the node's own
        const volScalarField& scalarForFaces
        (
            const label nodei,
            const label cmpt
        ) const;

        //- Bound the conditioned scalars every node carries out of every
        //  cell, so that the cell stays within the range of what it held
        //  and of what enters; see the .C for the method
        void boundConditionedScalars();

        //- Put the factors of the limiting on the fluxes of a node, on the
        //  part of each side that leaves its cell, both sides where they
        //  point the same way
        void applyLimiters
        (
            const label nodei,
            surfaceScalarField& phiOwn,
            surfaceScalarField& phiNei
        ) const;

        //- Limit the flux of a node leaving each cell through each face to
        //  the share of its weight the scheme allows over a step: nothing
        //  here, the first order being realizable up to the whole weight
        virtual void limitOutflow
        (
            const label nodei,
            surfaceScalarField& phiOwn,
            surfaceScalarField& phiNei
        ) const;

        //- The flux of a node on the two sides of every internal face from
        //  a velocity: the velocity of the cell of each side
        void nodeFaceFluxes
        (
            const label nodei,
            const volVectorField& U,
            surfaceScalarField& phiOwn,
            surfaceScalarField& phiNei
        ) const;

        //- A value on every face from its two sides: the owner's where the
        //  direction is positive, the neighbour's where negative, their
        //  average where zero; on the boundary, see the .C
        tmp<surfaceScalarField> sideValue
        (
            const surfaceScalarField& vOwn,
            const surfaceScalarField& vNei,
            const surfaceScalarField& direction
        ) const;

        //- The sides of every face whose fraction a pressure equation
        //  counts the flux of a node with: those whose flux points out of
        //  them and, where neither does, those at zero flux; on the
        //  boundary, see the .C
        void countedSides
        (
            const label nodei,
            surfaceScalarField& own,
            surfaceScalarField& nei
        ) const;

        //- Set the moment fluxes back to zero
        void resetMomentFluxes();

        //- The flux the face node of a node leaves with on each side, from
        //  the fluxes of the nodes kept: the node's own here, the flux of
        //  the closure's velocity in a reconstructing scheme
        virtual void facePointFluxes
        (
            const label nodei,
            surfaceScalarField& phiOwn,
            surfaceScalarField& phiNei
        ) const;

        //- Add the contribution of every face node to the moment fluxes,
        //  each with the flux it leaves with
        virtual void assembleMomentFluxes();

        //- Keep the volumetric flux of one node on the two sides of each
        //  face
        void storeNodeFluxes
        (
            const label nodei,
            const surfaceScalarField& phiOwn,
            const surfaceScalarField& phiNei
        );

        //- Add to the moment fluxes the contribution of one quadrature
        //  node, given the volumetric flux its abscissae carry on the two
        //  sides of each face; shared by all the update functions
        void addNodeToMomentFluxes
        (
            const label nodei,
            const surfaceScalarField& phiOwn,
            const surfaceScalarField& phiNei
        );

        //- A quantity per unit weight of a node on the owner side of the
        //  faces, interpolated as the weights are; on the boundary that is
        //  not coupled, the value of the cell next to the face
        virtual tmp<surfaceScalarField> interpolateOwn
        (
            const label nodei,
            const volScalarField& f
        ) const;

        //- The same on the neighbour side, where the boundary gives its
        //  own value
        virtual tmp<surfaceScalarField> interpolateNei
        (
            const label nodei,
            const volScalarField& f
        ) const;



public:

    //- Runtime type information
    TypeName("firstOrderKinetic");


    // Constructors

        //- Construct from velocityMomentSet
        firstOrderKinetic
        (
            const dictionary& dict,
            const velocityQuadratureApproximation& quadrature,
            const List<supportType>& supports
        );


    //- Destructor
    virtual ~firstOrderKinetic();


    // Public member functions

        //- Return the maximum Courant number ensuring moment
        //  realizability: velocityDeltaTFactor() up to one
        virtual scalar realizableCo() const;

        //- The factor on the present step up to which the transport is
        //  realizable: velocityDeltaTFactor(), or GREAT where a solver sets
        //  the node fluxes, which limitNodeFluxes bounds
        virtual scalar realizableDeltaTFactor() const;

        //- Return the maximum Courant number based on velocities
        virtual scalar CoNum() const;

        //- Bound the fluxes set so that no cell loses more of a node than
        //  it holds (see velocityMomentAdvection), on every face; the faces
        //  whose two sides see one flux keep one flux
        virtual void limitNodeFluxes
        (
            const PtrList<volScalarField>& nodeVolumes,
            const volScalarField& alphaOld
        );

        //- The volume flux the limiter cut from the nodes
        virtual const surfaceScalarField& relinquishedFlux() const;

        //- The number of cells whose fluxes were limited last
        virtual label fluxesLimited() const
        {
            return nFluxesLimited_;
        }

        //- The number of cells whose nodes' conditioned scalars were
        //  bounded on the faces they leave through at the last limiting
        virtual label scalarsBounded() const
        {
            return nScalarsBounded_;
        }

        //- Update moment advection
        virtual void update();

        //- Update moment advection using a specified velocity field
        virtual void update
        (
            const surfaceScalarField& U,
            const bool wallCollisions
        );

        //- Update moment advection using a specified list of velocity fields
        virtual void update
        (
            const mappedPtrList<volVectorField>& Us,
            const bool wallCollisions
        );

        //- The fluxes of the nodes are kept
        virtual bool hasNodeFluxes() const
        {
            return phiOwn_.size();
        }

        //- Make ready to set the fluxes of the nodes face by face
        virtual void prepareNodeFluxes();

        //- The share of the owner side of every face in the face value
        //  of a quantity of a node
        virtual tmp<surfaceScalarField> presenceShare
        (
            const label nodei
        ) const;

        //- The derivative, with respect to the flux of a node, of the flux
        //  of a quantity the nodes carry, on the side a direction gives:
        //  the amount of it the node holds per unit volume on the face
        virtual tmp<surfaceScalarField> faceValue
        (
            const label nodei,
            const PtrList<volScalarField>& qs,
            const surfaceScalarField& direction
        ) const;

        //- Set one volumetric flux per node on every face
        virtual void setNodeFaceFluxes
        (
            const PtrList<surfaceScalarField>& phis
        );

        //- Set the volumetric flux of every node on each side of every
        //  face
        virtual void setNodeFaceFluxes
        (
            const PtrList<surfaceScalarField>& phiOwns,
            const PtrList<surfaceScalarField>& phiNeis
        );

        //- The flux of a velocity of the cells on each side of every face
        virtual void sideFluxes
        (
            const label nodei,
            const volVectorField& U,
            surfaceScalarField& phiOwn,
            surfaceScalarField& phiNei
        ) const;

        //- The derivative of the flux of a quantity with respect to the
        //  flux of a node on each side of every face, on the fluxes set
        virtual void countedFractions
        (
            const label nodei,
            const PtrList<volScalarField>& qs,
            surfaceScalarField& own,
            surfaceScalarField& nei
        ) const;

        //- Update moment advection on the fluxes set
        virtual void updateWithNodeFluxes();

        //- The flux of a node on the owner side of the faces as kept
        virtual const surfaceScalarField& phiOwn(const label nodei) const
        {
            return phiOwn_[nodei];
        }

        //- The flux of a node on the neighbour side of the faces
        virtual const surfaceScalarField& phiNei(const label nodei) const
        {
            return phiNei_[nodei];
        }

        //- The flux of a quantity carried by a node on the fluxes kept
        virtual tmp<surfaceScalarField> flux
        (
            const label nodei,
            const volScalarField& q
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace velocityAdvection
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
