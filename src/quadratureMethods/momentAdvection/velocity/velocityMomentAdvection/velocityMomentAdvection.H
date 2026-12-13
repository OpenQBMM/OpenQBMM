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
    Foam::velocityMomentAdvection

Description
    Abstract class for the advection of a velocity moment set. A scheme
    computes the divergence of the face flux of every moment (divMoments),
    keeps those face fluxes (momentFluxes), and gives the Courant number up
    to which the transport is realizable.

    A kinetic scheme also keeps the volumetric flux of every node on the two
    sides of every face (hasNodeFluxes), so that a solver whose pressure
    equation gives the node fluxes sets them before the moments are
    transported:

      - prepareNodeFluxes puts the nodes on the two sides of every face;
      - presenceShare, faceValue, sideFluxes and countedFractions give what
        the pressure equation is built from;
      - setNodeFaceFluxes sets one flux per node on every face, or one on
        each side, the kinetic form;
      - limitNodeFluxes bounds them by the first sweep of Zalesak's limiter,
        one factor per node and cell on what leaves, taken on a face from
        the cell the flux leaves; the volume the nodes then do not carry is
        kept (relinquishedFlux);
      - updateWithNodeFluxes transports the moments on them.

    The flux of a quantity w f of a node, w its weight and f the quantity
    per unit weight (the volume of a bubble, its mass), is taken from the
    side that flows. faceValue is its derivative with respect to the flux of
    the node on the side the sign of a direction gives, the average of the
    two sides where it is zero: with the volumes of the bubbles, the face
    fraction a pressure equation takes the volume flux of the node with.
    countedFractions gives the same on the sides whose flux points out of
    them and, where neither does, on those at zero flux: on none where the
    streams part, where the flux of the node is zero, and on both where they
    are at rest. The flux is piecewise linear in the fluxes of the sides,
    and a solver iterates the sides within its corrector until the flux it
    solved for on the sides it counted is the one the sides of the fluxes
    found carry.

    presenceShare is the weight of a node on the owner side of a face over
    its weight on the two, one half where it is on neither: a quantity of a
    node interpolated with it is the value of the side that holds the node,
    so that a node entering a cell it is absent from does so with its own
    velocity.

    On the boundary that is not coupled the inner side is taken on a wedge
    patch and on a patch that lets the nodes out (correctable), where none
    enters unless the patch lets them in too (admitsInflow); the patches
    set the flux elsewhere. On a wedge patch the velocity is that of the
    cell turned onto the face.

SourceFiles
    velocityMomentAdvection.C
    velocityMomentAdvectionI.H

\*---------------------------------------------------------------------------*/

#ifndef velocityMomentAdvection_H
#define velocityMomentAdvection_H

#include "fvCFD.H"
#include "IOdictionary.H"
#include "fvMesh.H"
#include "volFields.H"
#include "surfaceFields.H"
#include "supportType.H"
#include "quadratureNodes.H"
#include "momentFieldSets.H"
#include "quadratureApproximations.H"
#include "surfaceInterpolationScheme.H"
#include "fvQuadraturePatch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                    Class velocityMomentAdvection Declaration
\*---------------------------------------------------------------------------*/

class velocityMomentAdvection
{
protected:

    // Protected data

        //- Name of the distribution associated to the quadrature approximation
        const word name_;

        //- Reference to the moments to advect
        const volVelocityMomentFieldSet& moments_;

        //- List of quadrature nodes used for moment advection
        const PtrList<volVelocityNode>& nodes_;

        //- List of interpolated nodes (neighbour)
        autoPtr<PtrList<surfaceVelocityNode>> nodesNei_;

        //- List of interpolated nodes (owner)
        autoPtr<PtrList<surfaceVelocityNode>> nodesOwn_;

        //- Number of moments
        const label nMoments_;

        //- Field used to find upwind values of the owner
        surfaceScalarField own_;

        //- Field used to find upwind values of the neighbour
        surfaceScalarField nei_;

        //- Support of the distribution function
        List<supportType> supports_;

        //- Moment orders, to map the moments
        labelListList momentOrders_;

        //- Node indexes, to map the nodes
        labelListList nodeIndexes_;

        //- Advection terms for moment transport equations
        PtrList<volScalarField> divMoments_;

        //- The face flux of every moment the advection terms are the
        //  divergence of: what a moment carries through a patch, which the
        //  flux of the phase times its mean composition does not give
        PtrList<surfaceScalarField> momentFluxes_;

        //- List of boundaries conditions
        PtrList<fvQuadraturePatch> boundaries_;


    //- Protected member function

            //- Update fluxes due to wall collisions
            void updateBoundaryConditions();


public:

    //- Runtime type information
    TypeName("velocityMomentAdvection");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            velocityMomentAdvection,
            dictionary,
            (
                const dictionary& dict,
                const velocityQuadratureApproximation& quadrature,
                const List<supportType>& supports
            ),
            (dict, quadrature, supports)
        );


    // Constructors

        //- Construct from velocityMomentSet
        velocityMomentAdvection
        (
            const dictionary& dict,
            const velocityQuadratureApproximation& quadrature,
            const List<supportType>& supports
        );

        //- Disallow default bitwise copy construct
        velocityMomentAdvection(const velocityMomentAdvection&) = delete;


    //- Destructor
    virtual ~velocityMomentAdvection();


    // Selectors

        //- Select the advection scheme the dictionary names
        static autoPtr<velocityMomentAdvection> New
        (
            const dictionary& dict,
            const velocityQuadratureApproximation& quadrature,
            const List<supportType>& supports
        );


    // Member Functions

        //- Return the advection term for the moment transport equation
        inline const PtrList<volScalarField>& divMoments() const;

        //- Return the face fluxes of the moments
        inline const PtrList<surfaceScalarField>& momentFluxes() const;

        //- The nodes on the owner side of the faces, as the last update
        //  left them
        const PtrList<surfaceVelocityNode>& nodesOwn() const
        {
            return nodesOwn_();
        }

        //- The nodes on the neighbour side of the faces: on a patch, the
        //  nodes its boundary condition sets
        const PtrList<surfaceVelocityNode>& nodesNei() const
        {
            return nodesNei_();
        }

        //- The boundary conditions of the nodes, one for each patch
        const PtrList<fvQuadraturePatch>& boundaries() const
        {
            return boundaries_;
        }

        //- Whether the divergences are those of the moments of a
        //  mass-weighted distribution, div(rho U m), as for a scheme
        //  carried by a mass flux
        virtual bool densityWeighted() const
        {
            return false;
        }

        //- Return the maximum Courant number ensuring moment realizability
        virtual scalar realizableCo() const = 0;

        //- The factor on the present step up to which the transport of the
        //  moments stays realizable; GREAT where the scheme sets none
        virtual scalar realizableDeltaTFactor() const = 0;

        //- Return the maximum Courant number based on velocities
        virtual scalar CoNum() const = 0;

        //- Update moment advection
        virtual void update() = 0;

        //- Update moment advection using a specified velocity field
        virtual void update
        (
            const surfaceScalarField& U,
            const bool wallCollisions
        ) = 0;

        //- Update moment advection using a specified list of velocity fields
        virtual void update
        (
            const mappedPtrList<volVectorField>& Us,
            const bool wallCollisions
        ) = 0;


        // Advection on fluxes set apart from the transport, for a solver
        // whose pressure equation gives the flux of every node before the
        // moments are transported with it

            //- Whether the scheme keeps the flux of every node, which only
            //  a kinetic scheme does
            virtual bool hasNodeFluxes() const
            {
                return false;
            }

            //- Put the nodes on the two sides of every face, the boundary as
            //  the patches set it, and keep the weights the step starts
            //  from; before presenceShare, faceValue and setNodeFaceFluxes
            virtual void prepareNodeFluxes();

            //- The share of the owner side of every face in the weight of a
            //  node on the two sides; one half where it is on neither
            virtual tmp<surfaceScalarField> presenceShare
            (
                const label nodei
            ) const;

            //- The derivative of the flux of a quantity the nodes carry, qs
            //  per unit weight of every node, with respect to the flux of
            //  node nodei, on the side the sign of direction gives
            virtual tmp<surfaceScalarField> faceValue
            (
                const label nodei,
                const PtrList<volScalarField>& qs,
                const surfaceScalarField& direction
            ) const;

            //- Set one volumetric flux per node on every face, the same on
            //  its two sides, the moments carried from the side it comes
            //  from; after prepareNodeFluxes
            virtual void setNodeFaceFluxes
            (
                const PtrList<surfaceScalarField>& phis
            );

            //- Set the volumetric flux of every node on each side of every
            //  face, the kinetic form, the moments of a side leaving on its
            //  flux where it points out; after prepareNodeFluxes
            virtual void setNodeFaceFluxes
            (
                const PtrList<surfaceScalarField>& phiOwns,
                const PtrList<surfaceScalarField>& phiNeis
            );

            //- The flux of a velocity of the cells on each side of every
            //  face, as the kinetic flux of a node is built from the
            //  velocity of its cells; after prepareNodeFluxes
            virtual void sideFluxes
            (
                const label nodei,
                const volVectorField& U,
                surfaceScalarField& phiOwn,
                surfaceScalarField& phiNei
            ) const;

            //- The derivative of the flux of a quantity the nodes carry with
            //  respect to the flux of node nodei on each side of every face,
            //  on the sides the pressure equation counts
            virtual void countedFractions
            (
                const label nodei,
                const PtrList<volScalarField>& qs,
                surfaceScalarField& own,
                surfaceScalarField& nei
            ) const;

            //- Bound the fluxes set so that no cell loses more of a node than
            //  it holds at the start of the step, given the volume of a
            //  bubble of every node and the volume fraction at the start
            virtual void limitNodeFluxes
            (
                const PtrList<volScalarField>& nodeVolumes,
                const volScalarField& alphaOld
            );

            //- The volume flux the limiter cut from the nodes, oriented as
            //  the faces
            virtual const surfaceScalarField& relinquishedFlux() const;

            //- The number of cells whose fluxes were limited at the last
            //  limiting: none, for a scheme that keeps no flux
            virtual label fluxesLimited() const
            {
                return 0;
            }

            //- The number of cells whose conditioned scalars were bounded at
            //  the last limiting: none, for a scheme that keeps no flux
            virtual label scalarsBounded() const
            {
                return 0;
            }

            //- Update moment advection on the fluxes set
            virtual void updateWithNodeFluxes();

            //- The flux through the faces, on the fluxes set, of the quantity
            //  w f a node carries, w its weight and f the quantity per unit
            //  weight, both from the side that flows
            virtual tmp<surfaceScalarField> flux
            (
                const label nodei,
                const volScalarField& f
            ) const;

            //- The volumetric flux of a node on the owner side of the faces,
            //  as the transport takes it: on a patch that lets the nodes out,
            //  clipped so that none enters unless the patch lets them in
            virtual const surfaceScalarField& phiOwn(const label nodei) const;

            //- The same on the neighbour side of the faces: the same flux
            //  inside, what the patches set on their outer side
            virtual const surfaceScalarField& phiNei(const label nodei) const;

            //- Whether a solver may correct the flux of a node through a
            //  patch: coupled, or one that lets the nodes out
            bool correctable(const label patchi) const
            {
                return
                    nodes_[0].weight().mesh().boundary()[patchi].coupled()
                 || boundaries_[patchi].correctable();
            }

            //- Whether a correction towards the inside of a patch that lets
            //  the nodes out lets them in too, the nodes of the cells next
            //  to it at their own weights, or stops at a flux of zero
            bool admitsInflow(const label patchi) const
            {
                return boundaries_[patchi].admitsInflow();
            }


    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const velocityMomentAdvection&) = delete;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "velocityMomentAdvectionI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
