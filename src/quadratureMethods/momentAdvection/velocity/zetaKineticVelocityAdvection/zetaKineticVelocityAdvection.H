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

Class
    Foam::velocityAdvection::zetaKinetic

Description
    Second-order kinetic advection of the moments of a size-conditioned
    quadrature under the monokinetic closure.

    References
    \verbatim
        "Realizable second-order finite-volume schemes for the advection of
        moment sets of the particle size distribution"
        F. Laurent, T. T. Nguyen
        Journal of Computational Physics
        Volume 337, Pages 309-338, 2017

        "A second-order realizable scheme for moment advection on
        unstructured grids"
        A. Passalacqua, F. Laurent, R. O. Fox
        Computer Physics Communications
        Volume 248, Page 106993, 2020
    \endverbatim

Usage
    \verbatim
    momentAdvection
    {
        velocityMomentAdvection zetaKinetic;
        boundTolerance 0.1;     // optional, 0.1 by default
        sizeGap     0.1;        // optional, 0.1 by default
        smallM0     1e-12;      // optional, SMALL by default
        smallZeta   1e-12;      // optional, SMALL by default
        ...patches
    }
    \endverbatim

Note
    Two populations of three sizes each are beyond a quadrature of three
    nodes: where they mix, the faster one piles up behind its front.

    At a front the solution depends on round-off, so a serial and a
    parallel run part there; each run is deterministic.

SourceFiles
    zetaKineticVelocityAdvection.C

\*---------------------------------------------------------------------------*/

#ifndef zetaKineticVelocityAdvection_H
#define zetaKineticVelocityAdvection_H

#include "firstOrderKineticVelocityAdvection.H"
#include "univariateMomentSet.H"
#include "univariateMomentInversion.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace velocityAdvection
{

/*---------------------------------------------------------------------------*\
                        Class zetaKinetic Declaration
\*---------------------------------------------------------------------------*/

class zetaKinetic
:
    public firstOrderKinetic
{
    // Private data

        //- The smallest m0 of a cell or a face that holds a distribution
        const scalar smallM0_;

        //- The smallest zeta_k taken as positive
        const scalar smallZeta_;

        //- The share of the larger of the two cells' values by which a
        //  moment of a face set may lie outside their range
        const scalar boundTolerance_;

        //- The smallest difference of the sizes of two nodes of a cell, as
        //  a share of the larger, for the two to be populations apart
        const scalar sizeGap_;

        //- The index of the size among the coordinates of the moments
        label sizeIndex_;

        //- The moments of the size alone, m_k for k < 2N, by their index
        //  among the moments
        labelList sizeMoments_;

        //- The Gauss rule the face moments are inverted with
        autoPtr<univariateMomentInversion> faceInversion_;

        //- Size of the face node over that of the cell node of the same
        //  rank on the owner side, per node; one where the face takes the
        //  nodes of its cell
        PtrList<surfaceScalarField> sizeRatioOwn_;

        //- The same on the neighbour side
        PtrList<surfaceScalarField> sizeRatioNei_;

        //- The number of faces of every cell that carry a flux, the
        //  boundary included: F of the realizability bound 1/(F + 1)
        labelList nFaces_;

        //- Weights L_i(x_j) of the node velocities of the owner cell at the
        //  size of face node j, at index j*N + i: U_j = sum_i L_i(x_j) U_i;
        //  the identity where the face nodes are the nodes of their cell
        PtrList<surfaceScalarField> lagrangeOwn_;

        //- The same on the neighbour side
        PtrList<surfaceScalarField> lagrangeNei_;

        //- Velocity of every node of the owner cell on the faces (the
        //  first-order face velocity), on which the node fluxes are built
        PtrList<surfaceVectorField> UNodeOwn_;

        //- The same on the neighbour side
        PtrList<surfaceVectorField> UNodeNei_;

        //- The cells whose faces hold reconstructed nodes
        boolList reconstructed_;

        //- The number of cells kept at first order at the last
        //  reconstruction
        label nFirstOrderCells_;

        //- The number of cells given back their own nodes on their faces
        //  since the last reconstruction, a face node leaving them faster
        //  than the reconstruction allows
        label nDemotedCells_;

        //- The cells given back their own nodes within the step, which
        //  keep them on their faces to the end of the step
        boolList demotedInStep_;

        //- The index of the time step those cells belong to
        label demotedIndex_;


    // Private member functions

        //- The moments of a face from m0 and the zeta_k
        static void zetaToMoments
        (
            const scalarList& zeta,
            const scalar m0,
            scalarList& m
        );

        //- Set the face nodes across every coupled face, those the other
        //  side built for its cell, and the velocity of every face node
        //  from the closure of its cell at its size
        void completeFaceNodes();

        //- The largest share of its weight a face node takes out of every
        //  cell through one face over the step, the nodes below
        //  presenceTolerance of the weight of their face left out
        tmp<scalarField> outflowShare() const;

        //- Give the cells a face node leaves faster than 1/(F + 1) of its
        //  weight their own nodes on their faces, the first-order scheme;
        //  the fluxes are not touched
        void demote();

        //- Whether the remainder (F + 1) m_c - sum_f m_f is realizable to
        //  the full order of the moments, tested on a work moment set
        static bool remainderRealizable
        (
            const scalarList& mCell,
            const label nFaces,
            const scalarList& mFacesSum,
            univariateMomentSet& work
        );


protected:

    // Protected member functions

        //- Reconstruct the size moments on the two sides of every face,
        //  and the velocities of the nodes
        virtual void interpolateNodes();

        //- A quantity of one bubble of a node on the owner side of the
        //  faces: the value of the cell times the ratio of the sizes of the
        //  face node and the cell node
        virtual tmp<surfaceScalarField> interpolateOwn
        (
            const label nodei,
            const volScalarField& f
        ) const;

        //- The same on the neighbour side
        virtual tmp<surfaceScalarField> interpolateNei
        (
            const label nodei,
            const volScalarField& f
        ) const;

        //- The flux face node nodei leaves with on each side: the fluxes of
        //  the nodes of the cell of the side weighted by L_i(x_j)
        virtual void facePointFluxes
        (
            const label nodei,
            surfaceScalarField& phiOwn,
            surfaceScalarField& phiNei
        ) const;

        //- Add the contribution of every face node to the moment fluxes,
        //  after giving the cells a face node leaves faster than the
        //  reconstruction allows their own nodes back (demote)
        virtual void assembleMomentFluxes();

        //- Bound the fluxes set (see velocityMomentAdvection) on the face
        //  nodes the assembly takes, after demoting the cells a face node
        //  leaves faster than the reconstruction allows
        virtual void limitNodeFluxes
        (
            const PtrList<volScalarField>& nodeVolumes,
            const volScalarField& alphaOld
        );


public:

    //- Runtime type information
    TypeName("zetaKinetic");


    // Constructors

        //- Construct from the advection dictionary, the quadrature and the
        //  supports of its coordinates
        zetaKinetic
        (
            const dictionary& dict,
            const velocityQuadratureApproximation& quadrature,
            const List<supportType>& supports
        );


    //- Destructor
    virtual ~zetaKinetic();


    // Public member functions

        //- Update the moment fluxes with the velocities of the nodes, the
        //  face nodes leaving with the closure's velocity at their size
        virtual void update();

        //- The Courant number, in the measure of CoNum(), at which the
        //  fastest face node leaves a cell with 1/(F + 1) of its weight:
        //  CoNum() times realizableDeltaTFactor()
        virtual scalar realizableCo() const;

        //- The factor on the present step at which that share reaches
        //  1/(F + 1), over the cells that reconstruct or were demoted in the
        //  step, the nodes below presenceTolerance left out; GREAT if none
        virtual scalar realizableDeltaTFactor() const;

        //- The derivative of the flux of a quantity with respect to the
        //  flux of node i on the side a direction gives:
        //  sum_j w_j q_j L_i(x_j) over the face nodes of that side
        virtual tmp<surfaceScalarField> faceValue
        (
            const label nodei,
            const PtrList<volScalarField>& qs,
            const surfaceScalarField& direction
        ) const;

        //- The derivative of the flux of a quantity with respect to the
        //  flux of node i on each side of every face, on the fluxes set,
        //  on the sides the pressure equation counts
        virtual void countedFractions
        (
            const label nodei,
            const PtrList<volScalarField>& qs,
            surfaceScalarField& own,
            surfaceScalarField& nei
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace velocityAdvection
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
