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

Class
    Foam::multivariateMomentInversions::conditional

Description
    Conditional quadrature method of moments.

    The coordinates are taken in order, each conditioned on the ones before
    it. The moments of the first, x, are inverted into nodes x_i of weights
    w_i. The moments of the next, y, conditioned on each node solve

    \f[
        \sum_i w_i x_i^k \langle y^q \rangle_i = m_{k,q},
        \quad 0 \le k < n
    \f]

    with n the number of nodes, and are inverted into the nodes of y at x_i,
    and so on for the other coordinates. The univariate inversion of every
    coordinate is selected in its own dictionary; with GQMOM its nodes are
    those the node indexes of the quadrature hold.

    The set has to hold the moments (k, q) for k below the number of nodes of
    x and q below the number of moments of y, the same for every coordinate
    and the ones before it, and as many pure moments of a coordinate others
    are conditioned on as its nodes. The nodes of a coordinate are as many as
    its rule gives of its moments.

    A conditional set has a zero-order moment of one, so smallM0 is read from
    the dictionary of the first coordinate only: a cell with |m_0| below it
    has no nodes. Two nodes the conditional solve cannot tell apart are one,
    with the sum of their weights at their mean abscissa: those closer than
    Vandermonde::conditionalInverse accepts, and a node whose weight is not
    above the round-off of the moments it comes from, with the nearest.

    A conditional mean outside the support is taken to its end, as one node,
    unless the model asks otherwise. It is counted where the change, over the
    first-order moment of the coordinate, is above the boundaryTolerance of
    its dictionary.

    Where the moments of a coordinate, conditioned or not, are those of no
    distribution, its nodes keep the ones below the first that is not. What
    the nodes then lose of a moment of the set is recorded, on every support,
    where its part of the moment is above the boundaryTolerance, and the
    zetaTolerance on R+, of the coordinates.

    Reference
    \verbatim
        "Conditional quadrature method of moments for kinetic equations"
        C Yuan, R O Fox
        Journal of Computational Physics
        Volume 230, Pages 8216-8246, 2011

        "The generalized quadrature method of moments"
        R O Fox, F Laurent, A Passalacqua
        Journal of Aerosol Science
        Volume 167, 106096, 2023
    \endverbatim

Usage
    \verbatim
    basicMultivariateMomentInversion
    {
        type        conditional;
        supports    (RPlus ZeroOne);    // one for every coordinate

        basicQuadrature0
        {
            univariateMomentInversion   Gauss;
        }

        basicQuadrature1
        {
            univariateMomentInversion   GQMOM;
        }
    }
    \endverbatim

SourceFiles
    conditionalMomentInversion.C

\*---------------------------------------------------------------------------*/

#ifndef conditionalMomentInversion_H
#define conditionalMomentInversion_H


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "scalar.H"
#include "scalarMatrices.H"
#include "dictionary.H"
#include "supportType.H"
#include "multivariateMomentInversion.H"
#include "univariateMomentSet.H"
#include "univariateMomentInversion.H"
#include "multivariateMomentSet.H"
#include "Vandermonde.H"
#include "mappedLists.H"
#include "PtrList.H"

namespace Foam
{
namespace multivariateMomentInversions
{

/*---------------------------------------------------------------------------*\
                         Class conditional Declaration
\*---------------------------------------------------------------------------*/
class conditional
:
    public multivariateMomentInversion
{
    // Private member data

        //- Number of pure moments in each direction
        labelList nPureMoments_;

        //- Type of support for each direction
        List<supportType> supports_;

        //- Stored moments
        multivariateMomentSet moments_;

        //- Weights of the nodes of each direction, conditioned on those of
        //  the directions before it
        PtrList<mappedList<scalar>> conditionalWeights_;

        //- Abscissae of the nodes of each direction
        PtrList<mappedList<scalar>> conditionalAbscissae_;

        //- Moments of each direction conditioned on the nodes of the first
        //  directions, one list for every direction solved
        PtrList<PtrList<mappedList<scalar>>> conditionalMoments_;

        //- Sums of the magnitudes of the terms of the conditional moments,
        //  which times the precision are their round-off
        PtrList<PtrList<mappedList<scalar>>> conditionalMagnitudes_;

        //- Inverted Vandermonde matrices
        PtrList<mappedList<scalarSquareMatrix>> invVR_;

        //- Nodes the rows of the inverted matrices belong to
        PtrList<mappedList<labelList>> solvedNodes_;

        //- Univariate moment inversion method
        PtrList<univariateMomentInversion> momentInverters_;

        //- Minimum accepted value for m0
        scalar smallM0_;

        //- Minimum accepted value for zeta_k
        scalar smallZeta_;

        //- Whether a conditional mean is kept within its support
        bool clipToSupports_;

        //- Number of conditional means taken to the end of their support
        //  in the last inversion, round-off aside
        label nClipped_;

        //- Whether the sets of the last inversion were realizable to their
        //  last moment
        bool allRealizable_;

        //- Whether a moment of the last inversion is lost, being that of
        //  no distribution
        bool beyondMomentSpace_;

        //- Largest part of a moment so lost
        scalar momentSpaceExcess_;


    // Private member functions

        //- Append the indexes of every node of the first nDimensions
        //  directions, the last direction varying fastest
        static void setNodeIndexes
        (
            DynamicList<labelList>& indexes,
            const label nDimensions,
            const labelList& nNodes,
            label dimi,
            labelList& pos
        );

        //- Stop where the moments and the nodes of the case are not those
        //  of a conditional quadrature
        void checkMomentsAndNodes(const dictionary& dict);

        //- Set of the pure moments of direction dimi, all zero, with room
        //  for the nodes its rule adds
        univariateMomentSet emptyUnivariateSet
        (
            const label dimi,
            const scalar smallM0
        ) const;

        //- Moments of direction dimi, with the orders or the nodes of the
        //  directions before it, conditioned on the nodes of direction dimj
        void cycleAlphaCM
        (
            const label dimi,
            const label dimj,
            label ai,
            labelList& pos
        );

        //- Set the inverted Vandermonde matrices of direction dimj, making
        //  one node of those the conditional solve cannot tell apart
        void setVR
        (
            const label dimj,
            labelList& pos,
            label ai
        );

        //- Invert the conditional moments of direction dimi at every node of
        //  the directions before it
        void cycleAlphaWheeler
        (
            const label dimi,
            label ai,
            labelList& pos
        );

        //- Invert the moments of direction dimi at the node pos of the
        //  directions before it, and store its nodes
        void invertConditionalMoments
        (
            const label dimi,
            univariateMomentSet& moments,
            labelList& pos
        );

        //- Record the largest part the nodes lose of a moment of the set,
        //  among those the quadrature reproduces
        void recordLostMoments();

        //- Make one node of nodei and the nearest that carries weight, with
        //  the sum of their weights at their mean abscissa
        static void mergeNodes
        (
            const label nodei,
            scalarList& weights,
            scalarList& abscissae
        );


public:

    //- Runtime type information
    TypeName("conditional");


    // Constructors

        //- Construct from the dictionary of the inversion, the orders of the
        //  moments, the indexes of the nodes and the velocity coordinates
        conditional
        (
            const dictionary& dict,
            const labelListList& momentOrders,
            const labelListList& nodeIndexes,
            const labelList& velocityIndexes
        );


    //- Destructor
    virtual ~conditional();


    // Member Functions

        //- Invert moments to find weights and abscissae
        virtual bool invert(const multivariateMomentSet& moments);

        //- Whether a conditional mean is kept within its support
        virtual void clipToSupports(const bool clip)
        {
            clipToSupports_ = clip;
        }

        //- Number of conditional means taken to the end of their support
        //  in the last inversion, round-off aside
        virtual label nClipped() const
        {
            return nClipped_;
        }

        //- Whether the nodes of the last inversion lose a moment that is of
        //  no distribution
        virtual bool beyondMomentSpace() const
        {
            return beyondMomentSpace_;
        }

        //- Largest part of a moment so lost, over the moment
        virtual scalar momentSpaceExcess() const
        {
            return momentSpaceExcess_;
        }

        //- Return the smallest accepted value for m0
        virtual scalar smallM0() const;

        //- Return the smallest accepted value for zeta_k
        virtual scalar smallZeta() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace multivariateMomentInversions
} // End namespace Foam


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


#endif


// ************************************************************************* //
