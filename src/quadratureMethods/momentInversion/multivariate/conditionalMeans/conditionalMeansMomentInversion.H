/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2026 Alberto Passalacqua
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
    Foam::multivariateMomentInversions::conditionalMeans

Description
    Inversion of a distribution in one primary coordinate and any number of
    coordinates conditioned on it, each carried by its mean at every node
    of the primary coordinate.

    The moments m_k = \<x^k\>, k < 2N, of the primary coordinate, the first
    that is not a velocity, are inverted into n nodes with the univariate
    inversion of basicQuadrature. The mean of every other coordinate phi at
    each node follows from the n moments \<x^k phi\>, k0 <= k < k0 + n,
    by the conditional Vandermonde solve: k0 is zero for velocities and the
    scalars of a mixing model, one for a scalar conditioned on the mass of
    the particles. The distribution is a delta in the conditioned
    coordinates at every node. The means are exact for phi linear in x
    while n <= 2N - 1 - k0; beyond that a warning is given. A conditioned
    scalar on R+ or [0, 1] is clipped to its support unless the model asks
    otherwise; a primary set outside the moment space is inverted as far as
    it goes. A cell with |m_0| below smallM0 has no nodes. A node with weight
    at most smallM0, or a share w x^k/m_k at most smallVelocityWeight of
    every moment, takes the mean velocity of the cell, and the mean of every
    scalar on R. The lowest moment \<x^k0 phi\> of every scalar is kept: what
    the clipped and negligible nodes leave of it goes to the other nodes.
    Selected as monoKinetic, the primary coordinate is the size, on R+,
    followed by nScalars scalars from \<x phi\>, then the velocities.

Usage
    \verbatim
    basicMultivariateMomentInversion
    {
        type                conditionalMeans;
        nMoments            6;      // of the primary coordinate
        nScalars            4;
        nVelocityDimensions 0;

        basicQuadrature
        {
            univariateMomentInversion   GQMOM;
            nAdditionalQuadraturePoints 2;
            ...
        }
    }
    \endverbatim

    \verbatim
    basicMultivariateMomentInversion
    {
        type                monoKinetic;
        nSizeMoments        6;
        nScalars            0;      // optional
        nVelocityDimensions 3;
        smallVelocityWeight 1e-6;   // optional
        basicQuadrature
        {
            univariateMomentInversion   Gauss;
        }
    }
    \endverbatim

SourceFiles
    conditionalMeansMomentInversion.C

\*---------------------------------------------------------------------------*/

#ifndef conditionalMeansMomentInversion_H
#define conditionalMeansMomentInversion_H


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "scalar.H"
#include "vectorList.H"
#include "scalarMatrices.H"
#include "dictionary.H"
#include "mappedLists.H"
#include "Vandermonde.H"
#include "multivariateMomentInversion.H"
#include "univariateMomentInversion.H"


namespace Foam
{
namespace multivariateMomentInversions
{

/*---------------------------------------------------------------------------*\
                      Class conditionalMeans Declaration
\*---------------------------------------------------------------------------*/

class conditionalMeans
:
    public multivariateMomentInversion
{
    // Private member data

        //- Index of the primary dimension in the moment orders: the first
        //  dimension of the distribution that is not a velocity, not
        //  necessarily the first dimension
        const label primaryIndex_;

        //- The dimensions of the conditioned scalars
        labelList scalarIndexes_;

        //- The component of the abscissae each conditioned scalar is in
        labelList scalarComponents_;

        //- The lowest order of the primary coordinate among the moments of
        //  each conditioned scalar: zero where the set carries \<phi\>, one
        //  where it begins at \<x phi\>
        labelList scalarLowestOrders_;

        //- Number of moments of the primary coordinate
        const label nPrimaryMoments_;

        //- Univariate inversion of the primary coordinate
        autoPtr<univariateMomentInversion> primaryInverter_;

        //- Number of nodes the inversion of the primary coordinate builds
        //  beyond the ones of a Gauss quadrature, for which the primary
        //  moment set reserves room
        const label nAdditionalQuadraturePoints_;

        //- Number of conditioned values clipped to their support in the
        //  last inversion
        label nClipped_;

        //- Whether the moments of the primary coordinate of the last
        //  inversion were outside the moment space
        bool primaryBeyondMomentSpace_;

        //- By how much they missed the moment space
        scalar primaryMomentSpaceExcess_;

        //- Whether a conditioned scalar is kept within its support
        bool clipToSupports_;

        //- Share of the zero-order moment at or below which a node is given
        //  the mean velocity of the cell, and the mean of every scalar on
        //  the reals, rather than the ones the conditional solve gives it
        const scalar smallVelocityWeight_;


    // Private member functions

        //- The index of the primary dimension, stopping if every dimension
        //  is a velocity
        static label calcPrimaryIndex
        (
            const label nDistributionDims,
            const labelList& velocityIndexes
        );

        //- The number of pure moments of the primary coordinate
        static label calcNPrimaryMoments
        (
            const labelListList& momentOrders,
            const label primaryIndex
        );


public:

    //- Runtime type information
    TypeName("conditionalMeans");


    // Constructors

        //- Construct from the dictionary of the inversion, the moment
        //  orders, the node indexes and the velocity dimensions
        conditionalMeans
        (
            const dictionary& dict,
            const labelListList& momentOrders,
            const labelListList& nodeIndexes,
            const labelList& velocityIndexes
        );


    //- Destructor
    virtual ~conditionalMeans();


    // Static Member Functions

        //- The moment orders and node indexes: nPrimaryMoments pure moments,
        //  then nNodes moments \<x^k phi\> of nScalars scalars, from
        //  lowestScalarOrder, and of nVelocityDimensions velocities, from 0
        static void momentOrdersAndNodes
        (
            const label nPrimaryMoments,
            const label nNodes,
            const label nScalars,
            const label nVelocityDimensions,
            const label lowestScalarOrder,
            labelListList& momentOrders,
            labelListList& nodeIndexes
        );


    // Member Functions

        //- Invert moments to find weights and abscissae
        virtual bool invert(const multivariateMomentSet& moments);

        //- Whether a conditioned scalar is kept within its support
        virtual void clipToSupports(const bool clip)
        {
            clipToSupports_ = clip;
        }

        //- Number of conditioned values clipped to their support in the
        //  last inversion
        virtual label nClipped() const
        {
            return nClipped_;
        }

        //- Whether the moments of the primary coordinate of the last
        //  inversion were outside the moment space; the moments from the
        //  first outside are then not reproduced
        virtual bool beyondMomentSpace() const
        {
            return primaryBeyondMomentSpace_;
        }

        //- By how much the moments of the primary coordinate missed the
        //  moment space
        virtual scalar momentSpaceExcess() const
        {
            return primaryMomentSpaceExcess_;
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
