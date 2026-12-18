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
    Foam::multivariateMomentInversions::conditionalGQMOM

Description
    Conditional quadrature method of moments in which the univariate
    inversions may add quadrature nodes (GQMOM). It extends the conditional
    inversion of Yuan and Fox with four features:

      - the number of nodes requested in each direction is passed to the
        univariate inversion, so a GQMOM inversion can return more nodes than
        a Gauss rule on the same moments;
      - a conditional distribution whose variance vanishes, or is slightly
        negative after the Vandermonde solve, is represented by one node at
        the conditional mean instead of failing the inversion. Larger
        negative variances are reported through beyondMomentSpace();
      - a conditional moment set that is only partly realizable is inverted
        with its realizable subset, and the conditional mean is optionally
        clipped to the support;
      - the primary direction on RPlus is inverted in the scaled coordinate
        L/(m1/m0) so that recurrence terms tested for realizability are of
        order one even when abscissae are physically small (e.g. crystal sizes
        in metres).

    The univariate algorithms are the existing ones (Gauss, GQMOM, ...).

    \verbatim
        type        conditionalGQMOM;
        supports    (RPlus ZeroOne);
        conditionalVarianceTolerance 1e-8;  // optional

        basicQuadrature0 { univariateMomentInversion Gauss; }
        basicQuadrature1 { univariateMomentInversion GQMOM; }
    \endverbatim

    References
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

SourceFiles
    conditionalGQMOMMomentInversion.C

\*---------------------------------------------------------------------------*/

#ifndef conditionalGQMOMMomentInversion_H
#define conditionalGQMOMMomentInversion_H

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

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace multivariateMomentInversions
{

/*---------------------------------------------------------------------------*\
                  Class conditionalGQMOM Declaration
\*---------------------------------------------------------------------------*/

class conditionalGQMOM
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

        //- Conditional weights
        PtrList<mappedList<scalar>> conditionalWeights_;

        //- Stored conditional moments
        PtrList<PtrList<mappedList<scalar>>> conditionalMoments_;

        //- Inverted Vandermonde-weight matrices
        PtrList<mappedList<scalarSquareMatrix>> invVR_;

        //- Active node indices solved in each Vandermonde system
        PtrList<mappedList<labelList>> solvedNodes_;

        //- Univariate moment inversion methods
        PtrList<univariateMomentInversion> momentInverters_;

        //- Current indexes
        label vi_;
        label si_;

        //- Minimum accepted value for m0
        scalar smallM0_;

        //- Minimum accepted value for zeta_k
        scalar smallZeta_;

        //- Relative conditional variance below which one node is used
        scalar varianceTolerance_;

        //- Whether the last inversion encountered moments outside moment space
        bool beyondMomentSpace_;

        //- Largest moment-space excess reported by the last inversion
        scalar momentSpaceExcess_;

        //- Scale of the primary coordinate used during the inversion
        scalar primaryScale_;

        //- Whether conditional means outside the support are clipped
        bool clipToSupports_;

        //- Number of conditional means clipped during the last inversion
        label nClipped_;


    // Private member functions

        //- Build node indexes for mapped lists
        void setNodeIndexes
        (
            DynamicList<labelList>& indexes,
            const label nDimensions,
            const labelList& nNodes,
            label dimi,
            labelList& pos
        );

        //- Cycle through all alphas and solve the conditional moments
        void cycleAlphaCM
        (
            const label dimi,
            const label dimj,
            label ai,
            labelList& pos
        );

        //- Build the conditional Vandermonde inverses for direction dimj
        bool setVR
        (
            const label dimj,
            labelList& pos,
            label ai
        );

        //- Invert conditional moments for direction dimi
        bool cycleAlphaWheeler
        (
            const label dimi,
            label ai,
            labelList& pos
        );


public:

    //- Runtime type information
    TypeName("conditionalGQMOM");


    // Constructors

        //- Construct from dictionary, moment orders, node indexes, and
        //  velocity indexes
        conditionalGQMOM
        (
            const dictionary& dict,
            const labelListList& momentOrders,
            const labelListList& nodeIndexes,
            const labelList& velocityIndexes
        );


    //- Destructor
    virtual ~conditionalGQMOM();


    // Member Functions

        //- Invert moments to find weights and abscissae
        virtual bool invert(const multivariateMomentSet& moments);

        //- Set whether conditioned means are clipped to their support
        virtual void clipToSupports(const bool clip)
        {
            clipToSupports_ = clip;
        }

        //- Return the number of conditioned means clipped in the last inversion
        virtual label nClipped() const
        {
            return nClipped_;
        }

        virtual bool beyondMomentSpace() const
        {
            return beyondMomentSpace_;
        }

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
