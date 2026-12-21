/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Code created 2014-2018 by Alberto Passalacqua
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
    Foam::univariateMomentInversion

Description
    Abstract class for univariate quadrature on a moment set. The quadrature
    approach is selected at runtime.

    Every inversion reads from its dictionary

    \table
        Property          | Description                               | Default
        smallM0           | Smallest zero-order moment inverted       | SMALL
        smallZeta         | Smallest accepted zeta_k                  | 0
        boundaryTolerance | Tolerance of a canonical moment at 0 or 1 | 1e-12
        zetaTolerance     | On R+, smallest zeta_k over the mean      | 0
    \endtable

    On R+ a moment set whose zeta_k falls below zetaTolerance times its
    mean is taken to be on the boundary of the moment space and is given
    the fewer nodes of its measure: the moments of a population of one
    size come back as one node, where round-off alone would give further
    nodes of no weight at sizes of no meaning.

    A canonical moment within boundaryTolerance of zero or one is taken to
    be at it.

    A moment set on [0, 1] with a canonical moment at an end is on the
    boundary of the moment space, where its measure is unique, and is given
    that measure, whatever quadrature was asked for, where its nodes hold it
    (see invertOnBoundary): 2k + 1 moments with p_2k at one have a measure
    of k + 1 nodes, which a Gauss quadrature of k nodes does not hold, and
    are inverted by the ordinary path on their first 2k moments.
    The default of boundaryTolerance is what round-off leaves of a canonical
    moment that is exactly zero or one, as the one of two pure streams is.
    A larger value also treats as pure a stream that is almost so: a node
    the moments put within about that distance of an end of the interval is
    moved to the end. The moments of order zero and one are kept in either
    case.

    A canonical moment beyond that band, below zero or above one, belongs to
    no measure: the moments of that order and above are then replaced by
    those of the measure of the ones below it, which is the most the
    inversion can return. Whether the last set inverted was such a set,
    its moment of that order being outside the interval the ones below it
    allow by more than boundaryTolerance, is kept in boundaryBeyond, and by
    how much in boundaryExcess, for a caller that inverts a field to count.

SourceFiles
    univariateMomentInversion.C
    univariateMomentInversionI.H

\*---------------------------------------------------------------------------*/

#ifndef univariateMomentInversion_H
#define univariateMomentInversion_H

#include "scalarList.H"
#include "scalarMatrices.H"
#include "runTimeSelectionTables.H"
#include "univariateMomentSet.H"
#include "GolubWelsch.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
/*---------------------------------------------------------------------------*\
                    Class univariateMomentInversion Declaration
\*---------------------------------------------------------------------------*/

class univariateMomentInversion
{
    // Private data

        //- Smallest accepted value for m0
        scalar smallM0_;

        //- Smallest accepted value for zeta_k
        scalar smallZeta_;

        //- On [0, 1], how close to an end of the interval a canonical
        //  moment is taken to be at it, so that the moment set is on the
        //  boundary of the moment space
        scalar boundaryTolerance_;

        //- On R+, the smallest zeta_k accepted over the mean
        scalar zetaTolerance_;

        //- Whether the moment set of the last inversion had a moment
        //  beyond the interval the ones below it allow on [0, 1]
        bool boundaryBeyond_;

        //- How far beyond that interval it lay
        scalar boundaryExcess_;


protected:

    // Protected data

        //- Number of invertible moments for the user-selected quadrature
        label nInvertibleMoments_;

        //- Number of quadrature nodes
        label nNodes_;

        //- Quadrature abscissae
        scalarList abscissae_;

        //- Quadrature weights
        scalarList weights_;

        //- Gaussian quadrature of the recurrence relationship, holding the
        //  work arrays of the eigenvalue problem
        GolubWelsch golubWelsch_;

        //- Work copy of the alpha coefficients, which correctRecurrence
        //  turns into those of the quadrature; GQMOM extends the zeta chain
        //  of the moment set in place, rebuilt by its next realizability check
        scalarList alpha_;

        //- Work copy of the beta coefficients of the recurrence relation
        scalarList beta_;


    // Protected member functions

        //- Build the coefficients of the recurrence relationship of the
        //  quadrature, in the alpha_ and beta_ work lists
        void correctedRecurrence
        (
            univariateMomentSet& moments
        );


        //- Give a moment set on the boundary of the moment space of [0, 1]
        //  its measure, the only one with those moments; false for a set in
        //  the interior or on another support, or where the nodes of the
        //  quadrature do not hold the measure
        bool invertOnBoundary(univariateMomentSet& moments);

        //- Calculate weights and abscissae
        void calcQuadrature(const univariateMomentSet& moments);

        //- The monic orthogonal polynomial of degree nNodes_ - 1 at x, and
        //  that of degree nNodes_ - 2 in pMinus1, with which Gauss-Radau and
        //  Gauss-Lobatto fix a known abscissa
        scalar orthogonalPolynomial
        (
            const scalarList& alpha,
            const scalarList& beta,
            const scalar x,
            scalar& pMinus1
        ) const;


public:

    //- Runtime type information
    TypeName("univariateMomentInversion");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            univariateMomentInversion,
            dictionary,
            (
                const dictionary& dict,
                const label nMaxNodes
            ),
            (dict, nMaxNodes)
        );


    // Constructors

        //- Construct from univariateMomentSet
        univariateMomentInversion
        (
            const dictionary& dict,
            const label nMaxNodes = 0
        );

        //- Disallow default bitwise copy construct
        univariateMomentInversion(const univariateMomentInversion&) = delete;


    //- Destructor
    virtual ~univariateMomentInversion() = default;


    // Selectors

        //- The number of quadrature nodes the inversion the dictionary
        //  selects builds from nMoments moments, which is the number of
        //  nodes a case of that many moments carries
        static label nQuadratureNodes
        (
            const dictionary& dict,
            const label nMoments
        );

        //- Select the inversion the dictionary names
        static autoPtr<univariateMomentInversion> New
        (
            const dictionary& dict,
            const label nMaxNodes = 0
        );


    // Member Functions

        //- Calculates the number of quadrature nodes
        virtual void calcNQuadratureNodes
        (
            univariateMomentSet& moments
        ) = 0;

        //- Modify the recurrence relation for fixed-point quadrature
        virtual void correctRecurrence
        (
            univariateMomentSet& moments,
            scalarList& alpha,
            scalarList& beta
        ) = 0;

        //- Invert the set of moments to compute weights and abscissae
        virtual void invert
        (
            univariateMomentSet& moments
        );

        //- Return the number of quadrature nodes beyond those of a Gauss
        //  quadrature of nMoments moments, for which the moment set reserves
        //  room in the recurrence relationship and the zeta_k
        virtual label nAdditionalQuadraturePoints(const label nMoments) const;

        //- Return quadrature abscissae
        inline const scalarList& abscissae() const;

        //- Return the number of nodes
        inline label nNodes() const;

        //- Return quadrature weigths
        inline const scalarList& weights() const;

        //- Return the smallest accepted value for m0
        inline scalar smallM0() const;

        //- Return the smallest accepted value for zeta_k
        inline scalar smallZeta() const;

        //- Return how close to an end of [0, 1] a canonical moment is
        //  taken to be at it
        scalar boundaryTolerance() const
        {
            return boundaryTolerance_;
        }

        //- Return the smallest zeta_k accepted over the mean on R+
        scalar zetaTolerance() const
        {
            return zetaTolerance_;
        }

        //- Whether the last moment set inverted had, on [0, 1], a moment
        //  beyond the interval the ones below it allow; the measure
        //  returned is then that of the moments below it
        bool boundaryBeyond() const
        {
            return boundaryBeyond_;
        }

        //- How far beyond that interval the moment, over the one of order
        //  zero, lay: round-off is told apart from a wrong moment set
        scalar boundaryExcess() const
        {
            return boundaryExcess_;
        }

    // Member Operators

        //- Disallow default bitwise assignment
        void operator=(const univariateMomentInversion&) = delete;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#include "univariateMomentInversionI.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
