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
    Foam::hyperbolicMomentInversion

Description
    Performs three-node hyperbolic moment inversion given five moments.

    The set is inverted on its standardised moments,
    \f$q = c_3/c_2^{3/2}\f$ and \f$\eta = c_4/c_2^2\f$, with
    \f$c_k\f$ the central moments. The variance \f$c_2\f$ is the
    difference of the second moment and the square of the mean: where it is
    within the round-off of that difference, \f$c_2 \le\f$
    varianceTolerance \f$m_2/m_0\f$, the population has no spread and the
    nodes are at the mean. A variance above it is kept, however small: the
    test has no unit, and does not depend on the scale of the velocities.

Usage
    \verbatim
    basicQuadrature
    {
        univariateMomentInversion   hyperbolic;
        varianceTolerance           1e-12;      // default
        qMax                        30;         // default
    }
    \endverbatim

SourceFiles
    hyperbolicMomentInversion.C

\*---------------------------------------------------------------------------*/

#ifndef gaussMomentInversion_H
#define gaussMomentInversion_H

#include "univariateMomentInversion.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class hyperbolicMomentInversion Declaration
\*---------------------------------------------------------------------------*/

class hyperbolicMomentInversion
:
    public univariateMomentInversion
{
    // Private data

        //- Relative tolerance on the variance: at or below this fraction of
        //  the second moment it is zero
        scalar varianceTolerance_;

        //- Maximum normalized skewness
        scalar qMax_;

        //- Small negative value for realizability
        scalar smallNegRealizability_;


    // Private member functions

        //- The nodes of the standardised moments q and eta, made
        //  realizable, of weight m0 about the mean on the scale sqrtC2
        void standardisedQuadrature
        (
            const scalar m0,
            const scalar mean,
            const scalar sqrtC2,
            scalar q,
            scalar eta
        );


public:

    //- Runtime type information
    TypeName("hyperbolic");


    // Constructors

        //- Construct from univariateMomentSet
        hyperbolicMomentInversion
        (
            const dictionary& dict,
            const label nMaxNodes = 0
        );



    // Public member functions

        //- Modify the recurrence relation for fixed-point quadrature
        virtual void correctRecurrence
        (
            univariateMomentSet& moments,
            scalarList& alpha,
            scalarList& beta
        );

        //- Invert the set of moments to compute weights and abscissae
        virtual void invert
        (
            univariateMomentSet& moments
        );

        //- Invert a set of unit weight and zero mean given by its variance
        //  and its standardised moments; a variance of zero or below has
        //  no spread
        void invert(const scalar c2, const scalar q, const scalar eta);


    // Static member functions

        //- a/b for a positive b, held to the bound
        static scalar ratio
        (
            const scalar a,
            const scalar b,
            const scalar bound
        );

        //- Standardised third moment c3/c2^(3/2) of a positive variance
        static scalar skewness(const scalar c2, const scalar c3);

        //- Standardised fourth moment c4/c2^2 of a positive variance
        static scalar kurtosis(const scalar c2, const scalar c4);

        //- Calculates the number of quadrature nodes
        virtual void calcNQuadratureNodes
        (
            univariateMomentSet& moments
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
