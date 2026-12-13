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
    Foam::gaussLobattoMomentInversion

Description
    Performs Gauss-Lobatto quadrature on a moment set, which fixes a node at
    each end of an interval. With an odd number of realizable moments only the
    lower one is fixed, as in Gauss-Radau.

    The two abscissae are read from the dictionary of the quadrature:

    \verbatim
        univariateMomentInversion   GaussLobatto;
        minKnownAbscissa            0;
        maxKnownAbscissa            1;
    \endverbatim

    and default to zero and one, the ends of [0, 1]. They are written in the
    units of the abscissa, so on R+ the upper one has to be given: its default
    is an abscissa of one in whatever units the internal coordinate is in.

SourceFiles
    gaussLobattoMomentInversion.C
    gaussLobattoMomentInversionI.H

\*---------------------------------------------------------------------------*/

#ifndef gaussLobattoMomentInversion_H
#define gaussLobattoMomentInversion_H

#include "univariateMomentInversion.H"


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

/*---------------------------------------------------------------------------*\
                Class gaussLobattoMomentInversion Declaration
\*---------------------------------------------------------------------------*/

class gaussLobattoMomentInversion
:
    public univariateMomentInversion
{
    // Private data

        //- Abscissa the quadrature fixes its lower node at
        scalar minKnownAbscissa_;

        //- Abscissa the quadrature fixes its upper node at
        scalar maxKnownAbscissa_;

        //- Bool to check if Radau quadrature must be performed
        bool forceRadau_;


public:

    //- Runtime type information
    TypeName("GaussLobatto");


    // Constructors

        //- Construct from univariateMomentSet
        gaussLobattoMomentInversion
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

        //- Calculates the number of quadrature nodes
        virtual void calcNQuadratureNodes
        (
            univariateMomentSet& moments
        );

        //- Return the number of additional quadrature nodes. Gauss-Lobatto
        //  fixes both abscissae, which costs two nodes over the Gauss
        //  quadrature built from the same moments
        virtual label nAdditionalQuadraturePoints(const label nMoments) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
