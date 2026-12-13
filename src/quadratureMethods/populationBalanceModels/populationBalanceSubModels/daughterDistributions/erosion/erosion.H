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
    Foam::populationBalanceSubModels::daughterDistributions::erosion

Description
    Daughter distribution of fragments for erosion: a particle larger than
    a primary particle breaks into one primary particle and the rest of its
    volume. The moment of order k of the fragments of a particle of size
    abscissa \f$\xi\f$ is

    \f[
        \overline{b}_k = \xi_0^k + (\xi^3 - \xi_0^3)^{k/3}
    \f]

    on a length, and \f$\xi_0^k + (\xi - \xi_0)^k\f$ on a volume or a mass,
    where

    \vartable
        k           |  Order of the moment [-]
        \xi         |  Size abscissa of the particle
        \xi_0       |  Size abscissa of a primary particle
        d_0         |  Diameter of a primary particle, the entry primarySize [m]
    \endvartable

    The primary particle is a sphere of diameter d_0 (quadratureNode): on a
    volume or a mass its abscissa is \f$\xi (d_0/d)^3\f$, d the diameter of
    the particle, its volume or its mass at the density of the particle
    (cellMDMass); without the diameter (mDMass) the abscissa is taken as a
    volume, \f$\xi_0 = \pi d_0^3/6\f$. A particle no larger than a primary
    particle does not erode.

SourceFiles
    erosion.C

\*---------------------------------------------------------------------------*/

#ifndef erosion_H
#define erosion_H

#include "daughterDistribution.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace daughterDistributions
{

/*---------------------------------------------------------------------------*\
                    Class erosion Declaration
\*---------------------------------------------------------------------------*/

class erosion
:
    public daughterDistribution
{
private:

    // Private data

        //- Diameter of a primary particle
        dimensionedScalar primarySize_;


    // Private Member Functions

        //- Moment of the fragments of a particle of the given abscissa on a
        //  volume or a mass, the primary particle of abscissa x0
        scalar massFragments
        (
            const label order,
            const scalar& abscissa,
            const scalar& x0
        ) const;


public:

        //- Runtime type information
        TypeName("erosion");


    // Constructors

        //- Construct from components
        erosion(const dictionary& dict);


    //- Destructor
    virtual ~erosion();


    // Member Functions

        //- Moment of the daughter distribution function (length based)
        virtual scalar mD
        (
            const label& order,
            const scalar& abscissa
        ) const;

        //- Moment of the daughter distribution function (mass/volume
        //  based), the abscissa taken as a volume
        virtual scalar mDMass
        (
            const label& order,
            const scalar& abscissa
        ) const;

        //- Moment of the daughter distribution of a parent of the given
        //  abscissa and diameter (mass/volume based)
        virtual scalar cellMDMass
        (
            const label& order,
            const scalar& abscissa,
            const scalar& d,
            const label celli
        ) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace daughterDistributions
} // End namespace populationBalanceSubModels
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
