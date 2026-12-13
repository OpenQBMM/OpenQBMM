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
    Foam::populationBalanceSubModels::daughterDistributions::fullFragmentation

Description
    Daughter distribution of fragments with full fragmentation: a particle
    breaks into as many primary particles as its volume holds. The moment of
    order k of the fragments of a particle of size abscissa \f$\xi\f$ is

    \f[
        \overline{b}_k = \left( \frac{d}{d_0} \right)^3 \xi_0^k,
    \f]

    where

    \vartable
        k           |  Order of the moment [-]
        \xi         |  Size abscissa of the particle
        d           |  Diameter of the particle [m]
        \xi_0       |  Size abscissa of a primary particle
        d_0         |  Diameter of a primary particle, the entry primarySize [m]
    \endvartable

    The primary particle is a sphere of diameter d_0 (quadratureNode): its
    abscissa is d_0 on a length, and on a volume or a mass
    \f$\xi (d_0/d)^3\f$, its volume or its mass at the density of the
    particle (cellMDMass); without the diameter (mDMass) the abscissa is
    taken as a volume, \f$\xi_0 = \pi d_0^3/6\f$. A particle no larger than
    a primary particle does not break: its daughters are the particle
    itself, \f$\overline{b}_k = \xi^k\f$, and its breakup source is zero for
    every k.

SourceFiles
    fullFragmentation.C

\*---------------------------------------------------------------------------*/

#ifndef fullFragmentation_H
#define fullFragmentation_H

#include "daughterDistribution.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace populationBalanceSubModels
{
namespace daughterDistributions
{

/*---------------------------------------------------------------------------*\
                    Class fullFragmentation Declaration
\*---------------------------------------------------------------------------*/

class fullFragmentation
:
    public daughterDistribution
{
private:

    // Private data

        //- Diameter of a primary particle
        dimensionedScalar primarySize_;


public:

        //- Runtime type information
        TypeName("fullFragmentation");


    // Constructors

        //- Construct from components
        fullFragmentation(const dictionary& dict);


    //- Destructor
    virtual ~fullFragmentation();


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
