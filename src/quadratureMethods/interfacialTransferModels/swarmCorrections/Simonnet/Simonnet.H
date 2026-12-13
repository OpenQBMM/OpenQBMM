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
    Foam::interfacialTransfer::swarmCorrections::Simonnet

Description
    Swarm correction of Simonnet et al. (2007) for large bubbles, whose
    drag falls with the holdup as the bubbles rise in each other's wakes:

    \f[
        C_s = (1 - \alpha) \left[(1 - \alpha)^{25}
            + \left(\frac{4.8 \alpha}{1 - \alpha}\right)^{25}\right]^{-2/25}
    \f]

    with \f$\alpha\f$ the volume fraction of the whole dispersed phase,
    bounded by alphaMax. Cs is \f$1/(1 - \alpha)\f$ at a low holdup, 0.56
    at 0.2, 0.17 at 0.3 and 0.06 at 0.4; the terminal slip of a bubble whose
    drag coefficient is independent of its Reynolds number grows as
    \f$C_s^{-1/2}\f$, by 1.3, 2.5 and 4.1 times at these holdups.

    Reference
    \verbatim
        "Experimental determination of the drag coefficient in a swarm of
        bubbles"
        M Simonnet, C Gentric, E Olmos, N Midoux
        Chemical Engineering Science
        Volume 62, Pages 858-866, 2007
    \endverbatim

Usage
    \verbatim
    swarmCorrection
    {
        type        Simonnet;
        alphaMax    0.3;
    }
    \endverbatim

    \table
        Property | Description                           | Required | Default
        alphaMax | Bound of the holdup, in (0, 1)        | no       | 0.99
    \endtable

Note
    The fit covers holdups up to about 0.3; beyond, it is an extrapolation
    that takes the drag to zero.

SourceFiles
    Simonnet.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferSimonnet_H
#define interfacialTransferSimonnet_H

#include "swarmCorrection.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace swarmCorrections
{

/*---------------------------------------------------------------------------*\
                          Class Simonnet Declaration
\*---------------------------------------------------------------------------*/

class Simonnet
:
    public swarmCorrection
{
    // Private data

        //- Holdup above which the factor is held
        const scalar alphaMax_;


public:

    //- Runtime type information
    TypeName("Simonnet");


    // Constructors

        //- Construct from the dictionary of the correction
        Simonnet(const dictionary& dict);


    //- Destructor
    virtual ~Simonnet() = default;


    // Member Functions

        //- The factor of the drag of the dispersed node of the pair
        virtual tmp<volScalarField> Cs(const orderedPair& pair) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace swarmCorrections
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
