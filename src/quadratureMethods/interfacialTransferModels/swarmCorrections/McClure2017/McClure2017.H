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
    Foam::interfacialTransfer::swarmCorrections::McClure2017

Description
    Swarm correction of McClure et al. (2017, Eq. 12), measured in a
    pilot-scale column on polydisperse swarms:

    \f[
        C_s = \min\left((1 - \alpha)^n + b, 1\right)
    \f]

    with \f$\alpha\f$ the volume fraction of the whole dispersed phase,
    bounded to [0, 1]. With n = 50 the factor is about b above a holdup of
    0.1. The fit covers local holdups of 0.03 to 0.38 and mean diameters of
    4 to 10 mm, with the drag of an isolated bubble from Grace's terminal
    velocity. The constant b depends on the size distribution: 0.20 for
    their sparger of 0.5 mm holes, 0.08 for that of 3 mm holes. The fit is
    empirical and gives no hindered rise (Cs > 1).

    Reference
    \verbatim
        "Experimental investigation into the drag volume fraction
        correction term for gas-liquid bubbly flows"
        D D McClure, T J Wang, J M Kavanagh, D F Fletcher, G W Barton
        Chemical Engineering Science
        Volume 170, Pages 91-97, 2017
    \endverbatim

Usage
    \verbatim
    swarmCorrection
    {
        type        McClure2017;
        b           0.08;
        n           50;
    }
    \endverbatim

    \table
        Property | Description                          | Required | Default
        b        | Factor at a high holdup, in (0, 1]   | yes      |
        n        | Exponent of 1 - alpha, positive      | no       | 50
    \endtable

SourceFiles
    McClure2017.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferMcClure2017_H
#define interfacialTransferMcClure2017_H

#include "swarmCorrection.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace swarmCorrections
{

/*---------------------------------------------------------------------------*\
                           Class McClure2017 Declaration
\*---------------------------------------------------------------------------*/

class McClure2017
:
    public swarmCorrection
{
    // Private data

        //- The factor at a high holdup
        const scalar b_;

        //- The exponent of 1 - alpha
        const scalar n_;


public:

    //- Runtime type information
    TypeName("McClure2017");


    // Constructors

        //- Construct from the dictionary of the correction
        McClure2017(const dictionary& dict);


    //- Destructor
    virtual ~McClure2017() = default;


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
