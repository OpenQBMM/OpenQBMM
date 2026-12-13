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
    Foam::interfacialTransfer::pairInfo

Description
    The pair of phases a model belongs to and the phase properties it is
    read from, for a model that needs more than its own dictionary: the
    drag of its pair, as turbulent dispersion does, or the surface tension
    of the two phases.

    The pair is phase 1 dispersed in phase 2, "1 in 2", or the two phases
    continuous, "1 and 2". The phase properties are held by reference and
    must outlive the construction of the model; a model that needs any of
    them after construction keeps its own copy.

SourceFiles
    pairInfo.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferPairInfo_H
#define interfacialTransferPairInfo_H

#include "dictionary.H"
#include "dimensionedScalar.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                          Class pairInfo Declaration
\*---------------------------------------------------------------------------*/

class pairInfo
{
    // Private data

        //- The phase properties the model was read from
        const dictionary& phaseProperties_;

        //- Name of phase 1
        const word phase1_;

        //- The relation of the two, in or and
        const word relation_;

        //- Name of phase 2
        const word phase2_;


public:

    // Constructors

        //- Construct from the phase properties and the pair
        pairInfo
        (
            const dictionary& phaseProperties,
            const word& phase1,
            const word& relation,
            const word& phase2
        )
        :
            phaseProperties_(phaseProperties),
            phase1_(phase1),
            relation_(relation),
            phase2_(phase2)
        {}


    // Member Functions

        //- The phase properties the model was read from
        const dictionary& phaseProperties() const
        {
            return phaseProperties_;
        }

        //- Name of phase 1, the dispersed one of an ordered pair
        const word& phase1() const
        {
            return phase1_;
        }

        //- Name of phase 2, the continuous one of an ordered pair
        const word& phase2() const
        {
            return phase2_;
        }

        //- Whether phase 1 is dispersed in phase 2
        bool ordered() const
        {
            return relation_ == "in";
        }

        //- The relation of the two, in or and
        const word& relation() const
        {
            return relation_;
        }

        //- The key of the pair in a list of pairs
        word key() const;

        //- The dictionary of the model of this pair in the list of a force,
        //  or an empty one where the list has none
        dictionary modelDict(const word& force) const;

        //- The surface tension of the two phases, from the sigma list of
        //  the phase properties
        dimensionedScalar sigma() const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
