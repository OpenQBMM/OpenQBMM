/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2015 OpenFOAM Foundation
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
    Foam::interfacialTransfer::blendingMethods::hyperbolic

Description
    Hyperbolic blending, as in OpenFOAM: a smooth transition of width s
    centred on the volume fraction up to which a phase is dispersed,

    \f[
        f_1 = \frac{1}{2}\left[1 + \tanh\left(\frac{4}{s}
            (\alpha_1 - \alpha_{d,1})\right)\right],
        \qquad
        f_2 = \frac{1}{2}\left[1 + \tanh\left(\frac{4}{s}
            (\alpha_{d,2} - \alpha_2)\right)\right]
    \f]

    with \f$\alpha_{d,i}\f$ the maxDispersedAlpha of phase i and s the
    transitionAlphaScale. Unlike the linear ramp, the weights leave 0 and 1
    with a zero slope, so that a model much stronger than the one it takes
    over from receives its share gradually. The weights never reach 0 or 1
    exactly: the other side keeps 1.8e-2 at one half-width from the centre
    and 3.4e-4 at one width.

    For two phases, the weight f1 - f2 of the models where neither phase is
    dispersed is non-negative where the two maxDispersedAlpha sum to at
    most one, which the method checks. With a sum of one the weight is
    zero; below one, the band between the centres goes to those models.

Usage
    \verbatim
    blending
    {
        default
        {
            type                    hyperbolic;
            maxDispersedAlpha.air   0.5;
            maxDispersedAlpha.water 0.5;
            transitionAlphaScale    0.4;
        }
    }
    \endverbatim

    \table
        Property                  | Description              | Required
        maxDispersedAlpha.\<phase\> | Centre of the transition | yes
        transitionAlphaScale      | Width of the transition  | yes
    \endtable

SourceFiles
    hyperbolic.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferHyperbolicBlending_H
#define interfacialTransferHyperbolicBlending_H

#include "blendingMethod.H"
#include "HashTable.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace blendingMethods
{

/*---------------------------------------------------------------------------*\
                         Class hyperbolic Declaration
\*---------------------------------------------------------------------------*/

class hyperbolic
:
    public blendingMethod
{
    // Private data

        //- Volume fraction of every phase at the centre of its transition
        HashTable<dimensionedScalar, word, word::hash> maxDispersedAlpha_;

        //- Width of the transition
        const dimensionedScalar transitionAlphaScale_;


public:

    //- Runtime type information
    TypeName("hyperbolic");


    // Constructors

        //- Construct from the dictionary of the method and the names of
        //  the phases
        hyperbolic(const dictionary& dict, const wordList& phaseNames);


    //- Destructor
    virtual ~hyperbolic() = default;


    // Member Functions

        //- Weight of the models in which phase 1 is dispersed
        virtual tmp<volScalarField> f1
        (
            const phaseState& phase1,
            const phaseState& phase2
        ) const;

        //- Weight of the models in which phase 2 is dispersed
        virtual tmp<volScalarField> f2
        (
            const phaseState& phase1,
            const phaseState& phase2
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace blendingMethods
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
