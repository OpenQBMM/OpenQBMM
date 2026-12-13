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
    Foam::interfacialTransfer::blendingMethods::linear

Description
    Linear blending between the volume fraction up to which a phase is
    fully dispersed and the one up to which it is partly dispersed:

    \f[
        f_1 = \min\left(\max\left(\frac{\alpha_1 - \alpha_{f,1}}
            {\alpha_{p,1} - \alpha_{f,1}}, 0\right), 1\right),
        \qquad
        f_2 = \min\left(\max\left(\frac{\alpha_{p,2} - \alpha_2}
            {\alpha_{p,2} - \alpha_{f,2}}, 0\right), 1\right)
    \f]

    with \f$\alpha_{f,i}\f$ and \f$\alpha_{p,i}\f$ the
    maxFullyDispersedAlpha and maxPartlyDispersedAlpha of phase i.

    For two phases, the weight f1 - f2 of the models where neither phase is
    dispersed is non-negative only where \f$\alpha_{f,1} \le 1 -
    \alpha_{p,2}\f$ and \f$\alpha_{p,1} \le 1 - \alpha_{f,2}\f$, which the
    method checks: a phase kept dispersed to a larger volume fraction takes
    the other phase as dispersed only beyond it, as 0.7 and 0.9 for the gas
    with 0.1 and 0.3 for the liquid.

Usage
    \verbatim
    blending
    {
        default
        {
            type                            linear;
            maxFullyDispersedAlpha.air      0.3;
            maxPartlyDispersedAlpha.air     0.5;
            maxFullyDispersedAlpha.water    0.3;
            maxPartlyDispersedAlpha.water   0.5;
        }
    }
    \endverbatim

SourceFiles
    linear.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferLinearBlending_H
#define interfacialTransferLinearBlending_H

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
                           Class linear Declaration
\*---------------------------------------------------------------------------*/

class linear
:
    public blendingMethod
{
    // Private data

        //- Volume fraction of every phase up to which it is fully dispersed
        HashTable<dimensionedScalar, word, word::hash> maxFullyDispersedAlpha_;

        //- Volume fraction of every phase up to which it is partly dispersed
        HashTable<dimensionedScalar, word, word::hash> maxPartlyDispersedAlpha_;


public:

    //- Runtime type information
    TypeName("linear");


    // Constructors

        //- Construct from the dictionary of the method and the names of
        //  the phases
        linear(const dictionary& dict, const wordList& phaseNames);


    //- Destructor
    virtual ~linear();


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
