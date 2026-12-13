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
    Foam::interfacialTransfer::dragModels::Tomiyama

Description
    Drag of a bubble of Tomiyama et al. (1998), the largest of the viscous,
    the Newton and the distorted regimes:

    \f[
        C_d Re = \max\left(24 (1 + 0.15 Re^{0.687}),\ 0.44 Re,\
            \frac{8 Eo Re}{3 Eo + 12}\right)
    \f]

    with Eo the Eotvos number of the node on the surface tension of its
    pair.

    Reference
    \verbatim
        "Drag coefficients of single bubbles under normal and micro gravity
        conditions"
        A Tomiyama, I Kataoka, I Zun, T Sakaguchi
        JSME International Journal Series B
        Volume 41, Issue 2, Pages 472-479, 1998
    \endverbatim

Usage
    \verbatim
    drag
    (
        (air in water)
        {
            type            Tomiyama;

            swarmCorrection
            {
                type        none;
            }
        }
    );
    \endverbatim

    The keyword residualRe is accepted and not used.

SourceFiles
    Tomiyama.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferTomiyama_H
#define interfacialTransferTomiyama_H

#include "dragModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace dragModels
{

/*---------------------------------------------------------------------------*\
                        Class Tomiyama Declaration
\*---------------------------------------------------------------------------*/

class Tomiyama
:
    public dragModel
{
    // Private data

        //- Surface tension of the pair
        const dimensionedScalar sigma_;


public:

    //- Runtime type information
    TypeName("Tomiyama");


    // Constructors

        //- Construct from the dictionary of the model and its pair
        Tomiyama(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~Tomiyama();


    // Member Functions

        //- Drag coefficient times the Reynolds number
        virtual tmp<volScalarField> CdRe(const orderedPair& pair) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace dragModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
