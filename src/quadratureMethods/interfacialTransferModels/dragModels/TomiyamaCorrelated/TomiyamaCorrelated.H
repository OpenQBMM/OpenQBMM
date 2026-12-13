/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2018 OpenFOAM Foundation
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
    Foam::interfacialTransfer::dragModels::TomiyamaCorrelated

Description
    Drag of a bubble of Tomiyama et al. (1998), in the form correlated on
    the coefficient A of the viscous regime:

    \f[
        C_d Re = \max\left(A \min(1 + 0.15 Re^{0.687}, 3),\
            \frac{8 Eo Re}{3 Eo + 12}\right)
    \f]

    with Eo the Eotvos number of the node on the surface tension of its
    pair. A is 16 for a pure liquid and 24 for a slightly contaminated
    one.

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
            type            TomiyamaCorrelated;
            A               24;

            swarmCorrection
            {
                type        none;
            }
        }
    );
    \endverbatim

    \table
        Property | Description                          | Required | Default
        A        | Coefficient of the viscous regime    | yes      |
    \endtable

SourceFiles
    TomiyamaCorrelated.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferTomiyamaCorrelated_H
#define interfacialTransferTomiyamaCorrelated_H

#include "dragModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace dragModels
{

/*---------------------------------------------------------------------------*\
                        Class TomiyamaCorrelated Declaration
\*---------------------------------------------------------------------------*/

class TomiyamaCorrelated
:
    public dragModel
{
    // Private data

        //- Coefficient of the viscous regime
        const dimensionedScalar A_;

        //- Surface tension of the pair
        const dimensionedScalar sigma_;


public:

    //- Runtime type information
    TypeName("TomiyamaCorrelated");


    // Constructors

        //- Construct from the dictionary of the model and its pair
        TomiyamaCorrelated(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~TomiyamaCorrelated();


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
