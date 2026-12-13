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
    Foam::interfacialTransfer::pseudoTurbulenceModels::noPseudoTurbulence

Description
    No pseudo-turbulence: energy, stress and diffusivity zero. Selected as
    none.

SourceFiles
    noPseudoTurbulence.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferNoPseudoTurbulence_H
#define interfacialTransferNoPseudoTurbulence_H

#include "pseudoTurbulenceModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace pseudoTurbulenceModels
{

/*---------------------------------------------------------------------------*\
                     Class noPseudoTurbulence Declaration
\*---------------------------------------------------------------------------*/

class noPseudoTurbulence
:
    public pseudoTurbulenceModel
{
public:

    //- Runtime type information
    TypeName("none");


    // Constructors

        //- Construct from a dictionary and the pair
        noPseudoTurbulence(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~noPseudoTurbulence();


    // Member Functions

        //- Zero
        virtual tmp<volScalarField> k(const orderedPair& pair) const;

        //- Zero
        virtual tmp<volSymmTensorField> K(const orderedPair& pair) const;

        //- Zero
        virtual tmp<volSymmTensorField> alphaPT
        (
            const orderedPair& pair,
            const volScalarField& alphaMolecular
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace pseudoTurbulenceModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
