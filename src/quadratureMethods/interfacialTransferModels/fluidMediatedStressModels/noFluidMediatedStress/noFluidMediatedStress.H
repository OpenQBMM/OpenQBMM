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
    Foam::interfacialTransfer::fluidMediatedStressModels::noFluidMediatedStress

Description
    No fluid-mediated stress, selected as none: K, G and its derivative are
    zero. Without the stress, the two-fluid model of bubbles in a liquid is
    not hyperbolic.

SourceFiles
    noFluidMediatedStress.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferNoFluidMediatedStress_H
#define interfacialTransferNoFluidMediatedStress_H

#include "fluidMediatedStressModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace fluidMediatedStressModels
{

/*---------------------------------------------------------------------------*\
                    Class noFluidMediatedStress Declaration
\*---------------------------------------------------------------------------*/

class noFluidMediatedStress
:
    public fluidMediatedStressModel
{
public:

    //- Runtime type information
    TypeName("none");


    // Constructors

        //- Construct from the dictionary of the model and its pair
        noFluidMediatedStress(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~noFluidMediatedStress();


    // Member Functions

        //- Zero stress per unit of G [Pa]
        virtual tmp<volScalarField> K(const orderedPair& pair) const;

        //- Zero
        virtual tmp<volScalarField> G(const volScalarField& alpha) const;

        //- Zero
        virtual tmp<volScalarField> dGdAlpha
        (
            const volScalarField& alpha
        ) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace fluidMediatedStressModels
} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
