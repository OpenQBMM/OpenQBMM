/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2018 OpenFOAM Foundation
    Copyright (C) 2020 OpenCFD Ltd.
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
    Foam::interfacialTransfer::turbulentDispersionModel

Description
    Base class of the dispersion of a node of a dispersed phase by the
    turbulence of the phase around it, down the gradient of its volume
    fraction. A model gives the coefficient D of the force
    \f$-D \nabla \alpha_d\f$ on the node per unit volume of the mixture,
    the phase around it receiving \f$+D \nabla \alpha_d\f$. The coefficient
    is blended as K and returned by K.

Note
    Panicker's dispersion comes from the stress the bubbles exert on one
    another through the liquid, not from its turbulence: it is a
    fluidMediatedStressModel, selected in the fluidMediatedStress list.

See also
    Foam::interfacialTransfer::turbulentDispersionModels::Burns

SourceFiles
    turbulentDispersionModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferTurbulentDispersionModel_H
#define interfacialTransferTurbulentDispersionModel_H

#include "phaseState.H"
#include "pairInfo.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                  Class turbulentDispersionModel Declaration
\*---------------------------------------------------------------------------*/

class turbulentDispersionModel
{
public:

    //- The coefficient is a scalar field
    typedef volScalarField fieldType;

    //- Runtime type information
    TypeName("turbulentDispersionModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            turbulentDispersionModel,
            dictionary,
            (
                const dictionary& dict,
                const pairInfo& pair
            ),
            (dict, pair)
        );


    // Static data members

        //- Dimensions of the coefficient
        static const dimensionSet dimK;


    // Constructors

        //- Construct from the dictionary of the model and its pair
        turbulentDispersionModel
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    //- Destructor
    virtual ~turbulentDispersionModel();


    // Selectors

        //- Select from the dictionary of the model and its pair
        static autoPtr<turbulentDispersionModel> New
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    // Member Functions

        //- The coefficient D of the dispersed node of the pair
        virtual tmp<volScalarField> K(const orderedPair& pair) const = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
