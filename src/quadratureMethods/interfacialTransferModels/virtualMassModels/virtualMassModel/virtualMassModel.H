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
    Foam::interfacialTransfer::virtualMassModel

Description
    Base class of the virtual mass of a node of a dispersed phase in the
    phase around it, as the coefficient K of the force
    \f$K (DU_c/Dt - DU_d/Dt)\f$ per unit volume of the mixture. A model
    gives the virtual mass coefficient \f$C_{vm}\f$, from which

    \f[
        K = \alpha_d C_{vm} \rho_c
    \f]

    with \f$\alpha_d\f$ the volume fraction of the node, shared among the
    nodes of the phase around it (orderedPair::alpha), and \f$\rho_c\f$
    the density of that phase.

Usage
    \verbatim
    virtualMass
    (
        (air in water)
        {
            type            constantCoefficient;
            Cvm             0.5;
        }
    );
    \endverbatim

SourceFiles
    virtualMassModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferVirtualMassModel_H
#define interfacialTransferVirtualMassModel_H

#include "phaseState.H"
#include "pairInfo.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                      Class virtualMassModel Declaration
\*---------------------------------------------------------------------------*/

class virtualMassModel
{
public:

    //- The coefficient is a scalar field
    typedef volScalarField fieldType;

    //- Runtime type information
    TypeName("virtualMassModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            virtualMassModel,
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

        //- Construct from the dictionary of the model
        virtualMassModel
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    //- Destructor
    virtual ~virtualMassModel();


    // Selectors

        //- Select from the dictionary of the model
        static autoPtr<virtualMassModel> New
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    // Member Functions

        //- Virtual mass coefficient
        virtual tmp<volScalarField> Cvm(const orderedPair& pair) const = 0;

        //- Coefficient of a node that fills its cell, Cvm rho_c
        virtual tmp<volScalarField> Ki(const orderedPair& pair) const;

        //- Coefficient of the dispersed node of the pair
        virtual tmp<volScalarField> K(const orderedPair& pair) const;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
