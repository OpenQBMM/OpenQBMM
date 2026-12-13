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
    Foam::interfacialTransfer::liftModel

Description
    Base class of the lift on a node of a dispersed phase in the shear of
    the phase around it. The force per unit volume of the mixture on the
    node is

    \f[
        F = -\alpha_d C_l \rho_c (U_d - U_c) \times \nabla \times U_c
    \f]

    and the phase around it receives -F. A model gives the lift coefficient
    \f$C_l\f$, positive for a bubble that leads the fluid and migrates
    towards its slower side.

    \vartable
        \alpha_d | Volume fraction of the node (orderedPair::alpha) [-]
        \rho_c   | Density of the phase around the node [kg/m3]
        U_d      | Velocity of the node [m/s]
        U_c      | Velocity of the phase around the node [m/s]
    \endvartable

    Where the phase around the node has several nodes, \f$\alpha_d\f$ is
    the fraction of the node shared among them.

Usage
    \verbatim
    lift
    (
        (air in water)
        {
            type    Tomiyama;
        }
    );
    \endverbatim

SourceFiles
    liftModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferLiftModel_H
#define interfacialTransferLiftModel_H

#include "phaseState.H"
#include "pairInfo.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                     Class liftModel Declaration
\*---------------------------------------------------------------------------*/

class liftModel
{
protected:

    // Protected data


public:

    //- The field the model gives
    typedef volVectorField fieldType;

    //- Runtime type information
    TypeName("liftModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            liftModel,
            dictionary,
            (
                const dictionary& dict,
                const pairInfo& pair
            ),
            (dict, pair)
        );


    // Static data members

        //- Dimensions of what the model gives
        static const dimensionSet dimK;


    // Constructors

        //- Construct from the dictionary of the model and its pair
        liftModel(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~liftModel();


    // Selectors

        //- Select from the dictionary of the model and its pair
        static autoPtr<liftModel> New
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    // Member Functions

        //- Lift coefficient of the dispersed node of the pair
        virtual tmp<volScalarField> Cl(const orderedPair& pair) const = 0;

        //- The force on the dispersed node of the pair
        virtual tmp<volVectorField> K(const orderedPair& pair) const;

};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
