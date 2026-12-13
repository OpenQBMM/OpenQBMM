/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2011-2018 OpenFOAM Foundation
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
    Foam::interfacialTransfer::dragModel

Description
    Base class of the drag on a node of a dispersed phase by the phase
    around it, as the coefficient K of the force \f$K (U_c - U_d)\f$ per
    unit volume of the mixture. A model gives the product of the drag
    coefficient and the Reynolds number, CdRe, from which

    \f[
        K = \max(\alpha_d, \alpha_r) K_i,
        \qquad
        K_i = 0.75\, C_d Re\, C_s \frac{\rho_c \nu_c}{d^2}
    \f]

    with \f$\alpha_d\f$ the volume fraction of the node, d its diameter,
    \f$\rho_c\f$ and \f$\nu_c\f$ the density and kinematic viscosity of
    the continuous phase and \f$C_s\f$ the swarm correction. The floor
    \f$\alpha_r\f$ is the residual volume fraction of the dispersed phase
    divided by the larger of the numbers of nodes of the two phases. Where
    the continuous phase has several nodes, \f$\alpha_d\f$ is shared among
    them (orderedPair::alpha) and \f$\alpha_r\f$ is divided by the number
    of nodes of the dispersed phase only. A model not built on CdRe gives K
    itself.

Usage
    \verbatim
    drag
    (
        (air in water)
        {
            type            SchillerNaumann;
            residualRe      1e-3;

            swarmCorrection
            {
                type        none;
            }
        }
    );
    \endverbatim

    \table
        Property        | Description                  | Required | Default
        swarmCorrection | Swarm correction model       | yes      |
    \endtable

See also
    Foam::interfacialTransfer::swarmCorrection

SourceFiles
    dragModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferDragModel_H
#define interfacialTransferDragModel_H

#include "phaseState.H"
#include "pairInfo.H"
#include "swarmCorrection.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                          Class dragModel Declaration
\*---------------------------------------------------------------------------*/

class dragModel
{
protected:

    // Protected data

        //- Swarm correction
        autoPtr<swarmCorrection> swarmCorrection_;


public:

    //- The coefficient is a scalar field
    typedef volScalarField fieldType;

    //- Runtime type information
    TypeName("dragModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            dragModel,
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
        dragModel
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    //- Destructor
    virtual ~dragModel();


    // Selectors

        //- Select from the dictionary of the model
        static autoPtr<dragModel> New
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    // Member Functions

        //- Drag coefficient times the Reynolds number
        virtual tmp<volScalarField> CdRe(const orderedPair& pair) const = 0;

        //- Coefficient of a node that carries the whole of its share,
        //  0.75 CdRe Cs rho_c nu_c/d^2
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
