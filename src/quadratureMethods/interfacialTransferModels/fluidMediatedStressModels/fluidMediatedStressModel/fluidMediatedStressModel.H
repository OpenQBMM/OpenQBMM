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
    Foam::interfacialTransfer::fluidMediatedStressModel

Description
    Base class of the fluid-mediated stress of a dispersed phase: the
    stress the bubbles exert on one another by disturbing the flow of the
    fluid past their neighbours. It depends on the slip and acts in a fluid
    at rest too. It is distinct from the turbulent dispersion and from the
    bubble pressure, which has no reaction on the fluid. Without it the
    two-fluid model of bubbles in a liquid has complex characteristics.

    The stress of the population is

    \f[
        P = G(\alpha_G) S, \qquad
        S = \sum_i \frac{\alpha_i}{\alpha_G} K_i
    \f]

    with \f$\alpha_G\f$ the volume fraction of all the bubbles,
    \f$\alpha_i\f$ that of node i and \f$K_i\f$ the stress per unit of G
    on the slip of node i. Node i takes the force
    \f$-(\alpha_i/\alpha_G) \nabla \cdot P\f$ per unit volume of the
    mixture and the continuous phase the opposite of the sum. The model
    gives G and \f$G'\f$ for the divergence
    \f$G' S \nabla \alpha_G + G \nabla S\f$. Where the model is blended,
    the share of the blend multiplies the divergence and is not
    differentiated.

Usage
    \verbatim
    fluidMediatedStress
    (
        (air in water)
        {
            type    Panicker;
        }
    );
    \endverbatim

See also
    Foam::interfacialTransfer::fluidMediatedStressModels::Panicker

SourceFiles
    fluidMediatedStressModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferFluidMediatedStressModel_H
#define interfacialTransferFluidMediatedStressModel_H

#include "phaseState.H"
#include "pairInfo.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

/*---------------------------------------------------------------------------*\
                 Class fluidMediatedStressModel Declaration
\*---------------------------------------------------------------------------*/

class fluidMediatedStressModel
{
public:

    //- The coefficient is a scalar field
    typedef volScalarField fieldType;

    //- Runtime type information
    TypeName("fluidMediatedStressModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            fluidMediatedStressModel,
            dictionary,
            (
                const dictionary& dict,
                const pairInfo& pair
            ),
            (dict, pair)
        );


    // Static data members

        //- Dimensions of the stress per unit of G
        static const dimensionSet dimK;


    // Constructors

        //- Construct from the dictionary of the model and its pair
        fluidMediatedStressModel
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    //- Destructor
    virtual ~fluidMediatedStressModel();


    // Selectors

        //- Select from the dictionary of the model
        static autoPtr<fluidMediatedStressModel> New
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    // Member Functions

        //- Stress per unit of G of the dispersed node of the pair, on its
        //  slip [Pa]
        virtual tmp<volScalarField> K(const orderedPair& pair) const = 0;

        //- Function of the volume fraction of all the bubbles the stress
        //  grows with, P = G S
        virtual tmp<volScalarField> G
        (
            const volScalarField& alpha
        ) const = 0;

        //- Derivative of G with respect to the volume fraction
        virtual tmp<volScalarField> dGdAlpha
        (
            const volScalarField& alpha
        ) const = 0;
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
