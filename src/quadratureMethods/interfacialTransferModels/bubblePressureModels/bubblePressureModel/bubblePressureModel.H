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
    Foam::interfacialTransfer::bubblePressureModel

Description
    Base class of the bubble pressure of a dispersed phase, P [m^2/s^2]: the
    pressure of the fluctuations of the bubble velocity per unit effective
    mass. It enters the spatial flux of the number density function f,

    \f[
        \partial_t f + \nabla_x \cdot (u f - P \nabla_u f) + \dots = 0
    \f]

    and so adds \f$P M_{k,0} \delta_{ij}\f$ to the flux in direction i of
    the moment \f$M_{k,e_j}\f$. It acts on the bubbles alone, with no
    reaction on the continuous phase. In the momentum equation of the
    dispersed phase it is the pressure

    \f[
        p_b = \rho_e \alpha P, \qquad \rho_e = \rho_d + C_{vm} \rho_c
    \f]

    with \f$\alpha\f$ the volume fraction of the dispersed phase and
    \f$C_{vm}\f$ the virtual-mass coefficient. A model gives
    \f$\alpha P = G(\alpha) S\f$, with S the square of the velocity scale
    of the fluctuations (by default the squared slip \f$|U_r|^2\f$), and
    the derivative \f$G'\f$ for the gradient
    \f$G' S \nabla \alpha + G \nabla S\f$.

Usage
    \verbatim
    bubblePressure
    (
        (air in water)
        {
            type                FoxBatchelorSingleBubble;
            alphaClosePacking   0.62;
            restitution         1;
        }
    );
    \endverbatim

SourceFiles
    bubblePressureModel.C

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferBubblePressureModel_H
#define interfacialTransferBubblePressureModel_H

#include "phaseState.H"
#include "pairInfo.H"
#include "runTimeSelectionTables.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{

class dragModel;

/*---------------------------------------------------------------------------*\
                     Class bubblePressureModel Declaration
\*---------------------------------------------------------------------------*/

class bubblePressureModel
{
public:

    //- The field the model gives
    typedef volScalarField fieldType;

    //- Runtime type information
    TypeName("bubblePressureModel");


    // Declare runtime construction

        declareRunTimeSelectionTable
        (
            autoPtr,
            bubblePressureModel,
            dictionary,
            (
                const dictionary& dict,
                const pairInfo& pair
            ),
            (dict, pair)
        );


    // Static data members

        //- Dimensions of the bubble pressure per unit effective mass
        static const dimensionSet dimP;


    // Constructors

        //- Construct from the dictionary of the model and its pair
        bubblePressureModel(const dictionary& dict, const pairInfo& pair);


    //- Destructor
    virtual ~bubblePressureModel() = default;


    // Selectors

        //- Select from the dictionary of the model and its pair
        static autoPtr<bubblePressureModel> New
        (
            const dictionary& dict,
            const pairInfo& pair
        );


    // Member Functions

        //- Square of the velocity scale of the fluctuations [m^2/s^2], by
        //  default the squared slip of the pair
        virtual tmp<volScalarField> S
        (
            const orderedPair& pair,
            const dragModel& drag
        ) const;

        //- Bubble pressure per unit effective mass of the dispersed phase
        //  of the pair [m^2/s^2]
        virtual tmp<volScalarField> P
        (
            const orderedPair& pair,
            const dragModel& drag
        ) const = 0;

        //- alpha P/S as a function of the volume fraction of the dispersed
        //  phase
        virtual tmp<volScalarField> G(const volScalarField& alpha) const = 0;

        //- Derivative of G with respect to the volume fraction
        virtual tmp<volScalarField> dGdAlpha
        (
            const volScalarField& alpha
        ) const = 0;

        //- Volume fraction at which G diverges, GREAT for a model finite at
        //  every fraction; the model holds below it only
        virtual scalar alphaMax() const
        {
            return GREAT;
        }
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace interfacialTransfer
} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
