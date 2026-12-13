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
    Foam::heatExchange

Description
    The heat between every node of the bubbles and the liquid, where the
    bubbles carry their enthalpy, from the blended heatTransfer models of
    phaseProperties. The energy equation of the liquid takes the heat of
    every node implicitly, with the effective coefficient over the step
    \f[
        K_{eff,i} = \frac{w_i m_i C_{p,i} (1 - e^{-\lambda_i \Delta t})}
                         {\Delta t},
    \f]
    so that its temperature stays between its own and those of the nodes.
    Every node then relaxes by the same share \f$ s_i \f$ towards the
    temperature of the liquid, and receives what the liquid gives up. A
    heat given a node before the exchange is kept by the share
    \f[
        k_i = 1 - s_i
            + \frac{s_i K_{eff,i} \Delta t}{C_L + \Delta t \sum_j K_{eff,j}},
        \qquad
        C_L = \max(M_L, \alpha_r \rho_L) C_{pv,L}.
    \f]

SourceFiles
    heatExchange.C

\*---------------------------------------------------------------------------*/

#ifndef heatExchange_H
#define heatExchange_H

#include "blendedInterfacialModels.H"
#include "stepState.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class bubbleSystem;

/*---------------------------------------------------------------------------*\
                         Class heatExchange Declaration
\*---------------------------------------------------------------------------*/

class heatExchange
{
    // Private Data

        //- The system
        bubbleSystem& fluid_;

        //- Blended heat transfer models of the pair
        const interfacialTransfer::blendedHeatTransfer heatTransfer_;


public:

    // Constructors

        //- Construct from the system, reading phaseProperties
        explicit heatExchange(bubbleSystem& fluid);


    //- Destructor
    ~heatExchange() = default;


    // Member Functions

        //- Blended heat transfer models
        const interfacialTransfer::blendedHeatTransfer& model() const
        {
            return heatTransfer_;
        }

        //- Solve the energy of the liquid with the heat of every node
        //  implicit, relax the nodes towards it, and return the heat the
        //  nodes received [W/m^3]
        tmp<volScalarField> solve
        (
            const stepState& state,
            // Enthalpy the liquid receives with its mass, and the heat of
            // the boiling walls [W/m^3]
            const volScalarField& H,
            // Set to the share k_i every node keeps of a heat given it
            // before the exchange
            PtrList<volScalarField>& keptShares
        );
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
