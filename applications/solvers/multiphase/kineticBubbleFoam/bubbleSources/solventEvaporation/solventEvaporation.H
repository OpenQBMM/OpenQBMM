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
    Foam::solventEvaporation

Description
    The evaporation of the solvent of the liquid into the bubbles, and its
    condensation from them, where phaseProperties gives evaporation. The
    vapour is the species of the gas named as the solvent.

    In the diffusion form every node relaxes towards the vapour Raoult's
    law gives at the interface at the temperature of the liquid,
    \f[
        \Delta M_{v,i} = \left[1 - \exp\left(-(1 - f_1)
        \frac{6 k_G \Delta t}{d_i}\right)\right]
        (\alpha_i c_v^* - M_{v,i}),
    \f]
    with \f$ 1 - f_1 \f$ the weight of the (gas in liquid) models in the
    blend of the mass transfer of the pair.

    In the thermal form the interface is at the temperature its energy
    balance gives, the heat from the liquidSide and gasSide models being
    what the vapour takes: boiling of a superheated liquid, condensation in
    a subcooled one. It is for bubbles of the vapour alone, and no (gas in
    liquid) model may be given in the heatTransfer list. Both forms take
    the gas-side transfer of the vapour from Sh and Sc (by default that of
    the vapour in the gas).

Usage
    \verbatim
    evaporation
    {
        type            thermal;        // or diffusion, the default
        Sh              6.58;           // both forms
        Sc              1;              // or the vapour's in the gas
        liquidSide      { type RanzMarshall; }   // thermal
        gasSide         { type constantNusselt; Nu 6.58; }
        vapourPressure  { type Antoine; A 9.6543; B 1435.264; C -64.848; }
    }
    \endverbatim

Note
    The diffusion form refuses a mass transfer blend whose weight of the
    bubbles in the liquid is not zero at a gas fraction of one.

    The thermal form refuses a gas with species besides the vapour.

SourceFiles
    solventEvaporation.C

\*---------------------------------------------------------------------------*/

#ifndef solventEvaporation_H
#define solventEvaporation_H

#include "vapourPressureModel.H"
#include "heatTransferModel.H"
#include "blendedInterfacialModels.H"
#include "stepState.H"
#include "massTransferRates.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{

class bubbleSystem;

/*---------------------------------------------------------------------------*\
                      Class solventEvaporation Declaration
\*---------------------------------------------------------------------------*/

class solventEvaporation
{
    // Private Data

        //- The system
        bubbleSystem& fluid_;

        //- Enthalpy of formation of every species of the gas less that of
        //  the liquid species it goes to
        const scalarList& dHc_;

        //- Blended mass transfer of the pair, whose weight of the bubbles in
        //  the liquid the diffusion form takes
        const interfacialTransfer::blendedMassTransfer& massTransfer_;

        //- Vapour pressure of the solvent, null where it does not evaporate
        autoPtr<interfacialTransfer::vapourPressureModel> vapourPressure_;

        //- Index of the vapour among the species of the gas
        label vapourSpecies_;

        //- Sherwood number of the diffusion through the gas
        scalar Sh_;

        //- Schmidt number of the vapour in the gas
        scalar Sc_;

        //- Whether the form is thermal
        bool thermal_;

        //- Heat transfer of the liquid side of the interface, thermal form
        autoPtr<interfacialTransfer::heatTransferModel> liquidSide_;

        //- Heat transfer of the gas side of the interface, thermal form
        autoPtr<interfacialTransfer::heatTransferModel> gasSide_;


    // Private Member Functions

        //- Stop where the weight of the bubbles in the liquid in the blend
        //  of the mass transfer is not zero at a gas fraction of one
        void checkBlend(const dictionary& phaseProperties) const;

        //- Weight of every node dispersed in the liquid in the blend of the
        //  mass transfer, 1 - f1
        PtrList<volScalarField> blendWeights(const stepState& state) const;


public:

    // Constructors

        //- Construct from the system, reading phaseProperties; the heat
        //  transfer blend is checked against the thermal form, the mass
        //  transfer blend against the diffusion form
        solventEvaporation
        (
            bubbleSystem& fluid,
            const scalarList& dHc,
            const interfacialTransfer::blendedHeatTransfer& heatTransfer,
            const interfacialTransfer::blendedMassTransfer& massTransfer
        );


    //- Destructor
    ~solventEvaporation() = default;


    // Member Functions

        //- Whether the solvent evaporates
        bool valid() const
        {
            return vapourPressure_.valid();
        }

        //- Whether the form is thermal
        bool thermal() const
        {
            return thermal_;
        }

        //- Index of the vapour among the species of the gas, -1 where the
        //  solvent does not evaporate
        label vapourSpecies() const
        {
            return vapourSpecies_;
        }

        //- Vapour pressure model of the solvent
        const interfacialTransfer::vapourPressureModel& vapourPressure() const
        {
            return vapourPressure_();
        }

        //- Evaporate over the step; return the mass the liquid receives,
        //  the enthalpy with it and the derivative of the mass with respect
        //  to the pressure (zero in the diffusion form)
        massTransferRates correct(const stepState& state);
};


// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

} // End namespace Foam

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
