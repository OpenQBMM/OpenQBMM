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

Typedef
    Foam::interfacialTransfer::blendedDrag
    Foam::interfacialTransfer::blendedVirtualMass
    Foam::interfacialTransfer::blendedTurbulentDispersion
    Foam::interfacialTransfer::blendedFluidMediatedStress
    Foam::interfacialTransfer::blendedLift
    Foam::interfacialTransfer::blendedWallLubrication
    Foam::interfacialTransfer::blendedBubblePressure
    Foam::interfacialTransfer::blendedHeatTransfer
    Foam::interfacialTransfer::blendedMassTransfer
    Foam::interfacialTransfer::blendedPseudoTurbulence

Description
    The blended models of the interfacial transfers between two phases.

\*---------------------------------------------------------------------------*/

#ifndef interfacialTransferBlendedInterfacialModels_H
#define interfacialTransferBlendedInterfacialModels_H

#include "blendedInterfacialModel.H"
#include "dragModel.H"
#include "virtualMassModel.H"
#include "turbulentDispersionModel.H"
#include "fluidMediatedStressModel.H"
#include "liftModel.H"
#include "wallLubricationModel.H"
#include "bubblePressureModel.H"
#include "heatTransferModel.H"
#include "massTransferModel.H"
#include "pseudoTurbulenceModel.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
    typedef blendedInterfacialModel<dragModel> blendedDrag;
    typedef blendedInterfacialModel<virtualMassModel> blendedVirtualMass;
    typedef blendedInterfacialModel<turbulentDispersionModel>
        blendedTurbulentDispersion;
    typedef blendedInterfacialModel<fluidMediatedStressModel>
        blendedFluidMediatedStress;
    typedef blendedInterfacialModel<liftModel> blendedLift;
    typedef blendedInterfacialModel<wallLubricationModel>
        blendedWallLubrication;
    typedef blendedInterfacialModel<bubblePressureModel> blendedBubblePressure;
    typedef blendedInterfacialModel<heatTransferModel> blendedHeatTransfer;
    typedef blendedInterfacialModel<massTransferModel> blendedMassTransfer;
    typedef blendedInterfacialModel<pseudoTurbulenceModel>
        blendedPseudoTurbulence;
}
}

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

#endif

// ************************************************************************* //
