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

\*---------------------------------------------------------------------------*/

#include "KurulPodowski.H"
#include "mathematicalConstants.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace heatFluxPartitionModels
{
    defineTypeNameAndDebug(KurulPodowski, 0);

    addToRunTimeSelectionTable
    (
        heatFluxPartitionModel,
        KurulPodowski,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::heatFluxPartitionModels::KurulPodowski::
KurulPodowski
(
    const dictionary& dict
)
:
    heatFluxPartitionModel(dict)
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar
Foam::interfacialTransfer::heatFluxPartitionModels::KurulPodowski::
influenceArea
(
    const scalar Ja
) const
{
    return 4.8*Foam::exp(-Ja/80);
}


Foam::scalar
Foam::interfacialTransfer::heatFluxPartitionModels::KurulPodowski::
quenchingCoefficient
(
    const scalar kappaL,
    const scalar rhoL,
    const scalar CpL,
    const scalar f
) const
{
    // Thermal diffusivity of the liquid [m^2/s]
    const scalar aL = kappaL/(rhoL*CpL);

    return 2*kappaL*f*Foam::sqrt(0.8/f/(constant::mathematical::pi*aL));
}


Foam::scalar
Foam::interfacialTransfer::heatFluxPartitionModels::KurulPodowski::residual
(
    const scalar T,
    const scalar N,
    const scalar d,
    const scalar Al,
    const scalar hc,
    const scalar hq,
    const scalar Tc,
    const scalar rhoV,
    const scalar f,
    const scalar L,
    const scalar qw,
    const scalar fL,
    const scalar hG,
    const scalar TG
) const
{
    const scalar area = constant::mathematical::pi*sqr(d)*N*Al/4;

    const scalar A2 = min(area, scalar(1));
    const scalar A1 = max(1 - A2, scalar(1e-4));
    const scalar A2e = min(area, scalar(5));

    return
        fL
       *(
            A1*hc*(T - Tc)
          + A2*hq*max(T - Tc, scalar(0))
          + A2e*d*rhoV*f*L/6
        )
      + (1 - fL)*hG*(T - TG)
      - qw;
}


Foam::scalar
Foam::interfacialTransfer::heatFluxPartitionModels::KurulPodowski::
evaporationArea
(
    const scalar N,
    const scalar d,
    const scalar Al
) const
{
    return min(constant::mathematical::pi*sqr(d)*N*Al/4, scalar(5));
}


// ************************************************************************* //
