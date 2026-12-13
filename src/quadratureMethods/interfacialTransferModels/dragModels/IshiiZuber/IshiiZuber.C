/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2018 OpenFOAM Foundation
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

#include "IshiiZuber.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace dragModels
{
    defineTypeNameAndDebug(IshiiZuber, 0);
    addToRunTimeSelectionTable(dragModel, IshiiZuber, dictionary);
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::dragModels::IshiiZuber::IshiiZuber
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    dragModel(dict, pair),
    sigma_(pair.sigma())
{
    dict.getOrDefault<scalar>("residualRe", 0);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::dragModels::IshiiZuber::CdRe
(
    const orderedPair& pair
) const
{
    const phaseState& d = pair.dispersed();
    const phaseState& c = pair.continuous();

    const volScalarField Re(pair.Re());
    const volScalarField Eo(pair.Eo(sigma_, g(pair)));

    // The volume fraction of the whole dispersed phase, the swarm
    const volScalarField alpha(min(d.phaseAlpha(), scalar(1)));

    const volScalarField mud(d.rho()*d.nu());
    const volScalarField muc(c.rho()*c.nu());

    const volScalarField muStar((mud + 0.4*muc)/(mud + muc));

    const volScalarField muMix
    (
        muc*pow(max(1 - alpha, scalar(1e-3)), -2.5*muStar)
    );

    const volScalarField ReM(Re*muc/muMix);

    // C_d of the single bubble on Re_m, times Re = Re_m mu_m/mu_c
    const volScalarField CdReViscous
    (
        (
            pos0(1000 - ReM)*24*(scalar(1) + 0.1*pow(ReM, 0.75))
          + neg(1000 - ReM)*0.44*ReM
        )*muMix/muc
    );

    const volScalarField F
    (
        max((muc/muMix)*sqrt(max(1 - alpha, scalar(0))), scalar(1e-3))
    );

    const volScalarField Ealpha((1 + 17.67*pow(F, 6.0/7.0))/(18.67*F));

    const volScalarField CdReDistorted(sqr(Ealpha)*(2.0/3.0)*sqrt(Eo)*Re);

    return
        pos0(CdReDistorted - CdReViscous)
       *min(CdReDistorted, (8.0/3.0)*sqr(1 - alpha)*Re)
      + neg(CdReDistorted - CdReViscous)*CdReViscous;
}


// ************************************************************************* //
