/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | OpenQBMM - www.openqbmm.org
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2014-2017 OpenFOAM Foundation
    Copyright (C) 2026 Alberto Passalacqua
-------------------------------------------------------------------------------
2017-05-18 Jeff Heylmun:    Added support of polydisperse phase models
-------------------------------------------------------------------------------
License
    This file is part of OpenFOAM.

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
#include "phasePair.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace denseAG
{
namespace dragModels
{
    defineTypeNameAndDebug(IshiiZuber, 0);
    addToRunTimeSelectionTable(dragModel, IshiiZuber, dictionary);
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::denseAG::dragModels::IshiiZuber::IshiiZuber
(
    const dictionary& dict,
    const phasePair& pair,
    const bool registerObject
)
:
    dragModel(dict, pair, registerObject)
{}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::denseAG::dragModels::IshiiZuber::~IshiiZuber()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::denseAG::dragModels::IshiiZuber::CdRe
(
    const label nodei,
    const label nodej
) const
{
    volScalarField Re(pair_.Re(nodei, nodej));
    volScalarField Eo(pair_.Eo(nodei, nodej));

    volScalarField mud(pair_.dispersed().mu());
    volScalarField muc(pair_.continuous().mu());

    volScalarField muStar((mud + 0.4*muc)/(mud + muc));

    volScalarField muMix
    (
        muc
       *pow
        (
            max(1 - pair_.dispersed().alphas(nodei),
            scalar(1e-3)), -2.5*muStar
        )
    );

    volScalarField ReM(Re*muc/muMix);

    // C_d of the single particle on Re_m, times Re = Re_m mu_m/mu_c
    volScalarField CdRe
    (
        (
            pos0(1000 - ReM)*24.0*(scalar(1) + 0.1*pow(ReM, 0.75))
          + neg(1000 - ReM)*0.44*ReM
        )*muMix/muc
    );

    volScalarField F
    (
        (muc/muMix)*sqrt(1 - pair_.dispersed().alphas(nodei))
    );
    F.max(1e-3);

    volScalarField Ealpha((1 + 17.67*pow(F, 6.0/7.0))/(18.67*F));

    volScalarField CdReEllipse(sqr(Ealpha)*(2.0/3.0)*sqrt(Eo)*Re);

    return
        pos0(CdReEllipse - CdRe)
       *min(CdReEllipse, Re*sqr(1 - pair_.dispersed().alphas(nodej))*(8.0/3.0))
      + neg(CdReEllipse - CdRe)*CdRe;
}


Foam::tmp<Foam::volScalarField>
Foam::denseAG::dragModels::IshiiZuber::CdRe() const
{
    volScalarField Re(pair_.Re());
    volScalarField Eo(pair_.Eo());

    volScalarField mud(pair_.dispersed().mu());
    volScalarField muc(pair_.continuous().mu());

    volScalarField muStar((mud + 0.4*muc)/(mud + muc));

    volScalarField muMix
    (
        muc
       *pow
        (
            max(1 - pair_.dispersed(),
            scalar(1e-3)), -2.5*muStar
        )
    );

    volScalarField ReM(Re*muc/muMix);

    // C_d of the single particle on Re_m, times Re = Re_m mu_m/mu_c
    volScalarField CdRe
    (
        (
            pos0(1000 - ReM)*24.0*(scalar(1) + 0.1*pow(ReM, 0.75))
          + neg(1000 - ReM)*0.44*ReM
        )*muMix/muc
    );

    volScalarField F
    (
        (muc/muMix)*sqrt(1 - pair_.dispersed())
    );
    F.max(1e-3);

    volScalarField Ealpha((1 + 17.67*pow(F, 6.0/7.0))/(18.67*F));

    volScalarField CdReEllipse(sqr(Ealpha)*(2.0/3.0)*sqrt(Eo)*Re);

    return
        pos0(CdReEllipse - CdRe)
       *min(CdReEllipse, Re*sqr(1 - pair_.dispersed())*(8.0/3.0))
      + neg(CdReEllipse - CdRe)*CdRe;
}


// ************************************************************************* //
