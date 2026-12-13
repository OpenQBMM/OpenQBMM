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

#include "Panicker.H"
#include "blendedInterfacialModel.H"
#include "addToRunTimeSelectionTable.H"

// * * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * //

namespace Foam
{
namespace interfacialTransfer
{
namespace fluidMediatedStressModels
{
    defineTypeNameAndDebug(Panicker, 0);
    addToRunTimeSelectionTable
    (
        fluidMediatedStressModel,
        Panicker,
        dictionary
    );
}
}
}


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::interfacialTransfer::fluidMediatedStressModels::Panicker::Panicker
(
    const dictionary& dict,
    const pairInfo& pair
)
:
    fluidMediatedStressModel(dict, pair),
    Cdis_(dimensionedScalar::getOrDefault("Cdis", dict, dimless, 4.544)),
    drag_()
{
    const word key(pairKey(pair.phase1(), pair.relation(), pair.phase2()));

    const HashTable<dictionary> drags
    (
        readPairDicts(pair.phaseProperties(), "drag")
    );

    if (!drags.found(key))
    {
        FatalIOErrorInFunction(dict)
            << "The Panicker dispersion of (" << key << ") is built on the "
            << "drag of the same pair, which the drag list does not have."
            << nl << exit(FatalIOError);
    }

    drag_ = dragModel::New(drags[key], pair);
}


// * * * * * * * * * * * * * * * * Destructor  * * * * * * * * * * * * * * * //

Foam::interfacialTransfer::fluidMediatedStressModels::Panicker::~Panicker()
{}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::fluidMediatedStressModels::Panicker::K
(
    const orderedPair& pair
) const
{
    const phaseState& d = pair.dispersed();
    const phaseState& c = pair.continuous();

    // The stress per unit of G on the slip of the node [Pa],
    // 0.75 CdRe Cdis rho_c (nu_c/d)^2 Re = 0.75 Cd Cdis rho_c |U_r|^2, zero
    // where the volume fraction of all the bubbles is below 0.001
    return
        0.75
       *drag_->CdRe(pair)
       *Cdis_
       *c.rho()
       *sqr(c.nu()/d.d())
       *pair.Re()
       *pos0(d.phaseAlpha() - 0.001);
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::fluidMediatedStressModels::Panicker::G
(
    const volScalarField& alpha
) const
{
    const scalar b = 0.5;
    const scalar a = 1 + b - 1.0/3.0;

    return sqr(alpha)/2 - a*pow3(alpha)/3 + b*pow4(alpha)/4;
}


Foam::tmp<Foam::volScalarField>
Foam::interfacialTransfer::fluidMediatedStressModels::Panicker::dGdAlpha
(
    const volScalarField& alpha
) const
{
    const scalar b = 0.5;
    const scalar a = 1 + b - 1.0/3.0;

    return alpha*(1 - a*alpha + b*sqr(alpha));
}


// ************************************************************************* //
